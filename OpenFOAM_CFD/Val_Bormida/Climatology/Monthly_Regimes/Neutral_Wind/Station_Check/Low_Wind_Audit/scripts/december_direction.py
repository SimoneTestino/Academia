"""Audit four native wind directions, neighbouring cells and the matching AROME vectors."""

import argparse
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import re
from urllib.parse import urlencode
from urllib.request import urlopen

import numpy as np
from pyproj import Geod, Proj, Transformer
from scipy.optimize import root

from arome_wind import interval_mean
from bergalli_native_fields import first_layer
from raw_audit import HOUR, read_export

GRID = Proj("epsg:32632")
TO_GRID = Transformer.from_crs(4326, 32632, always_xy=True)
TO_GEO = Transformer.from_crs(32632, 4326, always_xy=True)
GEOD = Geod(ellps="WGS84")
POINTS = {
    "Dego": (8.33939, 44.45176),
    "mazzucca": (8.28381, 44.38325),
    "cadibona": (8.38289, 44.33297),
}
QUERY = "https://historical-forecast-api.open-meteo.com/v1/forecast?" + urlencode(
    dict(
        latitude="44.45176,44.38325,44.33297",
        longitude="8.33939,8.28381,8.38289",
        start_date="2026-12-05",
        end_date="2026-12-08",
        hourly="wind_speed_10m,wind_direction_10m",
        timezone="GMT",
        wind_speed_unit="ms",
        models="meteofrance_arome_france_hd",
        cell_selection="nearest",
        elevation="nan,nan,nan",
    )
)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def difference(a, b):
    return (a - b + 180) % 360 - 180


def compass(vector, xy):
    # Independent geodesic azimuth to a point ten metres upwind, instead of atan2 plus convergence.
    u, v = vector[:2]
    lon, lat = TO_GEO.transform(*xy)
    mag = math.hypot(u, v)
    ax, ay = TO_GEO.transform(xy[0] - 10 * u / mag, xy[1] - 10 * v / mag)
    return GEOD.inv(lon, lat, ax, ay)[0] % 360


def sample(case, expected):
    cfg = json.loads((case / "input.json").read_bytes())
    ufile = case / "1300/U"
    if sha(ufile) != expected["U_sha256"] or cfg["grid"] != [60, 60, 13]:
        raise ValueError(f"Native velocity hash or grid mismatch at {case.name}")
    v = np.asarray(first_layer(ufile, cfg["grid"])).reshape(60, 60, 3)
    c = np.asarray(first_layer(case / "1300/C", cfg["grid"])).reshape(60, 60, 3)
    origin = cfg["bounds_m"][:2]
    c[:, :, :2] += origin
    xy = TO_GRID.transform(*POINTS["Dego"])
    pos = np.unravel_index(np.argmin(np.sum((c[:, :, :2] - xy) ** 2, axis=2)), (60, 60))
    direct = compass(v[pos], xy)
    j, i = (
        math.floor((val - org) / cfg["cell_m"] - 0.5)
        for val, org in zip(xy[::-1], origin[::-1])
    )
    corners = c[j : j + 2, i : i + 2, :2].reshape(4, 2)

    def weights(st):
        s, t = st
        return np.array([(1 - s) * (1 - t), s * (1 - t), (1 - s) * t, s * t])

    sol = root(
        lambda st: np.sum(weights(st)[:, None] * corners, axis=0) - xy, [0.5, 0.5]
    )
    if not sol.success or min(weights(sol.x)) < 0 or max(abs(sol.fun)) > 1.0e-5:
        raise ValueError("Station outside its interpolation stencil")
    average = np.sum(
        weights(sol.x)[:, None] * v[j : j + 2, i : i + 2].reshape(4, 3), axis=0
    )
    window = [
        compass(v[pos[0] + y, pos[1] + x], xy) for y in (-1, 0, 1) for x in (-1, 0, 1)
    ]
    conv = GRID.get_factors(*POINTS["Dego"]).meridian_convergence
    azimuth = math.degrees(math.atan2(-v[pos][0], -v[pos][1])) % 360
    datum = cfg["forcing"]
    sx = TO_GRID.transform(datum["longitude"], datum["latitude"])
    patches = re.findall(
        r"(west|east|south|north)\s*\{\s*type fixedValue;\s*value nonuniform List<vector>\s+\d+\s*\(\s*\(([^)]+)\)",
        (case / "0/U").read_text(),
    )
    directions = {
        patch: round(compass(list(map(float, string.split())), sx), 5)
        for patch, string in patches
    }
    if set(directions) != set(cfg["inlet_sides"]) or any(
        abs(difference(a, datum["from_deg"])) > 0.001 for a in directions.values()
    ):
        raise ValueError("Inlet patch velocity and instrument bearing disagree")
    if abs(difference(direct, azimuth + conv)) > 0.001:
        raise ValueError("Geodetic check of the meteorological direction failed")
    return {
        "native_sha256": expected["U_sha256"],
        "inlet_patch_geodetic_from_deg": directions,
        "nearest_cell_grid_U_m_s": [round(float(n), 6) for n in v[pos]],
        "nearest_xy_offset_m": round(math.dist(c[pos][:2], xy), 3),
        "grid_from_deg": round(azimuth, 5),
        "meridian_convergence_deg": round(conv, 5),
        "geodesic_nearest_from_deg": round(direct, 5),
        "interpolated_from_deg": round(compass(average, xy), 5),
        "nine_nearest_grid_neighbours_from_deg": [round(n, 3) for n in window],
        "max_deviation_within_3_by_3_deg": round(
            max(abs(difference(n, direct)) for n in window), 3
        ),
    }


def run(args):
    orig = json.loads(args.comparison.read_bytes())
    data = {
        s: read_export(args.network / (k + ".csv"), k)[0]
        for s, k in [("Dego", "ME00338"), ("cadibona", "ME00200")]
    }
    if (
        sha(args.network / "ME00338.csv") != orig["target_source_sha256"]
        or sha(args.network / "ME00200.csv") != orig["selection"]["inputs"]["cadibona"]
    ):
        raise ValueError(
            "Regional hourly archive differs from original native comparison"
        )
    forecast = json.loads(args.arome.read_bytes())
    receipt = json.loads(args.arome.with_suffix(".receipt.json").read_bytes())
    if receipt["request"] != QUERY or receipt["sha256"] != sha(args.arome):
        raise ValueError("Different AROME archive or query")
    if len(forecast) != len(POINTS):
        raise ValueError("Expected three forecast sites")
    sites = {}
    series = {}
    for site, rec in zip(POINTS, forecast):
        h = rec["hourly"]
        if (
            rec["utc_offset_seconds"]
            or rec["hourly_units"]["wind_speed_10m"] != "m/s"
            or rec["hourly_units"]["wind_direction_10m"] != "°"
        ):
            raise ValueError("Invalid wind units or UTC clock")
        if (
            max(
                abs(x - y)
                for x, y in zip(POINTS[site], (rec["longitude"], rec["latitude"]))
            )
            > 0.012
        ):
            raise ValueError("AROME cell far from requested site")
        sites[site] = {k: rec[k] for k in ("latitude", "longitude", "elevation")}
        series[site] = {
            datetime.fromisoformat(t): (s, a)
            for t, s, a in zip(h["time"], h["wind_speed_10m"], h["wind_direction_10m"])
            if s is not None and a is not None
        }
    rows = []
    for r in orig["rows"]:
        t = datetime.fromisoformat(r["interval_start_utc"].rstrip("Z"))
        history = {}
        for site, d in data.items():
            history[site] = [
                [h.isoformat() + "Z", d["speed"].get(h) / 10, d["bearing"].get(h)]
                for offset in range(-3, 4)
                for h in [t + offset * HOUR]
            ]
        model = {}
        for site in ("mazzucca", "cadibona"):
            f = sample(args.runs / (r["day"] + "-" + site), r[site + "_diagnostics"])
            if (
                abs(
                    difference(
                        f["geodesic_nearest_from_deg"], r[site + "_CFD"]["from_deg"]
                    )
                )
                > 0.001
            ):
                raise ValueError("Independent orientation and original score disagree")
            model[site] = f
        ref = {}
        for site, obs in series.items():
            start, end = obs[t], obs[t + HOUR]
            s, a = interval_mean(start, end)
            ref[site] = {
                "start": [round(n, 4) for n in start],
                "end": [round(n, 4) for n in end],
                "speed_mean_m_s": round(s, 4),
                "vector_mean_from_deg": round(a, 4) if a is not None else None,
                "direction_meets_0p5_mean_speed": s >= 0.5,
            }
        rows.append(
            {
                "UTC": r["interval_start_utc"],
                "observed_target": r["observed"],
                "input_mazzucca": r["mazzucca_raw"],
                "input_mazzucca_alternate_end": r["mazzucca_same_utc_if_CET_end"],
                "input_cadibona": r["cadibona_raw"],
                "hourly_context": history,
                "native": model,
                "arome": ref,
            }
        )
    return {
        "comparison_sha256": sha(args.comparison),
        "arome_url": QUERY,
        "arome_cells": sites,
        "rows": rows,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--capture-arome",
        action="store_true",
        help="Save the untouched forecast response and receipt to a new path",
    )
    for name in ("comparison", "runs", "network", "arome", "output"):
        cli.add_argument(name, type=Path)
    p = cli.parse_args()
    if p.capture_arome:
        receipt = p.arome.with_suffix(".receipt.json")
        if p.arome.exists() or receipt.exists():
            raise FileExistsError("Use a new archive path")
        with urlopen(QUERY, timeout=30) as response:
            data = response.read()
            provenance = {
                "request": QUERY,
                "http_status": response.status,
                "retrieved_utc": datetime.now(timezone.utc).isoformat(),
                "sha256": hashlib.sha256(data).hexdigest(),
                "bytes": len(data),
            }
        p.arome.parent.mkdir(parents=True, exist_ok=True)
        p.arome.write_bytes(data)
        receipt.write_text(json.dumps(provenance, indent=2) + "\n")
    p.output.write_text(
        json.dumps(run(p), indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    )
