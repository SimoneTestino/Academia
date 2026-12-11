"""Test forced channeling predicted from terrain, without fitting any station wind."""

import argparse
from datetime import datetime, timedelta
from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import mean

import numpy as np
from pyproj import Proj, Transformer
import rasterio
from rasterio.windows import Window, from_bounds
from bergalli_2024 import load_product
from bergalli_native_fields import first_layer
from raw_audit import read_export
from wind_skill import evaluate

HOUR = timedelta(hours=1)
CALM = 0.5
PRIMARY_RADIUS = 2000


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def axis(dataset, xy, radius, convergence):
    """Fit a quadratic to valid pixel centres within a geodesy-corrected local UTM disk."""
    x0, y0 = xy
    window = from_bounds(
        x0 - radius, y0 - radius, x0 + radius, y0 + radius, dataset.transform
    )
    left, top = math.floor(window.col_off), math.floor(window.row_off)
    window = Window(
        left,
        top,
        math.ceil(window.col_off + window.width) - left,
        math.ceil(window.row_off + window.height) - top,
    )
    elev = dataset.read(1, window=window, masked=True)
    rr, cc = np.indices(elev.shape, dtype=float)
    xx, yy = dataset.window_transform(window) * (cc + 0.5, rr + 0.5)
    x, y = (xx - x0) / radius, (yy - y0) / radius
    inside = x * x + y * y <= 1
    if (
        np.any(np.ma.getmaskarray(elev)[inside])
        or not np.isfinite(elev.data[inside]).all()
    ):
        raise ValueError("Missing valley elevations")
    x, y, z = x[inside], y[inside], elev.data[inside]
    design = np.column_stack((np.ones_like(x), x, y, x * x / 2, x * y, y * y / 2))
    coef, _, rank, _ = np.linalg.lstsq(design, z, rcond=None)
    if rank != 6:
        raise ValueError("Rank-deficient terrain patch")
    curv, basis = np.linalg.eigh([[coef[3], coef[4]], [coef[4], coef[5]]])
    if curv[1] <= 0 or curv[1] - curv[0] < 1:
        raise ValueError("No distinguishable convex transverse terrain curvature")
    bearing = (math.degrees(math.atan2(*basis[:, 0])) + convergence) % 180
    return {
        "true_axis_deg_mod180": round(bearing, 5),
        "radius_m": radius,
        "pixel_centres": len(z),
        "principal_curvatures_m_per_km2": (curv * 1e6 / radius**2).round(5).tolist(),
        "elevation_fit_rmse_m": round(
            float(np.sqrt(np.mean((np.sum(design * coef, axis=1) - z) ** 2))), 3
        ),
    }


def geometry(dtm, runs, index, bergalli):
    cases = json.loads(index.read_bytes())["cases"]
    station = json.loads(bergalli.read_bytes())["station_location"]
    tf = Transformer.from_crs(4326, 32632, always_xy=True)
    coords = {
        "Bergalli": station["primary_wgs84_utm32n_m"],
        "Dego": tf.transform(8.33939, 44.45176),
    }
    projection = Proj("epsg:32632")
    axes, convergence = {}, {}
    with rasterio.open(dtm) as ds:
        if ds.res != (100, 100) or ds.crs.to_epsg() != 32632:
            raise ValueError(
                "Expected the native solver's 100 m terrain mosaic in UTM32N"
            )
        for site, xy in coords.items():
            lon, lat = projection(*xy, inverse=True)
            convergence[site] = projection.get_factors(lon, lat).meridian_convergence
            axes[site] = {
                str(r): axis(ds, xy, r, convergence[site])
                for r in (1000, PRIMARY_RADIUS, 3000)
            }
    terrain_hash = digest(dtm)
    fields = []
    skipped_dates = set()
    for case in cases:
        t = case["utc_start"]
        if t[:4] == "2024":
            skipped_dates.add(t)
        if t[:4] >= "2024":
            continue
        run = runs / case["id"]
        cfg = json.loads((run / "input.json").read_bytes())
        forcing = cfg["forcing"]
        if (
            forcing["station"] != "ME00200"
            or cfg["ground"]["sha256"] != terrain_hash
            or forcing["utc"] != t
        ):
            raise ValueError(f"Different terrain or forcing in {case['id']}")
        u_path, c_path = [run / "1300" / n for n in ("U", "C")]
        vel = first_layer(u_path, cfg["grid"])
        centres = first_layer(c_path, cfg["grid"])
        if digest(u_path) != case["velocity_sha256"]:
            raise ValueError(f"Field hash mismatch in {case['id']}")
        west, south, _, _ = cfg["bounds_m"]
        values = {}
        for site, (x, y) in coords.items():
            cell = min(
                range(len(centres)),
                key=lambda k: (west + centres[k][0] - x) ** 2
                + (south + centres[k][1] - y) ** 2,
            )
            u, v, _ = vel[cell]
            direction = (math.degrees(math.atan2(-u, -v)) + convergence[site]) % 360
            values[site] = [round(math.hypot(u, v), 8), round(direction, 7)]
        fields.append(
            {
                "case": case["id"],
                "utc": t,
                "U_sha256": case["velocity_sha256"],
                "boundary": [forcing["speed_m_s"], forcing["from_deg"]],
                "at_site": values,
            }
        )
    if not fields or len(skipped_dates) != 5:
        raise ValueError("Unexpected baseline catalogue dates")
    return {
        "terrain_sha256": terrain_hash,
        "index_sha256": digest(index),
        "sites_utm32_m": coords,
        "axes": axes,
        "prior_fields": fields,
        "previously_scored_utc": sorted(skipped_dates),
    }


def component(speed, bearing, axis_deg):
    if bearing is None:
        return (speed, None) if speed < CALM else None
    along = speed * math.cos(math.radians(bearing - axis_deg))
    return abs(along), (axis_deg + (180 if along < 0 else 0)) % 360


def transfer(observed, donor_model, target_model):
    """Apply the neutral terrain's donor-to-target speed ratio and rotation."""
    speed, direction = observed
    if donor_model[0] <= 0 or target_model[0] <= 0:
        raise ValueError("Degenerate terrain transfer")
    return (
        speed * target_model[0] / donor_model[0],
        (direction + target_model[1] - donor_model[1]) % 360
        if direction is not None and speed >= CALM
        else None,
    )


def bearing_error(a, b):
    return abs((a - b + 180) % 360 - 180)


def cfd(speed, angle, fields, site):
    if angle is None or speed < CALM:
        return None
    gaps = [bearing_error(f["boundary"][1], angle) for f in fields]
    minimum = min(gaps)
    if minimum > 22.5 + 1e-8:
        return None
    terms = {}
    for f, gap in zip(fields, gaps):
        if abs(gap - minimum) > 1e-8 or f["U_sha256"] in terms:
            continue
        refspeed, refangle = f["boundary"]
        out, direction = f["at_site"][site]
        theta = math.radians(direction - refangle + angle)
        terms[f["U_sha256"]] = (out / refspeed) * complex(
            math.cos(theta), math.sin(theta)
        )
    v = speed * sum(terms.values()) / len(terms)
    return abs(v), math.degrees(math.atan2(v.imag, v.real)) % 360


def series(history, bergalli):
    data, hashes = {}, {}
    for site, code in (("Dego", "ME00338"), ("Cadibona", "ME00200")):
        v, meta = read_export(history / (code + "_2024.csv"), code)
        data[site] = {
            t: (s / 10, a if a is not None and 0 < a <= 360 else None)
            for t, s in v["speed"].items()
            for a in [v["bearing"].get(t)]
        }
        hashes[code] = meta["source_sha256"]
    b, meta, _ = load_product(bergalli)
    data["Bergalli"] = {t: (s, b["direction"].get(t)) for t, s in b["speed"].items()}
    hashes["Bergalli"] = {key: v["source_sha256"] for key, v in meta.items()}
    return data, hashes


def report(rows):
    if not rows:
        return {"hours": 0}
    names = list(rows[0][2])
    metrics = {
        m: evaluate([(o[0], p[m][0], o[1], p[m][1]) for _, o, p in rows]) for m in names
    }
    common = [
        (o, p)
        for _, o, p in rows
        if o[0] >= CALM
        and o[1] is not None
        and all(p[m][0] >= CALM and p[m][1] is not None for m in names)
    ]
    matched = {
        m: round(mean(bearing_error(o[1], p[m][1]) for o, p in common), 3)
        if common
        else None
        for m in names
    }
    return {
        "hours": len(rows),
        "methods": metrics,
        "identical_moving_hours": len(common),
        "identical_moving_direction_mae_deg": matched,
    }


def assess(data, config, shift):
    excluded = {
        datetime.fromisoformat(t.rstrip("Z")) for t in config["previously_scored_utc"]
    }
    results = {}
    for site, neighbour in (("Dego", "Bergalli"), ("Bergalli", "Dego")):
        whole, supported, sensitivities = [], [], {m: [] for m in ("1000", "3000")}
        for t, forcing in sorted(data["Cadibona"].items()):
            if t in excluded:
                continue

            def read(station):
                return data[station].get(
                    t + (shift * HOUR if station == "Bergalli" else 0 * HOUR)
                )

            obs, near = read(site), read(neighbour)
            if obs is None or near is None:
                continue
            direction = config["axes"][site][str(PRIMARY_RADIUS)][
                "true_axis_deg_mod180"
            ]
            test = component(*forcing, direction)
            if test is None:
                continue
            preds = {"pass": forcing, "valley_neighbour": near, "pass_along_axis": test}
            whole.append((t, obs, preds))
            for scale, rows in sensitivities.items():
                target_axis = config["axes"][site][scale]["true_axis_deg_mod180"]
                rows.append(
                    (t, obs, {"pass_along_axis": component(*forcing, target_axis)})
                )
            flow = cfd(*forcing, config["prior_fields"], site)
            if flow is not None:
                donor_model = cfd(*forcing, config["prior_fields"], neighbour)
                adjusted = transfer(near, donor_model, flow)
                supported.append(
                    (
                        t,
                        obs,
                        {
                            **preds,
                            "neutral_CFD_response": flow,
                            "valley_neighbour_CFD_ratio": adjusted,
                            "neutral_CFD_along_axis": component(*flow, direction),
                        },
                    )
                )
        results[site] = {
            "all": report(whole),
            "CFD_direction_supported": report(supported),
            "valley_reference_vs_CFD_ratio": report(
                [
                    (
                        t,
                        o,
                        {
                            m: p[m]
                            for m in ("valley_neighbour", "valley_neighbour_CFD_ratio")
                        },
                    )
                    for t, o, p in supported
                ]
            ),
            "semesters": {
                str(i): report([r for r in whole if (r[0].month - 1) // 6 + 1 == i])
                for i in (1, 2)
            },
            "axis_radius_sensitivity": {
                r: report(vals) for r, vals in sensitivities.items()
            },
        }
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    prepare = commands.add_parser("geometry")
    score = commands.add_parser("score")
    for sub, names in (
        (prepare, ("dtm", "runs", "catalogue", "bergalli", "output")),
        (score, ("history", "bergalli", "geometry", "output")),
    ):
        for name in names:
            sub.add_argument(name, type=Path)
    p = parser.parse_args()
    if p.action == "geometry":
        result = geometry(p.dtm, p.runs, p.catalogue, p.bergalli)
    else:
        source, hashes = series(p.history, p.bergalli)
        config = json.loads(p.geometry.read_bytes())
        result = {
            "source_sha256": hashes,
            "geometry_sha256": digest(p.geometry),
            "excluded_catalogue_hours": config["previously_scored_utc"],
            "potential_hours_before_missing_and_exclusions": 8784,
            "primary_bergalli_end": assess(source, config, 1),
            "sensitivity_bergalli_start": assess(source, config, 0),
        }
    p.output.write_text(
        json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
