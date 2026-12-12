"""Evaluate alternate surface products at the same sites. No choice per station."""

import argparse
import json
from pathlib import Path
import subprocess
from urllib.parse import urlencode

import numpy as np

from compare_icon import MODEL, TIMES
from surface_verification import scores, load, CALM

PRODUCTS = {"icon": MODEL, "arome": "meteofrance_arome_france_hd"}


def fetch(sites, product):
    params = dict(
        latitude=",".join(str(s["latitude"]) for s in sites.values()),
        longitude=",".join(str(s["longitude"]) for s in sites.values()),
        start_date=TIMES[0].date().isoformat(),
        end_date=TIMES[-1].date().isoformat(),
        hourly="wind_speed_10m,wind_direction_10m",
        wind_speed_unit="ms",
        timezone="UTC",
        cell_selection="nearest",
        elevation=",".join(["nan"] * len(sites)),
        models=product,
    )
    url = "https://historical-forecast-api.open-meteo.com/v1/forecast?" + urlencode(
        params
    )
    body = subprocess.check_output(
        ["curl", "-fsSL", "--retry", "2", "--max-time", "50", url]
    )
    loc = json.loads(body)
    if len(loc) != len(sites):
        raise ValueError("Incomplete station list")
    out = {}
    for i, (k, s) in enumerate(sites.items()):
        r = loc[i]
        if (
            r.get("location_id", 0) != i
            or r["utc_offset_seconds"] != 0
            or r["hourly_units"]
            != {"time": "iso8601", "wind_speed_10m": "m/s", "wind_direction_10m": "°"}
            or max(abs(s[c] - r[c]) for c in ("latitude", "longitude")) > 0.025
            or r["hourly"]["time"][:97] != [t.strftime("%Y-%m-%dT%H:%M") for t in TIMES]
        ):
            raise ValueError(f"{k}: unexpected grid, units or timestamps")
        out[k] = {v: r[v] for v in ("latitude", "longitude", "elevation")}
        out[k].update(
            speed_m_s=r["hourly"]["wind_speed_10m"][:97],
            from_deg=r["hourly"]["wind_direction_10m"][:97],
        )
    return dict(model=product, source=url, stations=out)


def compare(network, data, refresh):
    sites = {
        k: s for k, s in sorted(load(network)["stations"].items()) if s["eligible"]
    }
    path = data / "alternate-input.json"
    if refresh:
        if path.exists():
            raise FileExistsError("Use a new folder for a new snapshot")
        payload = {m: fetch(sites, product) for m, product in PRODUCTS.items()}
        path.write_text(
            json.dumps(payload, separators=(",", ":"), allow_nan=False) + "\n"
        )
    products = load(path)
    output = {}
    for k, s in sites.items():
        obs = [
            s["hours"].get(t.strftime("%Y-%m-%dT%H:%M:%SZ")) or {} for t in TIMES[:-1]
        ]
        v = np.array([a.get("speed_m_s") for a in obs], float)
        d = np.array([a.get("from_deg") for a in obs], float)
        directional = (v >= CALM) & (d > 0) & (d <= 360)
        pairs = {}
        for m, product in PRODUCTS.items():
            if product != products[m]["model"]:
                raise ValueError("Wrong product")
            cell = products[m]["stations"][k]
            speed = np.array(cell["speed_m_s"], float)
            theta = np.array(cell["from_deg"], float)
            if (
                speed.shape != (97,)
                or theta.shape != (97,)
                or not np.all((speed >= 0) & (theta >= 0) & (theta <= 360))
            ):
                raise ValueError(f"{k}: incomplete {m} series")
            vec = -1j * speed * np.exp(-1j * np.deg2rad(theta))
            pairs[m] = np.stack((vec[:-1], vec[1:]))
            directional &= np.abs(pairs[m].mean(axis=0)) >= CALM
        output[k] = {m: scores(v, d, pair, directional) for m, pair in pairs.items()}
        print(s["name"], *(f"{output[k][m]['nmae']:.1%}" for m in PRODUCTS))
    (data / "alternate-scores.json").write_text(
        json.dumps(output, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path)
    p.add_argument("network", type=Path)
    p.add_argument("--fetch", action="store_true")
    args = p.parse_args()
    compare(args.network, args.data, args.fetch)
