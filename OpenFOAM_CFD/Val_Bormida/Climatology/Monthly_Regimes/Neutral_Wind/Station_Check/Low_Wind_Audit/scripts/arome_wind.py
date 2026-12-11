"""Verify the archived Météo-France AROME France HD 10 m wind at two valley stations."""

import argparse
from datetime import datetime, timezone
from hashlib import sha256
import json
import math
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

import numpy as np

from terrain_channeling import CALM, HOUR, cfd, report, series

FIRST = datetime(2024, 1, 1)
STOP = datetime(2025, 1, 1)
REQUEST = "https://historical-forecast-api.open-meteo.com/v1/forecast?" + urlencode(
    dict(
        latitude="44.45176,44.40667",
        longitude="8.33939,8.18222",
        start_date="2024-01-01",
        end_date="2025-01-01",
        hourly="wind_speed_10m,wind_direction_10m",
        timezone="GMT",
        wind_speed_unit="ms",
        models="meteofrance_arome_france_hd",
        cell_selection="nearest",
        elevation="nan,nan",
    )
)


def capture(path):
    if path.exists() or path.with_suffix(".receipt.json").exists():
        raise FileExistsError(
            "Keep the frozen archive and use a new name for a new receipt."
        )
    with urlopen(REQUEST, timeout=60) as response:
        raw = response.read()
        status = response.status
    meta = {
        "request": REQUEST,
        "http_status": status,
        "retrieved_utc": datetime.now(timezone.utc).isoformat(),
        "sha256": sha256(raw).hexdigest(),
        "bytes": len(raw),
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(raw)
    path.with_suffix(".receipt.json").write_text(json.dumps(meta, indent=2) + "\n")


def archive(path):
    raw = path.read_bytes()
    receipt = json.loads(path.with_suffix(".receipt.json").read_bytes())
    if receipt["request"] != REQUEST or receipt["sha256"] != sha256(raw).hexdigest():
        raise ValueError(
            "Forecast archive or verification URL differs from its receipt"
        )
    records = json.loads(raw)
    if len(records) != 2:
        raise ValueError("Expected two forecast cells")
    cells, weather = {}, {}
    scientific = []
    for site, record, (expected_lat, expected_lon) in zip(
        ("Dego", "Bergalli"), records, ((44.45176, 8.33939), (44.40667, 8.18222))
    ):
        if record["utc_offset_seconds"] != 0 or record["hourly_units"] != {
            "time": "iso8601",
            "wind_speed_10m": "m/s",
            "wind_direction_10m": "°",
        }:
            raise ValueError("Unexpected forecast units or clock")
        if (
            abs(record["latitude"] - expected_lat) > 0.012
            or abs(record["longitude"] - expected_lon) > 0.012
        ):
            raise ValueError("Forecast cell is too far from the requested station")
        h = record["hourly"]
        n = int((STOP - FIRST) / HOUR) + 24
        expected = [FIRST + i * HOUR for i in range(n)]
        if [datetime.fromisoformat(x) for x in h["time"]] != expected or any(
            len(h[k]) != n for k in h
        ):
            raise ValueError("Incomplete timestamp sequence")
        vals = {}
        for t, s, a in zip(expected, h["wind_speed_10m"], h["wind_direction_10m"]):
            if s is None or a is None:
                continue
            if not math.isfinite(s) or s < 0 or not 0 <= a <= 360:
                raise ValueError("Invalid forecast vector")
            vals[t] = (s, a)
        cells[site] = {k: record[k] for k in ("latitude", "longitude", "elevation")}
        cells[site]["nonmissing_2024_UTC_instants"] = sum(t < STOP for t in vals)
        weather[site] = vals
        scientific.append([site, cells[site], h])
    signature = sha256(
        json.dumps(
            scientific, sort_keys=True, separators=(",", ":"), allow_nan=False
        ).encode()
    ).hexdigest()
    return weather, cells, signature


def vec(polar):
    s, a = polar
    if s == 0:
        return 0j
    if a is None:
        return None
    theta = math.radians(a)
    return complex(-s * math.sin(theta), -s * math.cos(theta))


def polar(v):
    return abs(v), math.degrees(math.atan2(-v.real, -v.imag)) % 360 if abs(
        v
    ) > 1e-10 else None


def interval_mean(a, b):
    # The measured speed is a scalar mean. Average speed separately from horizontal components.
    if a is None or b is None:
        return None
    v = (vec(a) + vec(b)) / 2
    return (a[0] + b[0]) / 2, polar(v)[1]


def innovation(local_measured, local_background, target_background):
    # A nonzero weak measured wind has no reliable vector orientation for this update.
    if (
        0 < local_measured[0] < CALM
        or local_measured[1] is None
        and local_measured[0] != 0
    ):
        return None
    if any(v is None for v in (vec(local_background), vec(target_background))):
        return None
    return polar(vec(target_background) + vec(local_measured) - vec(local_background))


def paired_block_interval(rows, candidate, reference):
    sessions = {}
    for t, o, p in rows:
        day_block = (t - FIRST).days // 7
        errors = sessions.setdefault(day_block, [0.0, 0])
        errors[0] += abs(p[candidate][0] - o[0]) - abs(p[reference][0] - o[0])
        errors[1] += 1
    if len(sessions) < 2:
        return None
    sums, counts = np.array(list(sessions.values())).T
    draws = np.random.default_rng(20241211).integers(
        0, len(sessions), size=(3000, len(sessions))
    )
    interval = np.quantile(
        sums[draws].sum(axis=1) / counts[draws].sum(axis=1), [0.025, 0.975]
    )
    return {
        "candidate": candidate,
        "reference": reference,
        "calendar_blocks": len(sessions),
        "paired_hours": len(rows),
        "mean_mae_difference_m_s": round(float(sums.sum() / counts.sum()), 5),
        "percentile_95_m_s": interval.round(5).tolist(),
    }


def evaluate_site(site, source, forecast, config, shift):
    other = "Dego" if site == "Bergalli" else "Bergalli"
    excluded = {
        datetime.fromisoformat(x.rstrip("Z")) for x in config["previously_scored_utc"]
    }
    whole, supported, corrected = [], [], []

    def observed(station, t):
        return source[station].get(t + shift * HOUR if station == "Bergalli" else t)

    def predicted(station, t):
        v = forecast[station]
        if station == "Bergalli":
            return v.get(t + shift * HOUR)
        return interval_mean(v.get(t), v.get(t + HOUR))

    for t, forcing in sorted(source["Cadibona"].items()):
        obs = observed(site, t)
        near = observed(other, t)
        persist = observed(site, t - HOUR)
        bg = predicted(site, t)
        other_bg = predicted(other, t)
        if t in excluded or any(x is None for x in (obs, near, persist, bg, other_bg)):
            continue
        row = {
            "pass": forcing,
            "valley_neighbour": near,
            "persistence_previous_hour": persist,
            "AROME_HD": bg,
        }
        whole.append((t, obs, row))
        flow = cfd(*forcing, config["prior_fields"], site)
        if flow is not None:
            supported.append((t, obs, {**row, "neutral_CFD_response": flow}))
        adjusted = innovation(near, other_bg, bg)
        if adjusted is not None:
            corrected.append(
                (t, obs, {**row, "AROME_HD_plus_neighbour_innovation": adjusted})
            )
    return {
        "common_all": report(whole),
        "CFD_direction_supported": report(supported),
        "AROME_vs_CFD_identical_direction": report(
            [
                (t, o, {m: p[m] for m in ("AROME_HD", "neutral_CFD_response")})
                for t, o, p in supported
            ]
        ),
        "paired_speed_uncertainty_vs_CFD": paired_block_interval(
            supported, "AROME_HD", "neutral_CFD_response"
        ),
        "paired_speed_uncertainty_vs_neighbour": paired_block_interval(
            whole, "AROME_HD", "valley_neighbour"
        ),
        "first_second_half": {
            str(i): report([r for r in whole if (r[0].month - 1) // 6 + 1 == i])
            for i in (1, 2)
        },
        "neighbour_vector_update_supported": report(corrected),
        "paired_speed_uncertainty_update": paired_block_interval(
            corrected, "AROME_HD_plus_neighbour_innovation", "AROME_HD"
        ),
    }


def score(path, history, bergalli, geometry):
    f, cells, signature = archive(path)
    source, hashes = series(history, bergalli)
    cfg = json.loads(geometry.read_bytes())
    return {
        "model": "Météo-France AROME France HD, 10 m wind, archived latest-run time series via Open-Meteo",
        "model_docs": "https://open-meteo.com/en/docs/historical-forecast-api",
        "request": REQUEST,
        "content_sha256_without_server_timing": signature,
        "cells": cells,
        "station_source_sha256": hashes,
        "native_response_source_sha256": sha256(geometry.read_bytes()).hexdigest(),
        "potential_2024_UTC_hours": 8784,
        "excluded_prior_2024_test_hours": cfg["previously_scored_utc"],
        "primary_bergalli_end": {s: evaluate_site(s, source, f, cfg, 1) for s in f},
        "sensitivity_bergalli_start": {
            s: evaluate_site(s, source, f, cfg, 0) for s in f
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="command", required=True)
    get = subs.add_parser("capture")
    get.add_argument("archive", type=Path)
    run = subs.add_parser("score")
    for n in ("archive", "history", "bergalli", "geometry", "output"):
        run.add_argument(n, type=Path)
    a = parser.parse_args()
    if a.command == "capture":
        capture(a.archive)
    else:
        results = score(a.archive, a.history, a.bergalli, a.geometry)
        a.output.write_text(
            json.dumps(results, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
        )
