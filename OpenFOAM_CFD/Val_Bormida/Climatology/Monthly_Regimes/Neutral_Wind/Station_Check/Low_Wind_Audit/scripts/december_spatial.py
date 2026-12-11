"""Retrospective fixed-gain spatial wind analysis on the December verification hours."""

import argparse
from datetime import datetime
import hashlib
import json
from pathlib import Path
import sys
from urllib.parse import urlencode

from arome_wind import innovation, interval_mean
from december_verification import START, STOP, HOUR
from raw_audit import read_export
from terrain_channeling import report

NAMES = ("Dego", "Mazzucca")
COORDS = ((44.45176, 8.33939), (44.38325, 8.28381))
REQUEST = "https://historical-forecast-api.open-meteo.com/v1/forecast?" + urlencode(
    {
        "latitude": ",".join(str(p[0]) for p in COORDS),
        "longitude": ",".join(str(p[1]) for p in COORDS),
        "start_date": "2026-12-05",
        "end_date": "2026-12-11",
        "hourly": "wind_speed_10m,wind_direction_10m",
        "timezone": "GMT",
        "wind_speed_unit": "ms",
        "models": "meteofrance_arome_france_hd",
        "cell_selection": "nearest",
        "elevation": "nan,nan",
    }
)


def signature(content):
    return hashlib.sha256(
        json.dumps(
            content, sort_keys=True, separators=(",", ":"), allow_nan=False
        ).encode()
    ).hexdigest()


def read_archive(path):
    records = json.loads(path.read_bytes())
    if len(records) != len(NAMES):
        raise ValueError("Expected the two requested cells")
    times = [START + i * HOUR for i in range(168)]
    result, info, values = {}, {}, []
    for name, coord, rec in zip(NAMES, COORDS, records):
        if (
            abs(coord[0] - rec["latitude"]) > 0.012
            or abs(coord[1] - rec["longitude"]) > 0.012
        ):
            raise ValueError("Unrecognised cell")
        if rec["utc_offset_seconds"] != 0 or rec["hourly_units"] != {
            "time": "iso8601",
            "wind_speed_10m": "m/s",
            "wind_direction_10m": "°",
        }:
            raise ValueError("Unexpected units or clock")
        data = rec["hourly"]
        if [datetime.fromisoformat(t) for t in data["time"]] != times or any(
            len(v) != len(times) for v in data.values()
        ):
            raise ValueError("Time sequence or lengths differ")
        info[name] = {k: rec[k] for k in ("latitude", "longitude", "elevation")}
        rows = {}
        for t, s, b in zip(times, data["wind_speed_10m"], data["wind_direction_10m"]):
            if s is None or b is None:
                continue
            if not (0 <= s < float("inf") and 0 <= b <= 360):
                raise ValueError("Invalid wind")
            rows[t] = (s, b)
        result[name] = rows
        values.append(
            [
                name,
                info[name],
                [(t.isoformat(), rows.get(t)) for t in times if t <= STOP],
            ]
        )
    return result, info, signature(values)


def evaluate(window, cache, archive, catalogue):
    sys.path.insert(0, str(catalogue.resolve().parent))
    from compare import (
        field_response,
        from_deg,
        moving,
        nearest_response,
        sector,
        vector,
    )

    forecast, cells, digest = read_archive(archive)
    dego, _ = read_export(cache / "ME00338.csv", "ME00338")
    cad, _ = read_export(cache / "ME00200.csv", "ME00200")
    snap = json.loads((window / "december-mazzucca-wind.json").read_bytes())[
        "provider_clock_samples_m_s_from_deg"
    ]
    native = json.loads((window / "december-native-comparison.json").read_bytes())[
        "rows"
    ]
    prior = json.loads(catalogue.read_bytes())["fields"]
    passed = [f for f in prior if f["family"] == "Cadibona"]
    valley = {f["id"][:2]: f for f in prior if f["family"] == "Mazzucca"}
    standalone = []
    paired = []
    corrected = []
    cfd = []
    cfd_all = []
    experiment = {}
    native_times = {
        datetime.fromisoformat(r["interval_start_utc"].rstrip("Z")): r for r in native
    }
    for t in sorted(dego["speed"]):
        if not START <= t < STOP:
            continue
        obs = [dego["speed"][t] / 10, dego["bearing"].get(t)]
        if obs[1] is not None and not 0 < obs[1] <= 360:
            obs[1] = None
        target, donor = [
            interval_mean(forecast[site].get(t), forecast[site].get(t + HOUR))
            for site in NAMES
        ]
        if target is None:
            continue
        standalone.append((t, obs, {"AROME_Dego": target}))
        near = snap.get((t + HOUR).isoformat())  # OPAS CET start, OMIRL UTC start.
        if near is None:
            continue
        models = {"Mazzucca_measured": near, "AROME_Dego": target}
        paired.append((t, obs, models.copy()))
        adjusted = innovation(near, donor, target) if donor is not None else None
        if adjusted is not None:
            models["spatial_analysis"] = adjusted
            corrected.append((t, obs, models.copy()))
        passage = cad["speed"].get(t)
        direction = cad["bearing"].get(t)
        eligible = (
            passage is not None
            and moving(passage / 10, direction)
            and nearest_response(passed, direction, "boundary") is not None
        )
        response_case = (
            valley.get(sector(near[1])) if eligible and moving(*near) else None
        )
        if response_case is not None:
            projected = vector(*near) * field_response(response_case, "boundary")
            models["current_CFD_response"] = [
                float(abs(projected)),
                from_deg(projected),
            ]
            cfd_all.append(
                (t, obs, {"current_CFD_response": models["current_CFD_response"]})
            )
            if adjusted is not None:
                cfd.append((t, obs, models.copy()))
        if t in native_times:
            experiment[t.isoformat() + "Z"] = {
                "Dego_observed": obs,
                "Mazzucca_AROME": donor,
                **models,
                "direct_OpenFOAM": native_times[t]["mazzucca_CFD"],
            }
    master = json.loads((window / "december-verification.json").read_bytes())[
        "three_station_supported_by_OPAS_hours_ahead_of_utc"
    ]["1"]
    if (
        report(cfd_all)["methods"]["current_CFD_response"]
        != master["methods"]["valley_CFD_response"]
    ):
        raise ValueError("The original frozen CFD control failed exact replay.")
    return {
        "period_utc_start_inclusive": str(START),
        "period_utc_end_exclusive": str(STOP),
        "request": REQUEST,
        "forecast_cells": cells,
        "forecast_scientific_sha256": digest,
        "stations_and_inputs": {
            f.name: hashlib.sha256(f.read_bytes()).hexdigest()
            for f in (
                cache / "ME00338.csv",
                cache / "ME00200.csv",
                window / "december-mazzucca-wind.json",
                catalogue,
                window / "december-native-comparison.json",
                window / "december-verification.json",
            )
        },
        "AROME_all_Dego": report(standalone),
        "paired_donor_and_target": report(paired),
        "spatial_analysis_eligible": report(corrected),
        "all_four_frozen_support": report(cfd),
        "two_direct_cases": experiment,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--url", action="store_true", help="Print exact anonymous archive URL"
    )
    cli.add_argument(
        "paths",
        type=Path,
        nargs="*",
        metavar="PATH",
        help="Data, OMIRL cache, forecast response, CFD catalogue, output JSON",
    )
    args = cli.parse_args()
    if args.url:
        print(REQUEST)
    elif len(args.paths) == 5:
        *inputs, output = args.paths
        output.write_text(
            json.dumps(evaluate(*inputs), indent=2, allow_nan=False) + "\n"
        )
    else:
        cli.error("Supply exactly five paths or --url.")
