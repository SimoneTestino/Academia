"""Evaluate frozen wind-response libraries and station estimates on 5–10 December 2026."""

import argparse
import json
import math
import sys
from collections import defaultdict
from datetime import datetime, timedelta
from hashlib import sha256
from pathlib import Path

from raw_audit import read_export
from wind_skill import evaluate

START = datetime(2026, 12, 5)
STOP = datetime(2026, 12, 11)
HOUR = timedelta(hours=1)


def opas_extract(path):
    body = path.read_bytes()
    receipt = json.loads(path.with_suffix(".receipt.json").read_bytes())
    if receipt["sha256"] != sha256(body).hexdigest() or not receipt["source"].endswith(
        "/SV-MAZZUCCA-MONTENOTTE.json"
    ):
        raise ValueError("OPAS wind source differs from the receipt")
    samples = {}
    for row in json.loads(body):
        t = datetime.strptime(row["STR_DATA_OSSERVAZIONE"], "%d-%m-%Y %H")
        if (
            not START <= t < STOP + 2 * HOUR
            or row["VALIDAZIONE"] != "OPERATORE_PRIMO_LIVELLO"
        ):
            continue
        if row["VEL. VENTO"] is None or row["DIR. VENTO"] is None:
            continue
        speed, angle = float(row["VEL. VENTO"]), float(row["DIR. VENTO"])
        if (
            t.isoformat() in samples
            or not math.isfinite(speed)
            or speed < 0
            or not 0 <= angle <= 360
        ):
            raise ValueError("Repeated or invalid OPAS wind sample")
        samples[t.isoformat()] = [speed, angle or 360]
    return {
        "source": receipt["source"],
        "original_sha256": receipt["sha256"],
        "provider_clock_samples_m_s_from_deg": samples,
    }


def scores(rows):
    if not rows:
        return {"hours": 0}
    methods = rows[0][1].keys()
    return {
        "hours": len(rows),
        "first_utc": rows[0][0].isoformat() + "Z",
        "last_utc": rows[-1][0].isoformat() + "Z",
        "methods": {name: evaluate([row[name] for _, row in rows]) for name in methods},
    }


def assess(cache, snapshot, catalogue, parameters):
    sys.path.insert(0, str(catalogue.parent))
    sys.path.insert(0, str(parameters.parent))
    from compare import (
        field_response,
        from_deg,
        moving,
        nearest_response,
        sector,
        vector,
    )
    from model import features, predict

    fields = json.loads(catalogue.read_bytes())["fields"]
    cad = [r for r in fields if r["family"] == "Cadibona"]
    maz = {r["id"][:2]: r for r in fields if r["family"] == "Mazzucca"}
    inputs = {}
    hashes = {
        p.name: sha256(p.read_bytes()).hexdigest()
        for p in (snapshot, catalogue, parameters)
    }
    for code in ("ME00200", "ME00338"):
        channels, meta = read_export(cache / (code + ".csv"), code)
        hashes[code] = meta["source_sha256"]
        inputs[code] = {
            t: (speed / 10, channels["bearing"].get(t))
            for t, speed in channels["speed"].items()
            if START <= t < STOP
        }
    if any(datetime.fromisoformat(r["utc"].rstrip("Z")) >= START for r in cad):
        raise ValueError(
            "Catalogue contains a field from within or after the test period"
        )
    opas = json.loads(snapshot.read_bytes())
    obs = {
        datetime.fromisoformat(k): v
        for k, v in opas["provider_clock_samples_m_s_from_deg"].items()
    }
    pass_data, dego = inputs["ME00200"], inputs["ME00338"]
    times = sorted(pass_data.keys() & dego.keys())
    if not times:
        raise ValueError("No paired OMIRL speeds for the verification window")
    p = json.loads(parameters.read_bytes())
    speeds, vectors = predict(
        p,
        features(
            times, [pass_data[t][0] for t in times], [pass_data[t][1] for t in times]
        ),
    )
    all_pairs = []
    paired_cfd = []
    by_clock = defaultdict(dict)
    for t, fitted, (ue, vn) in zip(times, speeds, vectors):
        observed, angle = dego[t]
        if angle is not None and not 0 < angle <= 360:
            angle = None
        speed, bearing = pass_data[t]
        est_dir = (
            from_deg(complex(ue, vn))
            if fitted >= 0.5 and math.isfinite(ue) and math.isfinite(vn)
            else None
        )
        base = {
            "pass_only": (
                observed,
                speed,
                angle,
                bearing if moving(speed, bearing) else None,
            ),
            "station_transfer": (observed, float(fitted), angle, est_dir),
        }
        all_pairs.append((t, base))
        if not moving(speed, bearing):
            continue
        response = nearest_response(cad, bearing, "boundary")
        if response is None:
            continue
        pred = vector(speed, bearing) * response
        supported = {
            **base,
            "pass_CFD_response": (observed, float(abs(pred)), angle, from_deg(pred)),
        }
        paired_cfd.append((t, supported))
        for shift in (0, 1, 2):
            reading = obs.get(t + shift * HOUR)
            if reading is None or not moving(*reading):
                continue
            case = maz.get(sector(reading[1]))
            if case is None:
                continue
            projected = vector(*reading) * field_response(case, "boundary")
            by_clock[shift][t] = {
                **supported,
                "valley_only": (observed, reading[0], angle, reading[1]),
                "valley_CFD_response": (
                    observed,
                    float(abs(projected)),
                    angle,
                    from_deg(projected),
                ),
            }
    clocks = {k: scores(sorted(by_clock[k].items())) for k in (0, 1, 2)}
    common = set.intersection(*(set(by_clock[k]) for k in (0, 1, 2)))
    same = {k: scores([(t, by_clock[k][t]) for t in sorted(common)]) for k in (0, 1, 2)}
    days = sorted({t.date() for t in times})
    primary = sorted(by_clock[1].items())
    return {
        "window_utc": "2026-12-05T00:00Z/2026-12-11T00:00Z (end exclusive)",
        "scope": "Independent times following the December 4 release. Dego is the evaluation station. These are simultaneous reconstructions using frozen coefficients or rescaled/rotated neutral CFD vectors, not native December solves or meteorological forecasts. Sector support: 22.5 degrees for Cadibona; available sectors in the frozen Mazzucca catalogue only. The separate November-only joint-NW predictor is not used. Temporal verification does not make Dego a new spatial holdout. Speed NMAE and calm rules follow wind_skill.py.",
        "potential_hours": 144,
        "source_sha256": hashes,
        "opas_original_sha256": opas["original_sha256"],
        "observed_hours": {s: len(rows) for s, rows in inputs.items()},
        "observed_opas_hours_in_snapshot": len(obs),
        "all_paired": scores(all_pairs),
        "pass_direction_supported": scores(paired_cfd),
        "three_station_supported_by_OPAS_hours_ahead_of_utc": clocks,
        "identical_hours_all_clock_options": same,
        "primary_CET_start_by_UTC_date": {
            str(day): scores([(t, r) for t, r in primary if t.date() == day])
            for day in days
        },
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("cache", type=Path)
    cli.add_argument("opas_snapshot", type=Path)
    cli.add_argument("catalogue", type=Path)
    cli.add_argument("parameters", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument(
        "--capture-opas",
        type=Path,
        help="Build a snapshot from the original provider JSON and its receipt",
    )
    args = cli.parse_args()
    if args.capture_opas:
        args.opas_snapshot.write_text(
            json.dumps(opas_extract(args.capture_opas), indent=2) + "\n"
        )
    result = assess(args.cache, args.opas_snapshot, args.catalogue, args.parameters)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
