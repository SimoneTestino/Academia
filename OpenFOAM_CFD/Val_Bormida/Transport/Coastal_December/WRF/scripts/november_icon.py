"""Verify ICON-2I calm detection in all 720 UTC intervals of November 2026."""

import argparse
from datetime import datetime, timedelta, timezone
from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import mean
import sys

from compare_icon import MODEL, SITES, acquire as acquire_icon, interval

START = datetime(2026, 11, 1, tzinfo=timezone.utc)
HOUR = timedelta(hours=1)
TIMES = [START + i * HOUR for i in range(721)]
LABELS = {
    "ME00338": "DEGO - GIRINI",
    "ME00200": "COLLE DI CADIBONA",
    "ME00045": "SAVONA - ISTITUTO NAUTICO",
}
CALM = 0.5


def acquire_observed(folder, extract):
    folder.mkdir(parents=True, exist_ok=True)
    for code, label in LABELS.items():
        data, receipt = extract(code, label, 2026, "01/11", "30/11")
        path = folder / f"{code}_2026_11.csv"
        path.write_bytes(data)
        path.with_suffix(".json").write_text(json.dumps(receipt, indent=2) + "\n")


def observed_at(values, t):
    speed = values["speed"].get(t)
    angle = values["bearing"].get(t)
    if speed is None:
        return None, None
    speed /= 10  # OMIRL audit retains the provider precision as integer tenths.
    return speed, angle if speed >= CALM and angle is not None and 0 < angle <= 360 else None


def predicted_at(grid, i):
    speeds = grid["speed_m_s"][i:i + 2]
    angles = grid["from_deg"][i:i + 2]
    if not all(v is not None and math.isfinite(v) and v >= 0 for v in speeds):
        return None, None
    if not all(a is not None and math.isfinite(a) and 0 <= a <= 360 for a in angles):
        return mean(speeds), None
    return interval(speeds, angles)


def score(pairs):
    errors, speeds, angles = [], [], []
    tp = fp = fn = tn = 0
    for (o, a), (v, b) in pairs:
        speeds.append(o)
        errors.append(v - o)
        if o < CALM:
            tp += int(v < CALM)
            fn += int(v >= CALM)
        else:
            fp += int(v < CALM)
            tn += int(v >= CALM)
        if a is not None and b is not None:
            angles.append(abs((b - a + 180) % 360 - 180))
    return dict(paired_hours=len(speeds), observed_mean_m_s=mean(speeds) if speeds else None,
                speed_mae_m_s=mean(map(abs, errors)) if errors else None,
                bias_m_s=mean(errors) if errors else None,
                nmae=sum(map(abs, errors)) / sum(speeds) if sum(speeds) else None,
                observed_calms=tp + fn, forecast_calms=tp + fp,
                true_positives=tp, false_positives=fp, false_negatives=fn, true_negatives=tn,
                calm_recall=tp / (tp + fn) if tp + fn else None,
                calm_precision=tp / (tp + fp) if tp + fp else None,
                direction_pairs=len(angles), direction_mae_deg=mean(angles) if angles else None)


def evaluate(snapshot, observed_dir, read_export):
    body = snapshot.read_bytes()
    raw = json.loads(body)
    if (raw["model"] != MODEL or set(raw["stations"]) != set(SITES)
            or raw["step_hours"] != 1 or datetime.fromisoformat(raw["first_utc"]) != TIMES[0]
            or datetime.fromisoformat(raw["last_utc"]) != TIMES[-1]):
        raise ValueError("Unexpected ICON model, stations or interval endpoints")
    stations = {}
    for site, (_, _, code) in SITES.items():
        grid = raw["stations"][site]
        if len(grid["speed_m_s"]) != len(TIMES) or len(grid["from_deg"]) != len(TIMES):
            raise ValueError(f"{site}: incomplete endpoint timeline")
        values, meta = read_export(observed_dir / f"{code}_2026_11.csv", code)
        if (meta["requested_first_utc"] != "2026-11-01T00:00Z"
                or meta["requested_last_utc"] != "2026-11-30T23:00Z" or meta["expected_hours"] != 720):
            raise ValueError(f"{site}: OMIRL interval differs from November UTC")
        pairs, common, prior = [], [], []
        missing_obs, missing_icon = [], []
        for i, t in enumerate(TIMES[:-1]):
            naive = t.replace(tzinfo=None)  # OMIRL reports GMT start times.
            obs = observed_at(values, naive)
            pred = predicted_at(grid, i)
            previous = observed_at(values, naive - HOUR)
            if obs[0] is None:
                missing_obs.append(t.isoformat())
            if pred[0] is None:
                missing_icon.append(t.isoformat())
            if obs[0] is None or pred[0] is None:
                continue
            pairs.append((obs, pred))
            if previous[0] is not None:
                # Match BOTH bearings as well as both speeds for this benchmark.
                common_angle = obs[1] if pred[1] is not None and previous[1] is not None else None
                common.append(((obs[0], common_angle), pred))
                prior.append(((obs[0], common_angle), previous))
        stations[site] = dict(omirl_code=code, omirl_sha256=meta["source_sha256"],
                              provider_rows=meta["provider_rows"], quality_flags=meta["validity_flags"],
                              rejected=meta["excluded_rows"],
                              unresolved_observed_bearing_codes=meta["direction_codes_outside_1_to_360"],
                              missing_observed_speed_hours_utc=missing_obs,
                              missing_icon_speed_hours_utc=missing_icon, icon=score(pairs),
                              same_hours_as_one_hour_persistence=dict(icon=score(common), persistence=score(prior)))
    return dict(model=MODEL, first_interval_utc=TIMES[0].isoformat(), end_exclusive_utc=TIMES[-1].isoformat(),
                expected_hours_per_station=720, calm_strictly_below_m_s=CALM, snapshot_sha256=sha256(body).hexdigest(),
                stations=stations)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("climatology", type=Path, help="directory containing the OMIRL acquire.py adapter")
    p.add_argument("audit", type=Path, help="directory containing raw_audit.py")
    p.add_argument("observed", type=Path)
    p.add_argument("snapshot", type=Path)
    p.add_argument("result", type=Path)
    p.add_argument("--fetch-observed", action="store_true")
    p.add_argument("--fetch-icon", action="store_true")
    args = p.parse_args()
    sys.path[:0] = [str(args.audit.resolve()), str(args.climatology.resolve())]
    from raw_audit import read_export
    if args.fetch_observed:
        from acquire import extract
        acquire_observed(args.observed, extract)
    if args.fetch_icon:
        args.snapshot.write_text(json.dumps(acquire_icon(TIMES), separators=(",", ":"), allow_nan=False) + "\n")
    result = evaluate(args.snapshot, args.observed, read_export)
    args.result.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
