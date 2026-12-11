"""Score archived neutral wind fields against station measurements on identical intervals."""

import argparse
import hashlib
import json
import math
from pathlib import Path
from statistics import mean

CALM_M_S = 0.5
SPEED_TARGET = 0.20


def ratio(a, b):
    return round(a / b, 6) if b else None


def evaluate(rows):
    observed = [r[0] for r in rows]
    estimated = [r[1] for r in rows]
    if not observed or any(not math.isfinite(x) or x < 0 for x in observed + estimated):
        raise ValueError("A cohort requires finite, nonnegative paired speeds.")
    errors = [p - o for o, p in zip(observed, estimated)]
    absolute_sum = sum(map(abs, errors))
    mean_observed = mean(observed)
    nmae = ratio(absolute_sum, sum(observed))
    low = [v < CALM_M_S for v in observed]
    predicted_low = [v < CALM_M_S for v in estimated]
    hits = sum(o and p for o, p in zip(low, predicted_low))
    false_alarms = sum(not o and p for o, p in zip(low, predicted_low))
    angles = [
        abs((dp - do + 180) % 360 - 180)
        for o, p, do, dp in rows
        if min(o, p) >= CALM_M_S and do is not None and dp is not None
    ]
    return {
        "pairs": len(rows),
        "observed_mean_m_s": round(mean_observed, 6),
        "model_mean_m_s": round(mean(estimated), 6),
        "mae_m_s": round(absolute_sum / len(rows), 6),
        "bias_m_s": round(mean(errors), 6),
        "rmse_m_s": round(math.sqrt(mean(x * x for x in errors)), 6),
        "nmae_ratio": nmae,
        "meets_project_speed_target_on_sample": absolute_sum
        <= SPEED_TARGET * sum(observed)
        if mean_observed
        else None,
        "observed_calm": sum(low),
        "predicted_calm": sum(predicted_low),
        "hits": hits,
        "misses": sum(low) - hits,
        "false_alarms": false_alarms,
        "correct_noncalm": len(low) - sum(low) - false_alarms,
        "calm_recall": ratio(hits, sum(low)),
        "false_alarm_ratio": ratio(false_alarms, sum(predicted_low)),
        "direction_pairs": len(angles),
        "direction_mae_deg": round(mean(angles), 3) if angles else None,
    }


def native_comparison(catalogue, independent):
    def read(path):
        return json.loads(path.read_bytes())

    cases = read(catalogue)["cases"]
    report = read(independent)
    by_id = {r["id"]: r for r in cases}
    if len(by_id) != len(cases) or len({r["utc_start"] for r in cases}) != len(cases):
        raise ValueError("Catalogue contains duplicate cases or UTC hours.")
    target = report["rows"]
    if {r["case"] for r in target} != {
        r["id"] for r in cases if r["utc_start"].startswith("2024-")
    } or len({r["case"] for r in target}) != len(target):
        raise ValueError("Bergalli cohort must cover each 2024 case exactly once.")
    cohorts = {}

    def dego(cases):
        return {
            method: evaluate(
                [
                    (
                        r["dego"]["observed_speed_m_s"],
                        r[site][f"{field}_speed_m_s"],
                        r["dego"]["observed_from_deg"],
                        r[site][f"{field}_from_deg"],
                    )
                    for r in cases
                ]
            )
            for method, site, field in (
                ("CFD", "dego", "model"),
                ("pass_only", "cadibona", "observed"),
            )
        }

    cohorts["dego_catalogue"] = dego(cases)
    cohorts["dego_2024_shared_cases"] = dego([by_id[r["case"]] for r in target])
    for r in target:
        original = by_id[r["case"]]
        if (
            original["utc_start"] != r["interval_start_utc"]
            or original["velocity_sha256"] != r["field_sha256"]
            or original["cadibona"]["observed_speed_m_s"] != r["raw_pass_m_s"]
        ):
            raise ValueError(f"Different field or forcing at {r['case']}")
    for clock in ("end", "start_sensitivity"):
        sample = [r for r in target if r[f"bergalli_{clock}_m_s"] is not None]
        cohorts[f"bergalli_2024_{clock}"] = {
            method: evaluate(
                [
                    (
                        r[f"bergalli_{clock}_m_s"],
                        r[key],
                        r[f"bergalli_{clock}_from_deg"],
                        r["native_from_deg"]
                        if method == "CFD"
                        else by_id[r["case"]]["cadibona"]["observed_from_deg"]
                        if method == "pass_only"
                        else None,
                    )
                    for r in sample
                ]
            )
            for method, key in (
                ("CFD", "native_model_m_s"),
                ("CFD_bilinear", "bilinear_model_m_s"),
                ("pass_only", "raw_pass_m_s"),
            )
        }
    return {
        "method": "NMAE = sum absolute speed errors / sum observed speeds. Null when the denominator is zero. "
        "The 0.20 speed target is a project criterion; meeting it alone cannot establish domain performance. "
        "Direction is the shortest absolute circular difference on moving pairs with both bearings. The Bergalli bilinear spatial sensitivity is evaluated for speed only.",
        "calm_below_m_s": CALM_M_S,
        "target_nmae_ratio": SPEED_TARGET,
        "scope": "36 retrospective hours selected using Dego regimes, including 5 hours in 2024 at independent site Bergalli. "
        "Bergalli measures instantaneous speed at the interval endpoint, Dego an hourly mean. Equal weights within each cohort. No annual or out-of-sample claim.",
        "input_sha256": {
            p.name: hashlib.sha256(p.read_bytes()).hexdigest()
            for p in (catalogue, independent)
        },
        "cohorts": cohorts,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("catalogue", "bergalli", "output"):
        cli.add_argument(name, type=Path)
    args = cli.parse_args()
    args.output.write_text(
        json.dumps(
            native_comparison(args.catalogue, args.bergalli), indent=2, allow_nan=False
        )
        + "\n"
    )
