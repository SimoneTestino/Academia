"""Check the block control and three registered wind-axis sensitivities together."""

import argparse
from itertools import combinations
from pathlib import Path

import basin as b
import flow
import numpy as np
import sample
import summarize as sq
from basin import ensure


def run(a):
    survey = sample.read_samples(a)
    coef = b.read(sq.DATA / "axes.json")["panels"]["day_13"]["direction_only"][
        "signed_rotation_deg"
    ]
    trial = {"literal": 0.0, "quarter": 90.0, "aligned": coef}
    ensure(
        tuple(trial) == flow.HYPOTHESES and 100 < coef < 120,
        "Trial list or offset changed",
    )
    control = b.read(sq.DATA / "wind-block-250.json")["intervals"]
    results = {}
    registry = {}
    weights = []
    for kind in ["block", *trial]:
        history = b.read(sq.DATA / f"wind-{kind}-250.json")["intervals"]
        summary, pred, scores = sq.inputs(sq.DATA, 250, kind)
        registry[kind] = pred
        if kind != "block":
            act = []
            for reference, field in zip(control, history, strict=True):
                ensure(
                    all(
                        reference[k] == field[k]
                        for k in ("end", "K_sha", "donors", "min_weight", "max_weight")
                    ),
                    "Changed baseline input",
                )
                j = field["jet"]
                ensure(
                    j["angle_deg"] == trial[kind] and 0 <= j["max_weight"] <= 1,
                    "Different lidar correction",
                )
                act.append(
                    {
                        k: v
                        for k, v in j.items()
                        if k not in ("angle_deg", "profile_sha256")
                    }
                )
                if j["max_weight"] == 0:
                    ensure(
                        reference["hashes"] == field["hashes"],
                        "Changed wind with no accepted gate",
                    )
            if weights:
                ensure(act == weights, "Changed lidar range or taper")
            else:
                weights = act
        report = {
            ed: {
                h: {z: sq.compact(value) for z, value in cond.items()}
                for h, cond in v.items()
            }
            for ed, v in scores.items()
        }
        results[kind] = dict(
            rotation_deg=trial.get(kind), budget=summary, results=report
        )
        print(
            kind,
            "12:40",
            round(summary["at_1240"]["retained_kg"], 5),
            " ".join(
                f"{z} {r['hit']}/{r['measured']} FA {r['false_alarm']} nMAE {r['nmae']:.3f}"
                for z, r in report["table"]["cell"].items()
            ),
        )
    contrasts = {
        right + "_minus_" + left: sq.comparisons(
            (registry[right], registry[left]), survey, False
        )
        for left, right in combinations(registry, 2)
    }
    ensure(len(contrasts) == 6 and len(weights) == 66, "Missing comparison")
    report = dict(
        models=results,
        gates_used=sum(v["max_weight"] > 0 for v in weights),
        time_slots=len(weights),
        total_gates=sum(v["accepted"] for v in weights),
        max_weight=float(np.max([v["max_weight"] for v in weights])),
        comparisons_pptv=contrasts,
        quantification_pptv=sample.THRESHOLD,
    )
    path = sq.DATA / "axes_transport.json"
    if a.write:
        b.save(path, report)
    ensure(b.read(path) == report, "Different axes ledger")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archives", type=Path)
    p.add_argument("--write", action="store_true")
    run(p.parse_args())
