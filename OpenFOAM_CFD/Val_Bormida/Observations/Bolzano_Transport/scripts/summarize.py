"""Check source-weighted ledgers, time support and matched sampling-window changes."""

import argparse
from pathlib import Path

import basin as b
import flow
import numpy as np
import pulse
import sample
from basin import ensure

DATA = b.HERE / "data"


def inputs(folder, dx, test):
    key = f"{test}-{dx}.json"
    tracer = b.read(folder / ("pulse-" + key))
    wind = b.read(folder / ("wind-" + tracer["fields"] + f"-{dx}.json"))
    samples = b.read(folder / ("samples-" + key))
    check = b.read(folder / ("assessment-" + key))
    field, k, dt, _, full = pulse.CASES[test]
    ensure(
        wind["method"] == field
        and wind["spacing"] == dx
        and wind["archives"] == flow.INPUT,
        "Wind provenance",
    )
    mesh = b.read(folder / f"mesh-{dx}.json")
    ensure(
        mesh["mesh"] == wind["mesh"]
        and check["field"] == field
        and tracer["test"] == test,
        "Grid or case",
    )
    ensure(
        check["K_factor"] == tracer["K_factor"] == k
        and check["dt"] == tracer["dt"] == dt,
        "Changed numerics",
    )
    history = tracer["intervals"]
    ensure(len(history) == len(wind["intervals"]) == b.STEPS, "Coverage")
    balance = 0.0
    exits = {p: 0.0 for p in ("west", "east", "south", "north", "top", "ground")}
    peak = 0.0
    for i, (r, w) in enumerate(zip(history, wind["intervals"], strict=True)):
        ensure(
            r["time"] == b.climate(i + 1).isoformat() == w["end"]
            and r["phi"] == w["hashes"]["phi"],
            "Wrong forcing",
        )
        ensure(
            r["steps"] * dt == 600
            and r["max_abs_res_kg_s"] < 2.0e-8
            and r["minimum"] >= -1.0e-15,
            "Scalar checks",
        )
        ensure(
            w["closure"] < 1.0e-8
            and w["max_abs_div"] < 1.0e-7
            and w["mean_abs_div"] < 1.0e-10,
            "Air projection",
        )
        ensure(
            not i or r["preceding"] == history[i - 1]["end_sha"], "Uncoupled history"
        )

        # Independent 600 s overlap with [07:00,08:00) and [12:45,14:15).
        def covered(a, z):
            return max(0, min((i + 1) * 600, z) - max(i * 600, a))

        amount = (
            covered(0, 3600) * 150.0 / 3600.0 * full
            + covered(20700, 26100) * 450.0 / 5400.0
        )
        ensure(
            abs(r["input_kg"] - amount) < 1.0e-9
            and abs(balance - r["before_kg"]) < 1.0e-7,
            "Out-of-phase pulse",
        )
        for p, q in r["exit_kg"].items():
            exits[p] += q
        closure = balance + amount - sum(r["exit_kg"].values()) - r["after_kg"]
        peak = max(peak, abs(closure))
        ensure(
            abs(closure + r["residual_kg"]) < 1.0e-10 and abs(closure) < 1.0e-5,
            "Window mass ledger",
        )
        balance = r["after_kg"]
        if i == 33:
            before = dict(
                end=r["time"],
                retained_kg=balance,
                south_kg=exits["south"],
                rest_kg=sum(exits.values()) - exits["south"],
            )
    ensure(
        abs(exits["ground"]) < 1.0e-8
        and abs(tracer["input_kg"] - (600 if full else 450)) < 1.0e-8,
        "Inventory",
    )
    residual = tracer["input_kg"] - balance - sum(exits.values())
    ensure(
        abs(residual) < 1.0e-4 and abs(residual - tracer["residual_kg"]) < 1.0e-9,
        "Cumulative closure",
    )
    for edition, n in (("table", 79), ("matched", 79), ("archive", 84)):
        ensure(
            np.shape(samples[edition]) == (n, 2)
            and np.isfinite(samples[edition]).all(),
            "Sample alignment",
        )
        for support in ("cell", "square"):
            report = check["results"][edition][support]
            ensure(sum(r["n"] for r in report.values()) == n, "Sampling loss")
            for part, r in report.items():
                ensure(
                    r["measured"] == r["hit"] + r["miss"]
                    and r["modelled"] == r["hit"] + r["false_alarm"],
                    "Detection",
                )
                ensure(r["modelled"] + r["below_both"] + r["miss"] == r["n"], "Counts")
                if edition != "archive":
                    expected = (28, 14) if part == "M" else (51, 51)
                    ensure(
                        (r["n"], r["measured"]) == expected, "Detection limit changed"
                    )
    memo = dict(
        mass_kg=tracer["input_kg"],
        end_kg=balance,
        maximum_residual_kg=peak,
        exits_kg=exits,
        at_1240=before,
        cumulative_residual_kg=residual,
        peak_Courant=tracer["peak_co"],
        max_abs_div=max(r["max_abs_div"] for r in wind["intervals"]),
        charge=check["pulse_by_handoff_kg"],
    )
    return memo, samples, check["results"]


def compact(score):
    return {
        k: v
        for k, v in score.items()
        if k
        in (
            "n",
            "measured",
            "hit",
            "miss",
            "false_alarm",
            "rank",
            "rank_model_tied",
            "site_peak_rank",
            "range_omitting_one",
            "mean_absolute_pptv",
            "nmae",
            "bias_pptv",
            "within_factor_two",
            "additive_bound_min_nmae",
        )
    }


def comparisons(pair, survey, subtract):
    left, right = pair
    out = {}
    for edition in survey:
        results = {}
        x, y = np.array(left[edition]), np.array(right[edition])
        for z in ("M", "A"):
            used = [k for k, r in enumerate(survey[edition]) if r.site.startswith(z)]
            res = {}
            for i, h in enumerate(("cell", "square")):
                primary = x[used, i]
                other = y[used, i]
                delta = primary - other
                if subtract:
                    ensure(delta.min() > -1.0e-4, "Negative contribution")
                res[h] = dict(
                    n=len(used),
                    mean_change=float(np.mean(delta)),
                    mae=float(np.mean(abs(delta))),
                    max_abs_change=float(np.max(abs(delta))),
                    sum_ratio=float(delta.sum() / primary.sum())
                    if primary.sum() > 0
                    else None,
                    detections_gained=int(((primary >= 30) & (other < 30)).sum()),
                    detections_lost=int(((primary < 30) & (other >= 30)).sum()),
                )
            results[z] = res
        out[edition] = results
    return out


def run(a):
    survey = sample.read_samples(a)
    out = {}
    compare = {}
    registry = {}
    phases = [
        ("main", DATA, 250, pulse.INITIAL),
        ("fine", DATA, 125, ("surface", "block")),
        ("wide", DATA / "extended", 250, ("surface", "block", "alone", "block_alone")),
    ]
    for name, folder, dx, cases in phases:
        for test in cases:
            key = name + "-" + test
            if a.partial and not (folder / f"assessment-{test}-{dx}.json").exists():
                continue
            summary, pred, scores = inputs(folder, dx, test)
            registry[key] = pred
            report = {
                ed: {
                    h: {z: compact(value) for z, value in cond.items()}
                    for h, cond in v.items()
                }
                for ed, v in scores.items()
            }
            out[key] = dict(budget=summary, results=report)
            print(
                key,
                "12:40",
                round(summary["at_1240"]["retained_kg"], 5),
                " ".join(
                    f"{z} {r['hit']}/{r['measured']} {r['nmae']:.3f}"
                    for z, r in report["table"]["cell"].items()
                ),
                flush=True,
            )
    ops = []
    for name in ("main", "wide"):
        for earlier, later in (("surface", "alone"), ("block", "block_alone")):
            ops.append((name + "-" + earlier, name + "-" + later, True))
    for k in ("block", "surface"):
        for size in ("wide", "fine"):
            ops.append((size + "-" + k, "main-" + k, False))
    for x, y in (
        ("surface", "half_dt"),
        ("block", "block_half_dt"),
        ("block", "surface"),
        ("surface", "column"),
        ("surface", "base"),
        ("surface", "half_K"),
        ("surface", "double_K"),
    ):
        ops.append(("main-" + x, "main-" + y, False))
    for one, two, positive in ops:
        if a.partial and (one not in registry or two not in registry):
            continue
        compare[one + "_minus_" + two] = comparisons(
            [registry[one], registry[two]], survey, positive
        )
    if a.partial:
        return
    ensure(len(out) == 16 and len(compare) == 15, "Incomplete assessment")
    final = dict(
        scenarios=out, change_pptv=compare, quantification_pptv=sample.THRESHOLD
    )
    path = DATA / "comparisons.json"
    if a.write:
        b.save(path, final)
    ensure(b.read(path) == final, "Different diagnostics")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("archives", type=Path)
    p.add_argument("--partial", action="store_true")
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    ensure(not (a.write and a.partial), "Partial outputs are local only")
    run(a)
