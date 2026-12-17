"""Cross-check all published 3D budgets and scores without the campaign files."""

from math import isclose

import basin
import pulse
import summarize as summary
from basin import ensure, read

DATA = summary.DATA


def check_case(folder, dx, key, report):
    budget, mixes, counts = summary.inputs(folder, dx, key)
    ensure(budget == report["budget"], "Mass ledger mismatch")
    for edition, supports in counts.items():
        for support, releases in supports.items():
            for z, scores in releases.items():
                ensure(
                    report["results"][edition][support][z] == summary.compact(scores),
                    "Score mismatch",
                )
                ensure(
                    scores["measured"] + scores["below_both"] + scores["false_alarm"]
                    == scores["n"],
                    "Lost sample",
                )
                ensure(
                    scores["measured"] >= scores["within_factor_two"] >= 0,
                    "Invalid factor of two count",
                )
    return budget


def verify():
    ledger = read(DATA / "comparisons.json")
    changes = read(DATA / "axes_transport.json")
    outlet = read(DATA / "operating-point.json")
    for group in (ledger, changes):
        ensure(group["quantification_pptv"] == 30, "Detection threshold")
    scenarios = ledger["scenarios"]
    records = [
        ("main", DATA, 250, pulse.INITIAL),
        ("fine", DATA, 125, ("surface", "block")),
        ("wide", DATA / "extended", 250, ("surface", "block", "alone", "block_alone")),
    ]
    cases = {}
    for branch, folder, dx, keys in records:
        for key in keys:
            tag = branch + "-" + key
            cases[tag] = check_case(folder, dx, key, scenarios[tag])
    ensure(set(cases) == set(scenarios), "Ledger membership")
    for k, j in changes["models"].items():
        if k == "block":
            ensure(j["budget"] == cases["main-block"], "Different axis control")
            continue
        cases["axis-" + k] = check_case(DATA, 250, k, j)
    ensure(
        outlet["scenarios"]["block"] == scenarios["main-block"],
        "Different thermal control",
    )
    cases["outlet"] = check_case(DATA, 250, "outlet", outlet["scenarios"]["outlet"])
    ensure(len(cases) == 20, "Case inventory")
    for branch, count in (
        ("main-surface", 17),
        ("main-block", 29),
        ("fine-block", 24),
        ("wide-block", 28),
    ):
        g = scenarios[branch]["results"]["table"]["cell"]
        ensure(
            g["A"]["hit"] == count and (g["M"]["hit"], g["M"]["measured"]) == (1, 14),
            "Check report headline",
        )
    traces = read(DATA / "extended/first-release.json")["records"]
    ensure(len(traces) == basin.STEPS, "Independent release support")
    for i, rec in enumerate(traces):
        ensure(rec["end"] == basin.climate(i + 1).isoformat(), "Pulse time")
        for label in ("by_area_kg", "by_height_agl_kg"):
            ensure(
                isclose(sum(rec[label].values()), rec["all_kg"], abs_tol=1.0e-7),
                "Inventory partitions",
            )
    before = traces[33]
    ensure(
        isclose(
            before["all_kg"],
            cases["wide-block"]["at_1240"]["retained_kg"],
            abs_tol=1.0e-7,
        ),
        "First release",
    )
    ensure(110 < before["by_area_kg"]["south"] < 111, "Southern mass")
    wind = read(DATA / "axes.json")["panels"]
    for day, n in [(13, 1708), (14, 1815)]:
        ensure(wind[f"day_{day}"]["direction_only"]["n"] == n, "Panel support")
    ensure(read(DATA / "lidar.json")["ten"]["first"]["n"] == 112, "Lidar support")
    print(
        len(cases),
        "runs,",
        len(cases) * basin.STEPS,
        "intervals, three source-file supports and two spatial supports checked.",
    )
    print(
        "Maximum absolute mass residual over a run, kg",
        max(abs(x["cumulative_residual_kg"]) for x in cases.values()),
    )


if __name__ == "__main__":
    verify()
