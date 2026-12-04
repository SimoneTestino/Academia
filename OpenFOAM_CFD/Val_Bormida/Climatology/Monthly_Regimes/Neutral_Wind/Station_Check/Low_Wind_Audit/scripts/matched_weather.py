"""Compare observed light winds at Dego under common reference weather in three half-years."""
import argparse
from bisect import bisect_right
from collections import defaultdict
from pathlib import Path

from neighbors import write_json
from raw_audit import read_export

YEARS = (2023, 2024, 2025)
CUTOFF = (7, 10)


def cells(target, reference):
    pair = target["speed"].keys() & reference["speed"].keys()
    strata = defaultdict(lambda: [0, 0])
    n = 0
    for t in pair:
        if (t.month, t.day) < CUTOFF:
            continue
        n += 1
        speed = reference["speed"][t]
        bearing = reference["bearing"].get(t)
        if speed >= 5 and (bearing is None or not 0 < bearing <= 360):
            continue
        sector = "calm" if speed < 5 else ("N", "E", "S", "W")[int((bearing+45) % 360 // 90)]
        key = (t.month, t.hour // 6, bisect_right((5, 20, 50), speed), sector)
        strata[key][0] += 1
        strata[key][1] += int(target["speed"][t] < 5)
    return strata, n


def compare(raw, controls, code):
    matrix, counts, receipts = {}, {}, {}
    for year in YEARS:
        dego, dego_meta = read_export(raw / f"ME00338_{year}.csv", "ME00338")
        other, other_meta = read_export(controls / f"{code}_{year}.csv", code)
        matrix[year], counts[year] = cells(dego, other)
        receipts[year] = {"Dego": dego_meta["source_sha256"], code: other_meta["source_sha256"]}
    common = set.intersection(*(set(c) for c in matrix.values()))
    estimates = {}
    for minimum in (1, 5, 10):
        support = {k: min(matrix[y][k][0] for y in YEARS) for k in sorted(common)}
        support = {k: v for k, v in support.items() if v >= minimum}
        total = sum(support.values())
        estimates[minimum] = {
            "shared_cells": len(support), "total_reference_weight": total,
            "paired_hours_in_retained_cells": {y: sum(matrix[y][k][0] for k in support) for y in YEARS},
            "dego_standardized_fraction_below_0p5": {
                y: (sum(w * matrix[y][k][1] / matrix[y][k][0] for k, w in support.items()) / total
                    if total else None) for y in YEARS}}
    return {"source_sha256": receipts, "all_paired_hours": counts, "estimates": estimates}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("dego", type=Path)
    cli.add_argument("controls", type=Path)
    cli.add_argument("--out", type=Path, default=Path(__file__).resolve().parents[1] / "data/matched-weather.json")
    args = cli.parse_args()
    write_json(args.out, {
        "question": "Does the July–December decline in recorded weak winds at Dego persist within the same measured reference wind regimes?",
        "population": "10 July–31 December in 2023, 2024 and 2025; a separate paired UTC sample for each reference.",
        "method": "Stratify by calendar month, six-hour UTC block, reference mean speed (<0.5, 0.5–<2, 2–<5, >=5 m/s) and wind-from quadrant centred on N/E/S/W. Pool calm reference directions. Exclude unmeasurable directions for other speeds. Apply the smallest three-year cell count as a common weight. Primary minimum five observations per year and cell; show one and ten as sensitivities.",
        "interpretation": "Descriptive adjustment on shared reference conditions only. The sites have different exposures. Reference conditions do not establish local stability, sensor history or a causal attribution. Supported observations within a weather episode are correlated.",
        "reference_stations": {code: compare(args.dego, args.controls, code) for code in ("ME00214", "ME00334")}})
