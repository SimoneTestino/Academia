"""Cross-check the coverage of the three most frequent wind classes at Dego–Girini.

Acquire the five public OMIRL wind CSVs and their checksums using
BORMIDA_HISTORY_CACHE=cache python ../acquire.py --station ME00338 --from-year 2021 --to-year 2025
from this module's directory, then run:
python leave_one_year_out.py --cache cache --output coverage.json
No temperature, concentration, second-station observations or dispersion outputs enter this check.
"""
import argparse
import calendar
from collections import Counter
import json
from pathlib import Path

from regimes import VALLEY, YEARS, parse, wind_class


def classify_year(cache, year):
    src = cache / f"{VALLEY}_{year}.csv"
    series, _, receipt = parse(src)
    if receipt["station"] != VALLEY or receipt["year"] != year:
        raise ValueError(f"{src.name} has an unexpected source station or year")
    classes = [Counter() for _ in range(12)]
    valid = [0] * 12
    for instant, speed in series["speed"].items():
        if instant.year != year:
            raise ValueError("A speed record is outside the annual extract")
        month = instant.month - 1
        valid[month] += 1
        label = wind_class(speed, series["direction"].get(instant))
        if label is not None:
            classes[month][label] += 1
    return classes, valid, receipt["sha256"]


def select(counts):
    # This is the same descending-frequency, then alphabetic ordering as regimes.build.
    ordered = sorted(counts, key=lambda k: (-counts[k], k))
    if len(ordered) < 3:
        raise ValueError("Fewer than three observed classes in the training fold")
    cut = counts[ordered[2]]
    tied = [k for k in ordered if counts[k] == cut]
    return ordered[:3], tied, any(k not in ordered[:3] for k in tied)


def coverage(counts, selected):
    total = sum(counts.values())
    if not total:
        raise ValueError("Monthly coverage requires at least one classifiable observation")
    hit = sum(counts[k] for k in selected)
    return {"covered": hit, "classifiable": total, "fraction": hit/total}


def combined(rows):
    covered, total = 0, 0
    for row in rows:
        covered += row["covered"]
        total += row["classifiable"]
    return {"covered": covered, "classifiable": total, "fraction": covered/total}


def evaluate(cache, reference):
    years = list(YEARS)
    annual = {year: classify_year(cache, year) for year in years}
    total_counts = [sum((annual[y][0][m] for y in years), Counter()) for m in range(12)]
    baseline = []
    for m, counts in enumerate(total_counts):
        chosen, _, _ = select(counts)
        cat = reference["months"][m]
        if (counts != cat["class_counts"] or chosen != [r["wind_class"] for r in cat["regimes"]]
                or sum(counts.values()) != cat["classified_wind_hours"]):
            raise ValueError(f"Month {m+1} differs from the original five-year catalogue")
        baseline.append({"month": m+1, "selected": chosen, **coverage(counts, chosen)})
    folds = []
    for year in years:
        monthly = []
        for m in range(12):
            test = annual[year][0][m]
            training = total_counts[m]-test
            chosen, tied, ambiguous = select(training)
            # Retain exactly three classes. A tie only changes membership when it
            # crosses the cut between ranks 3 and 4; report both definitions.
            valid = annual[year][1][m]
            n = sum(test.values())
            expected = 24 * calendar.monthrange(year, m+1)[1]
            monthly.append({"month": m+1, "selected": chosen, "training_counts": dict(training),
                            "held_out_counts": dict(test), "training": coverage(training, chosen),
                            "held_out": coverage(test, chosen),
                            "five_year_selection_on_held_out": coverage(test, baseline[m]["selected"]),
                            "classes_tied_at_third": tied if len(tied)>1 else [],
                            "tie_across_selection_boundary": ambiguous,
                            "training_hours_at_third": training[chosen[2]],
                            "expected_hours": expected,"valid_speed_hours":valid,
                            "missing_speed_hours":expected-valid,"unclassified_direction_hours":valid-n})
        folds.append({"held_out_year": year, "training_years":[y for y in years if y!=year],
                      "held_out":combined(r["held_out"] for r in monthly),
                      "five_year_selection_on_held_out":combined(r["five_year_selection_on_held_out"] for r in monthly),
                      "training":combined(r["training"] for r in monthly),
                      "expected_hours":sum(r["expected_hours"] for r in monthly),
                      "valid_speed_hours":sum(r["valid_speed_hours"] for r in monthly),
                      "months":monthly})
    months=[(f["held_out_year"],row) for f in folds for row in f["months"]]
    extremes = {}
    for kind, extremum in (("minimum",min),("maximum",max)):
        year,row=extremum(months,key=lambda pair:pair[1]["held_out"]["fraction"])
        extremes[kind]={"year":year,"month":row["month"],**row["held_out"]}
    return {"station":VALLEY,"years":years,"source_sha256":{str(y):annual[y][2] for y in years},
            "classification":"Dego hourly wind. CALM below 0.5 m/s, otherwise eight 45-degree direction sectors. Non-calm hours require a valid bearing. Times are UTC interval starts.",
            "selection":"Three highest monthly pooled counts from the four training years. Alphabetical ties follow the original catalogue. Each held-out hour is counted once.",
            "five_year_fit":combined(baseline),"five_year_months":baseline,
            "held_out_pooled":combined(f["held_out"] for f in folds),
            "training_pooled_including_repeat_hours":combined(f["training"] for f in folds),
            "held_out_monthly_extremes":extremes,
            "ties_across_selection_boundary":[[y,r["month"]] for y,r in months if r["tie_across_selection_boundary"]],
            "all_equalities_at_rank_three":[[y,r["month"]] for y,r in months if r["classes_tied_at_third"]],
            "folds":folds}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--reference",type=Path,default=Path(__file__).with_name("monthly-regimes.json"))
    args=parser.parse_args()
    result=evaluate(args.cache,json.loads(args.reference.read_bytes()))
    args.output.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+"\n")
    print(json.dumps({k:result[k] for k in ("held_out_pooled","five_year_fit","held_out_monthly_extremes","ties_across_selection_boundary","all_equalities_at_rank_three")},indent=2))


if __name__=="__main__":
    main()
