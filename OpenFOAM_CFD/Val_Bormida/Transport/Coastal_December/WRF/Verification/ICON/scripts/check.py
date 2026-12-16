"""Independent reductions of the released station tables. Runs offline with Python 3."""

import math
from datetime import datetime, timedelta
from pathlib import Path
import json

MAIN = Path(__file__).resolve().parents[1] / "data"
COUNT = (
    "pairs",
    "positive",
    "within20",
    "observed_calms",
    "calm_hits",
    "missed_calms",
    "false_calms",
    "direction_pairs",
    "vector_pairs",
)


def read(name):
    return json.loads((MAIN / (name + ".json")).read_bytes())


def require(result, msg):
    if not result:
        raise ValueError(msg)


def close(a, b):
    if not math.isclose(a, b, abs_tol=1.0e-7, rel_tol=1.0e-7):
        raise ValueError((a, b))


def reduce_metrics(group, total):
    for k in COUNT:
        require(sum(x[k] for x in group) == total[k], ("tally", k))
    err = sum(r["pairs"] * r["mae_m_s"] for r in group)
    denom = sum(r["pairs"] * r["mean_observed_m_s"] for r in group)
    close(err / total["pairs"], total["mae_m_s"])
    close(err / denom, total["nmae"])
    if "daily_days" in total:
        daysets = [r["daily"] for r in group if r["daily"]["days"]]
        require(
            sum(x["days"] for x in daysets) == total["daily_days"],
            "Incomplete-day selection",
        )
        close(
            sum(x["sum_absolute_difference_m_s"] for x in daysets)
            / sum(x["sum_observed_m_s"] for x in daysets),
            total["daily_nmae"],
        )
    for k, metric in (
        ("direction_pairs", "direction_mae_deg"),
        ("vector_pairs", "vector_mae_m_s"),
    ):
        if total[k]:
            close(
                sum(r[k] * (r[metric] or 0.0) for r in group) / total[k], total[metric]
            )


def verify():
    years = read("annual")
    months = read("months")
    support = read("annual-support")
    roster = years["axis"]
    require(
        len(roster) == 19 and len(months) == 12 and len(support) == 228,
        "Inventory mismatch",
    )
    periods = [(i, k) for k in months for i in range(len(roster))]
    require(
        sorted(periods) == sorted((x["index"], x["month"]) for x in support),
        "Station-month coverage",
    )
    for x in support:
        begin = datetime.fromisoformat(x["month"] + "-01")
        last = begin - timedelta(hours=1)
        require(last.isoformat() + "Z" == x["fit_end_utc"], "Training leakage")
        require(
            last.day * 24 == x["train_hours"] >= x["train_observed"], "Training window"
        )
    for period, block in [
        ("cycle", years["cycle"]),
        ("new", years["new"]),
        *months.items(),
    ]:
        require(list(block["sites"]) == roster, "Column order")
        for family, values in block["pooled"].items():
            for method, total in values.items():
                rows = [
                    x[family]["scores"][method]
                    for x in block["sites"].values()
                    if x[family]["pairs"]
                ]
                reduce_metrics(rows, total)
                for r in rows:
                    require(
                        r["observed_calms"] == r["calm_hits"] + r["missed_calms"],
                        "Calm mismatch",
                    )
                    require(
                        r["pairs"] >= r["positive"] >= r["within20"],
                        "Bad tolerance support",
                    )
        for code, station in block["sites"].items():
            for family in block["pooled"]:
                rows = station[family].get("scores", {})
                for k in ("pairs", "positive", "direction_pairs", "vector_pairs"):
                    require(
                        len(set(r[k] for r in rows.values())) <= 1,
                        "Different samples within family",
                    )
                if period not in ("new", "cycle") or family == "lag":
                    continue
                for method, total in rows.items():
                    if family == "station" and method not in (
                        "neighbours",
                        "nearest",
                        "sectors",
                    ):
                        continue
                    sub = [
                        m["sites"][code][family]["scores"][method]
                        for dt, m in months.items()
                        if (period == "cycle" or "2026-01" <= dt <= "2026-10")
                        and m["sites"][code][family]["pairs"]
                    ]
                    reduce_metrics(sub, total)
    y = years["cycle"]
    require(
        sum(s["measured"] for s in y["sites"].values()) == 147914, "Network coverage"
    )
    d = y["sites"]["ME00338"]["station"]["scores"]["neighbours"]
    require(
        (d["pairs"], d["observed_calms"], d["calm_hits"], d["daily"]["days"])
        == (8759, 81, 0, 364),
        "Dego record changed",
    )
    for yr, info in read("skill").items():
        require(
            info["test_days"] == {"2025": 31, "2026": 15}[yr], "Winter time support"
        )
        for alg, total in info["overall"].items():
            r = [
                item["scores"][alg]
                for item in info["sites"].values()
                if "sectors" in item.get("scores", {})
            ]
            require(
                len(r) == total["stations"]
                and sum(t["pairs"] for t in r) == total["hours"],
                "Winter coverage",
            )
            close(
                total["nmae"],
                sum(t["mae_m_s"] * t["pairs"] for t in r)
                / sum(t["mean_observed_m_s"] * t["pairs"] for t in r),
            )
    pie = read("piedmont")
    for alg in ("icon", "wrf"):
        r = [item[alg] for k, item in pie.items() if k != "pooled" and item["coverage"]]
        reduce_metrics(r, pie["pooled"][alg])
    print(
        "OK • training dates, twelve calendar blocks, 19 mast records, paired metrics and independent error reductions"
    )


if __name__ == "__main__":
    verify()
