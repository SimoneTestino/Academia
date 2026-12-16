"""Verify the speed tables, independent calm counts, date blocks and units without raw observations."""

from datetime import datetime, timedelta
from pathlib import Path
import math
import json

HERE = Path(__file__).resolve().parents[1]


def require(test, subject):
    if not test:
        raise ValueError(subject)


def check():
    data = json.loads((HERE / "data/weak-flow.json").read_bytes())
    require(set(data) == {"ME00338", "ME00200", "ME00045"}, "Check target roles")
    for station, r in data.items():
        periods = r["training"]
        require(len(periods) == 13, "Test months")
        for i, k in enumerate(periods):
            first = datetime.fromisoformat(k["test"] + "-01")
            start = max(datetime(2025, 5, 1), first - timedelta(days=365))
            require(
                start.isoformat() + "Z" == k["train"]
                and first.month == (11 + i) % 12 + 1,
                "Window alignment",
            )
            require(
                0 < k["resolved"] <= k["samples"] <= (first - start).days * 24,
                "Sample counts",
            )
        for name, n in (
            ("cycle", 8760),
            ("december", 360),
            ("north", 12),
            ("south", 12),
        ):
            group = r[name]
            scores = group["scores"]
            require(group["hours"] == n, "Calendar")
            require(
                {v["pairs"] for v in scores.values()} == {group["pairs"]},
                "Unmatched hours",
            )
            require(
                {v["direction_pairs"] for v in scores.values()}
                == {group["direction_pairs"]},
                "Unmatched angles",
            )
            for k, v in scores.items():
                m = v["mean_observed_m_s"]
                require(
                    math.isclose(v["nmae"] * m, v["mae_m_s"], abs_tol=1e-10),
                    "Normalisation",
                )
                require(
                    math.isclose(
                        v["mean_estimated_m_s"] - m, v["bias_m_s"], abs_tol=1e-10
                    ),
                    "Bias",
                )
                require(
                    v["observed_calms"] == v["missed_calms"] + v["calm_hits"],
                    "Calm contingency",
                )
                if "binary" in v:
                    q = v["binary"]
                    require(
                        q["hits"] + q["missed"] == v["observed_calms"],
                        "Binary contingency",
                    )
                    require(
                        q["correct_negatives"] + q["false"]
                        == v["pairs"] - v["observed_calms"],
                        "Missing predictions",
                    )
                if k in ("previous", "linear"):
                    continue
                require("binary" in v, "Separate probability test missing")
                if n > 100:
                    for alt in ("previous", "linear"):
                        contrast = v["delta_mae_vs_" + alt]
                        require(
                            math.isclose(
                                contrast["delta_mae_m_s"],
                                v["mae_m_s"] - scores[alt]["mae_m_s"],
                                abs_tol=1e-9,
                            ),
                            "Paired difference",
                        )
                        require(contrast["n_valid"] == 2000, "Bootstrap size")
        print(station, r["cycle"]["pairs"], "paired hours")
    d = data["ME00338"]["cycle"]["scores"]
    require(
        (
            d["previous"]["calm_hits"],
            d["previous"]["false_calms"],
            d["lagged"]["observed_calms"],
            d["lagged"]["calm_hits"],
        )
        == (35, 46, 81, 0),
        "Reconcile text and event counts",
    )
    print("OK • 39 training blocks, 12 panels and their separate event checks")


if __name__ == "__main__":
    check()
