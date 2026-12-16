"""Verify the frozen later-date checks and enforce the declared support of each metric."""

import hashlib
from pathlib import Path
import numpy as np
from skill_check import PRIMARY, METHODS, read, metrics, observations, angle_loss


def require(test, what):
    if not test:
        raise ValueError(what)


def scores(d):
    require(
        d["positive"] <= d["pairs"] and d["within20"] <= d["positive"],
        "20 percent denominator",
    )
    require(
        d["calm_hits"] + d["missed_calms"] == d["observed_calms"], "Miss accounting"
    )
    require(
        0 <= d["false_calms"] <= d["pairs"] - d["observed_calms"],
        "False alarm accounting",
    )
    require(
        d["direction_pairs"] <= d["vector_pairs"] <= d["pairs"],
        "Comparable vector support",
    )
    require(
        abs(d["bias_m_s"]) <= d["mae_m_s"] + 1.0e-10
        and d["mae_m_s"] <= d["rmse_m_s"] + 1.0e-10,
        "Absolute error bounds",
    )
    np.testing.assert_allclose(
        d["mean_estimated_m_s"] - d["mean_observed_m_s"], d["bias_m_s"], atol=1.0e-10
    )
    if d["mean_observed_m_s"] > 0:
        np.testing.assert_allclose(
            d["nmae"], d["mae_m_s"] / d["mean_observed_m_s"], atol=1.0e-10
        )
    else:
        require(d["nmae"] is None, "Zero wind cannot be a relative denominator")


def synthetic():
    ids = [str(i) for i in range(7)]
    records = [
        dict(
            zip(
                ids,
                [
                    dict(speed_m_s=u, from_deg=d)
                    for u, d in [
                        (0, None),
                        (0.2, 135),
                        (0.5, 360),
                        (1, 90),
                        (1, 180),
                        (1, 270),
                        (None, None),
                    ]
                ],
                strict=True,
            )
        )
    ]
    s, d, u = [a[:, 0] for a in observations(records, ids)]
    require(
        not np.isfinite(u[1]) and not np.isfinite(d[0]) and not np.isfinite(d[1]),
        "Calm bearing leaked",
    )
    np.testing.assert_allclose(u[[0, 2, 3, 4, 5]], [0j, -0.5j, -1, 1j, 1], atol=1.0e-12)
    np.testing.assert_allclose(angle_loss(np.array([-1j]), np.array([359.0])), [1.0])
    f = np.array([0.0, 0.6, 0.5, 0.4, 0.8, 1.21, 0.8])
    a = metrics(s, d, u, f, 1j * f, np.isfinite(d))
    scores(a)
    require(
        (
            a["pairs"],
            a["positive"],
            a["within20"],
            a["calm_hits"],
            a["missed_calms"],
            a["false_calms"],
        )
        == (6, 5, 2, 1, 1, 1),
        "Thresholds, ties, missing or near-zero wind",
    )
    scores(
        metrics(
            np.array([0.0]),
            np.array([np.nan]),
            np.array([0j]),
            np.array([0.0]),
            np.array([0j]),
            np.array([False]),
        )
    )


def main(data):
    synthetic()
    complete = read(data / "scores.json")
    dev = read(data / "development.json")
    for section in dev:
        require(
            complete[section] == dev[section],
            "Development window changed after extension",
        )
    require(
        [s["code"] for s in complete["stations"]] == list(PRIMARY), "Holdout roster"
    )
    pair = read(data / "paired.json")
    require(len(pair["network"]) == 19, "Need all network instruments")
    for name, days in (("development", 4), ("later_days", 5)):
        for meta in pair["network"].values():
            m = meta[name]
            require(
                m["scheduled"] == days * 24
                and m["available_speed"] >= m["available_direction"],
                "Frequency mismatch",
            )
        for code in PRIMARY:
            row = complete[name]["sites"][code]
            require(len(row["daily"]) == days, "Incomplete UTC block")
            for key, summary in row["scores"].items():
                scores(summary)
                byday = [z[key] for z in row["daily"]]
                denom = sum(q["pairs"] for q in byday)
                require(denom == summary["pairs"], "Time support changed")
                for col in (
                    "calm_hits",
                    "missed_calms",
                    "false_calms",
                    "positive",
                    "within20",
                ):
                    require(
                        sum(q[col] for q in byday) == summary[col],
                        "Counts differ on daily reduction",
                    )
                for col in ("mae_m_s", "bias_m_s"):
                    np.testing.assert_allclose(
                        sum(q[col] * q["pairs"] for q in byday) / denom,
                        summary[col],
                        atol=1.0e-10,
                    )
            require(
                len({row["scores"][key]["direction_pairs"] for key in METHODS}) == 1,
                "Unmatched directions",
            )
        paths = pair[name]["scores"]
        for col in ("pairs", "positive", "vector_pairs", "direction_pairs"):
            require(
                len(set(m[col] for m in paths.values())) == 1,
                "Unmatched direct-station comparison",
            )
        for r in paths.values():
            scores(r)
    p = read(data / "piemonte-scores.json")
    require(
        p["possible"] == 960
        and p["scores"]["pairs"]
        == sum(v["pairs"] for v in p["stations"].values())
        == 685,
        "Piedmont support",
    )
    scores(p["scores"])
    with np.load(data / "surface.npz") as f:
        marks = read(data / "wrf.json")
        require(
            len(marks) == 121 and len({d["utc"] for d in marks}) == 121,
            "Weather endpoints",
        )
        for t, w, m in zip(f["utc"], f["wind"], marks, strict=True):
            require(
                str(t) == m["utc"]
                and m["wind_sha256"]
                == hashlib.sha256(w.astype("<f4").tobytes()).hexdigest(),
                "Forecast mismatch",
            )
    print(
        "OK • interval alignment, wind conventions, counts, independent day reductions, common support and surface forcing"
    )


if __name__ == "__main__":
    main(Path(__file__).resolve().parents[1] / "data")
