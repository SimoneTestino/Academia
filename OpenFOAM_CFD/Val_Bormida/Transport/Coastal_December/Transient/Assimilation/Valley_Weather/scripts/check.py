"""Cross-check the published temperature and local-wind summaries offline."""

import json
from math import isclose, isfinite
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(name):
    return json.loads((DATA / (name + ".json")).read_bytes())


def verify():
    sources = read("temperatures")
    require(
        len(sources) == len({row["sha256"] for row in sources}) == 8,
        "Unexpected input list",
    )
    require(
        sum(s["accepted"] for s in sources) == 55096
        and sum(s["expected"] for s in sources) == 57024,
        "Check input coverage",
    )
    for s in sources:
        require(
            s["counts"]["Dati validi"] == s["accepted"] <= s["expected"],
            "Missing or invalid data",
        )
    seasons = read("contrast")
    results = read("local-state")
    require(
        set(results["experiments"]) == {"ME00045", "ME00200", "ME00338"}, "Stations"
    )
    controls = {
        "temperature": "lagged",
        "history": "lagged",
        "both": "lagged",
        "donors_temperature": "donors",
    }
    accepted = {k: True for k in controls}
    for key, hours in (("cycle", 8760), ("december", 360)):
        window = seasons[key]
        require(sum(window["by_month"].values()) == hours, "Calendar")
        require(len(window["results"]) == 4, "Thermal differences")
        for record in window["results"].values():
            partition = record["same_utc"]
            require(
                partition["all"]["n"]
                == partition["day"]["n"] + partition["night"]["n"]
                <= hours,
                "Overlap",
            )
            for z in partition.values():
                require(z["n"] == z["calm"]["n"] + z["other"]["n"], "Incomplete strata")
            require(
                len({x["n"] for x in record["thermometer_offset_hours"].values()}) == 1,
                "Offset clocks",
            )
        for site, data in results["experiments"].items():
            subset = data["scores"][key]
            require(
                subset["thermometers_complete"]["pairs"]
                <= subset["matched"]["pairs"]
                <= hours,
                "Unpaired support",
            )
            for run in subset.values():
                observed = set()
                for r in run["scores"].values():
                    require(
                        r["pairs"] == run["pairs"]
                        and r["direction_pairs"] == run["direction_pairs"],
                        "Station masks",
                    )
                    require(
                        r["calm_hits"] + r["missed_calms"] == r["observed_calms"],
                        "Misses",
                    )
                    require(
                        r["within20"] <= r["positive"] <= r["pairs"],
                        "Positive denominator",
                    )
                    require(
                        isfinite(r["nmae"])
                        and isclose(r["mae_m_s"], r["nmae"] * r["mean_observed_m_s"]),
                        "NMAE",
                    )
                    observed.add(r["observed_calms"])
                    if "binary" in r:
                        b = r["binary"]
                        require(
                            b["hits"] + b["missed"] == r["observed_calms"]
                            and b["false"] + b["correct_negatives"]
                            == r["pairs"] - r["observed_calms"],
                            "Classifier mask",
                        )
                require(len(observed) == 1, "Observed calms")
            rows = subset["matched"]["scores"]
            for method, ref in controls.items():
                m, c = rows[method], rows[ref]
                improved = (
                    all(
                        m[v] < c[v]
                        for v in ("mae_m_s", "vector_mae_m_s", "direction_mae_deg")
                    )
                    and m["calm_hits"] >= c["calm_hits"]
                    and m["false_calms"] <= c["false_calms"]
                )
                require(
                    improved
                    == all(results["requirements"][site][key][method].values()),
                    "Station verdict",
                )
                accepted[method] &= improved
    require(accepted == results["eligible"], "Decision")
    a = results["experiments"]["ME00338"]["scores"]["cycle"]["matched"]["scores"]
    require(
        (a["both"]["calm_hits"], a["both"]["missed_calms"], a["both"]["within20"])
        == (0, 81, 5141),
        "Dego summary",
    )
    print(
        "Four thermometers, three targets, two periods and four paired tests verified."
    )
    print(
        "Passed every station and period:",
        [name for name, test in accepted.items() if test],
    )


if __name__ == "__main__":
    verify()
