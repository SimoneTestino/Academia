"""Reconcile the archived counters without downloading wind records or reading caches."""

from math import isclose
from statistics import mean

from records import HERE, ORIGINAL, N, read, require

D = HERE / "data"


def checked_fraction(row, n):
    t = row["tenths"]
    require(
        row["n"] == n and len(t) == 11 and sum(t) + row["above_one"] == n,
        "Speed frequency table",
    )
    require(all(v >= 0 for v in t), "Negative count")
    total = 0
    for part in row["directions"].values():
        require(
            sum(value for name, value in part.items() if name != "n") == part["n"],
            "Direction codes",
        )
        total += part["n"]
    require(total == n, "Incomplete classification")
    return sum(t[:5]) / n


def count_calms(tables, sensors):
    fractions = []
    for k in sensors:
        row = tables[k]["matched"]
        n = row["slots"]
        require(n >= 2160 and row["eligible"], "Slot threshold")
        year = row["years"]
        first = checked_fraction(row["pre"], 3 * n)
        last = checked_fraction(row["post"], 2 * n)
        fractions.append((first, last))
        for target, interval in [
            ("pre", ("2021", "2022", "2023")),
            ("post", ("2025", "2026")),
        ]:
            for j in range(11):
                require(
                    sum(year[y]["tenths"][j] for y in interval)
                    == row[target]["tenths"][j],
                    "Years differ",
                )
    return fractions


def check():
    source = read(D / "receipts.json")
    history = read(D / "change.json")
    tables = history["sites"]
    shared = history["comparison"]["all"]
    require(len(source) == 19 and set(source) == set(tables), "Station list")
    require(sum(len(x["series"]) for x in source.values()) == 153, "Coverage windows")
    for k, s in source.items():
        rows = list(tables[k]["months"].values())
        require(
            len(rows) == 71 and sum(t["expected"] for t in rows) == N, "Missing month"
        )
        require(
            sum(t["accepted"] for t in rows) == s["accepted_speed"], "Station total"
        )
        require(
            all(0 <= sum(t["tenths"]) <= t["accepted"] <= t["expected"] for t in rows),
            "Coverage",
        )
    require(
        sum(x["accepted_speed"] for x in source.values()) == 875034, "Total valid time"
    )
    require(sum(source[k]["accepted_speed"] for k in ORIGINAL) == 460324, "Baseline")
    require(sum(x["checked_speed"] for x in source.values()) == 122596, "Overlaps")
    sensors = shared["eligible"]
    require(
        len(sensors) == 17
        and set(sensors)
        == {k for k, x in tables.items() if x["matched"]["slots"] >= 2160},
        "Exclusions",
    )
    rates = count_calms(tables, sensors)
    require(
        sum(v < u for u, v in rates) == shared["calm"]["fall"] == 17, "Change count"
    )
    for i, period in enumerate(("pre", "post")):
        require(
            isclose(
                100 * mean(x[i] for x in rates),
                shared["calm"][period]["equal_weight_pct"],
            ),
            "Station weighting",
        )
    early = read(D / "earlier.json")
    alt = {**tables, early["station"]: early["replay"]}
    require(early["alternate_version_for_year"] == 2023, "Earlier retrieval")
    require(sum(v < u for u, v in count_calms(alt, sensors)) == 17, "Archive stability")
    eq = read(D / "equipment.json")["inventory"]["ME00338"]
    require(
        eq["coordinate_match"]
        and eq["counts"]["WSP"] == 1
        and eq["equipment_page"] == 3,
        "2022 source",
    )
    dego = tables["ME00338"]
    require(dego["matched"]["slots"] == 7902, "Dego support")
    when = dego["dates"]["through_two"]["2024"]
    require(
        when["break_utc"] == "2024-07-10"
        and when["before"]["in_bin"] == 200
        and when["after"]["in_bin"] == 0,
        "Window",
    )
    summer = read(D / "maxima.json")
    peak = read(D / "peak-check.json")
    require(set(summer) == set(sensors) == set(peak["sites"]), "Summer sites")
    pairs = [s for years in summer.values() for s in years.values()]
    require(len(pairs) == 51, "Summer windows")
    for k, total in peak["quality"].items():
        require(sum(x[k] for x in pairs) == total, "Coincident pairs")
    require(
        peak["quality"]
        == dict(
            valid=104553,
            checked=111178,
            mean_above_maximum=0,
            disagreement=0,
            absent_mean_here=0,
            absent_mean_in_annual=0,
        ),
        "Summer QC",
    )
    require(
        all(
            x["provider_rows"]["maximum"].get("explicitly_empty")
            for x in summer["ME00214"].values()
        ),
        "Missing channel",
    )
    for number, count in ((1, 16), (5, 13)):
        key = "minimum_" + str(number)
        group = peak["weighted"][key]
        require(
            len(group["sites"]) == 16 and group["excluded"] == ["ME00214"],
            "Maximum support",
        )
        rates = []
        for station in group["sites"]:
            z = peak["sites"][station]["control"]
            pair = z[key]
            require(
                240 <= pair["weight"] <= z["slots"] and z["slots"] >= 720,
                "Common support",
            )
            left, right = pair["adjusted"]
            require(
                isclose(left["maximum_m_s"], right["maximum_m_s"], abs_tol=1e-10),
                "Different maxima",
            )
            rates.append((left["calm"], right["calm"]))
        entry = group["adjusted"]["calm"]
        require(
            sum(b + 1e-12 < a for a, b in rates) == entry["falls"] == count
            and entry["rises"] == 0,
            "Change at common maxima",
        )
        for idx, name in enumerate(("before", "after")):
            require(isclose(mean(x[idx] for x in rates), entry[name]), "Peak weighting")
    print(
        "19 stations, 875034 means, 17 calendar comparisons and 16 maximum-adjusted comparisons verified"
    )


if __name__ == "__main__":
    check()
