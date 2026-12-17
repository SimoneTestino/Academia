"""Fast checks from the published outputs. No provider cache or OpenFOAM required."""

import math
import sys

import numpy as np
from panel import HERE, METHODS, SITES, calendar, read, require
from score import skill_set
from transport import summarise

DATA = HERE / "data"


def check_scores(v):
    count = 0
    for m, z in v["scores"].items():
        require(
            0
            <= v["common_direction"]
            <= z["resolved_pair"]
            <= v["with_vector"]
            <= z["n"]
            == v["with_speed"]
            <= v["slots"],
            "Direction or speed masks",
        )
        require(
            z["calm"] == z["miss"] + z["hits"]
            and 0 <= z["false"] <= z["n"] - z["calm"],
            "Confusion matrix",
        )
        require(0 <= z["within20"] <= z["nonzero"] <= z["n"], "Zero speed handling")
        if z["n"]:
            require(abs(z["bias"] - (z["calc"] - z["obs"])) < 1e-10, "Signed error")
            require(abs(z["mae"] / z["obs"] - z["nmae"]) < 1e-10, "Normalisation")
            require(
                abs(z["bias"]) <= z["mae"] + 1e-10 <= z["rmse"] + 2e-10,
                "Error inequalities",
            )
        count += 1
    return count


def main():
    sys.path.insert(0, str(HERE.parent / "scripts"))
    report = read(DATA / "performance.json")
    wind = read(DATA / "direct.json")
    geo = read(DATA / "geography.json")
    records = read(DATA / "checksums.json")
    repeat = read(DATA / "replication.json")
    basis = read(DATA / "projected-basis.json")
    require(
        len(wind) == report["controls"]["hours"] == len(repeat) == 24, "Native panel"
    )
    require(
        report["hours"] == len(records) == 576
        and len({r["name"] for r in basis}) == 38,
        "Panel size",
    )
    require(set(records) == {t.isoformat() + "Z" for t in calendar()}, "UTC calendar")
    require(
        max(max(z) for v in repeat.values() for z in v.values()) < 1.0e-5,
        "Direct versus linear superposition",
    )
    require(
        len(geo["piedmont"]["locations"]) == 8
        and len(geo["liguria"]["locations"]) == 19,
        "Network size",
    )
    checks = check_scores(geo["mazzucca"]["unshifted"])
    for k in ("liguria", "piedmont"):
        group = geo[k]
        checks += check_scores(group["all"])
        require(
            sum(x["with_speed"] for x in group["stations"].values())
            == group["all"]["with_speed"],
            "Matched network total",
        )
        for z in group["stations"].values():
            checks += check_scores(z)
    for code in (*SITES, "all"):
        for panel in [
            report["main"],
            report["december_events"],
            *report["months"].values(),
        ]:
            checks += check_scores(panel[code])
        if code in SITES:
            for name in ("P", "S"):
                both = report["main"][code]["scores"][name]
                spatial = geo["liguria"]["stations"][code]["scores"][name]
                require(
                    abs(both["nmae"] - spatial["nmae"]) < 1e-6,
                    "Different holdouts at the three check stations",
                )
    raw = [
        v
        for day in (5, 8)
        for v in read(HERE.parent / "data" / f"wind-{day}-regional.json")
    ]
    truth = np.empty((24, 3, 2))
    velocity = {m: np.empty((24, 3), complex) for m in METHODS}
    for i, (r, a) in enumerate(zip(raw, wind, strict=True)):
        require(a["utc"] == r["utc"] and a["utc"] in records, "Hourly mismatch")
        for j, k in enumerate(SITES):
            sensor = r["withheld"][k]["observed"]
            truth[i, j] = [sensor["speed_m_s"], sensor["from_deg"]]
        for model in METHODS:
            c = a["cases"][model]
            require(
                not set(SITES) & set(c["used"]), "Concurrent target used as a control"
            )
            require(
                c["closure"] < 1e-7 and c["mean_abs_div"] < 1e-7, "Pressure balance"
            )
            v = np.asarray(c["after"]["stations"])
            velocity[model][i] = v[:, 0] + 1j * v[:, 1]
    direct = skill_set(truth[:, :, 0], truth[:, :, 1], velocity, np.ones(24, bool))
    for k, z in direct.items():
        for m, v in z["scores"].items():
            for metric, value in v.items():
                target = report["december_events"][k]["scores"][m][metric]
                if value is None:
                    require(target is None, "Direction pairing")
                else:
                    require(
                        math.isclose(
                            float(value), float(target), rel_tol=0, abs_tol=1.0e-5
                        ),
                        f"{k} {m} {metric}",
                    )
    require(
        summarise(DATA, wind) == read(DATA / "transport.json"),
        "Transport did not reproduce",
    )
    print(
        f"Checked {checks} station-score records and 24 hours × 3 instruments × 4 wind fields against native results."
    )
    print("Recomputed tracer budgets and fixed-support receptor contrasts.")
    print(
        "These checks test reproducibility. Predictive errors are reported separately."
    )


if __name__ == "__main__":
    main()
