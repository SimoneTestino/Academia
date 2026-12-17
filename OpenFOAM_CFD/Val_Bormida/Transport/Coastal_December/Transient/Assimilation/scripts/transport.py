"""Pair the projected wind fields with the actual 12-hour tracer calculations.

All concentrations below describe a passive rate of 1 g/s. The independent
speed scores do not furnish errors or calibration factors for concentrations.
"""

import argparse
from pathlib import Path

import numpy as np
from panel import HERE, METHODS, SITES, install, read, require, save
from score import trend

ROOT = HERE.parent / "data"
SOURCES = ("ferrania", "cengio")
MODES = {"P": 60, "S": 60, "H": 60, "L": 60, "L30": 30}
BEFORE = {"S": "P", "H": "S", "L": "H", "L30": "L"}


def name(day, site, key):
    return f"{day}-{site}-panel{key[0]}_tag-{MODES[key]}"


def fields(stage, data, write):
    dest = data / "direct.json"
    if stage is None:
        return read(dest)
    rows = []
    for day, centre in ((5, 8), (8, 11)):
        for hour in range(centre - 6, centre + 6):
            period = f"0{day}-{hour:02d}"
            row = read(stage / "fields" / ("202612" + period + ".json"))
            require(row["utc"] == f"2026-12-0{day}T{hour:02d}:00:00Z", "Time shift")
            for key in METHODS:
                projected = read(
                    stage / "series" / ("panel" + key) / (period + ".json")
                )
                require(
                    projected["utc"] == row["utc"]
                    and projected["carrier"] == "panel" + key,
                    "Wrong stamp",
                )
                require(projected["projection"] == row["cases"][key], "Handoff changed")
            rows.append(row)
    if write:
        save(dest, rows)
    require(rows == read(dest), "Different direct projection records")
    return rows


def verify_fields(rows):
    require(
        len(rows) == 24 and len({r["utc"] for r in rows}) == 24,
        "Missing transport hours",
    )
    for day in (5, 8):
        control = read(ROOT / f"wind-{day}-icon_levels.json")
        for r, q in zip(
            [r for r in rows if int(r["utc"][8:10]) == day], control, strict=True
        ):
            require(r["utc"] == q["utc"], "Control stamp")
            require(
                r["cases"]["P"]["sha256"] == q["projection"]["sha256"],
                "Control mismatch",
            )
            for key, x in r["cases"].items():
                require(not set(x["used"]) & set(SITES), "Target leakage")
                require(
                    x["closure"] < 1.0e-8
                    and x["max_abs_div"] < 1.0e-7
                    and x["mean_abs_div"] < 1.0e-10,
                    "Field balance",
                )
            require(set(r["cases"]) == set(METHODS), "Missing method")


def thermal_wind(rows):
    differences = {}
    for role, base in (("S", "P"), ("H", "S"), ("L", "H"), ("L", "S")):

        def xy(code):
            return np.array(
                [r["cases"][code]["after"]["stack_grid"]["60"] for r in rows]
            )

        speed_change = np.linalg.norm(xy(role) - xy(base), axis=-1)
        differences[role + "-" + base] = {
            site: dict(mean_m_s=float(s.mean()), max_m_s=float(s.max()))
            for site, s in zip(SOURCES, speed_change.T, strict=True)
        }
    return differences


def read_case(day, site, key, data):
    if key == "P":
        return read(ROOT / "runs" / f"{day}-{site}-icon_levels_tag-60.json")
    return read(data / "runs" / (name(day, site, key) + ".json"))


def check_run(day, site, key, record, base, rows):
    from account import summarise

    expected = (
        name(day, site, key) if key != "P" else f"{day}-{site}-icon_levels_tag-60"
    )
    require(
        record["id"] == expected and record["step_s"] == MODES[key], "Run parameters"
    )
    require(
        record["carrier"] == ("icon_levels" if key == "P" else "panel" + key[0]),
        "Carrier",
    )
    require(record["initial"] == "zero tag", "Existing inventory")
    for field in (
        "day",
        "site",
        "source_sha256",
        "nut_sha256",
        "initial",
        "injection_xy_m",
        "source_xy_m",
        "reference_case",
    ):
        require(record[field] == base[field], "Parameter drift " + field)
    for h, r in zip(record["hours"], rows, strict=True):
        require(
            h["utc"] == r["utc"]
            and h["phi_sha256"] == r["cases"][key[0]]["sha256"]["phi"],
            "Wrong face flux",
        )
    metrics = summarise(record)
    return dict(
        per100=metrics["timeline"][-1]["per100"],
        residual=metrics["max_hour_residual"],
        negative=metrics["max_negative_inventory"],
        case=metrics["case"],
    )


def extract_all(project, stage, data, write, rows):
    """Regenerate neighbourhood statistics and overlaps when native outputs are available."""
    from account import compare
    from receptor_network import extract

    work = stage / "runs"
    target = data / "transport-reductions.json"
    registry = read(ROOT / "stations.json")
    output = {}
    for day in (5, 8):
        for site in SOURCES:
            records = {}
            for key in MODES:
                ident = name(day, site, key)
                case = read(data / "runs" / (ident + ".json"))
                if key == "P":
                    original = read_case(day, site, key, data)

                    def strict(x):
                        return {
                            k: r
                            for k, r in x.items()
                            if k not in ("id", "variant", "carrier")
                        }

                    require(
                        strict(case) == strict(original), "Repeated ICON control failed"
                    )
                    require(
                        case["id"] == ident and case["carrier"] == "panelP",
                        "Invalid control",
                    )
                records[key] = case
                responses = extract(project, registry, case, work)
                compared = {
                    k: compare(case, records[k], work)
                    for k in set(("P", BEFORE.get(key, "P")))
                }
                if key == "P":
                    require(compared["P"]["max_L1"] == 0, "Self-comparison failed")
                    compared = {}
                output[ident] = dict(receptors=responses, overlap=compared)
    if write:
        save(target, output)
    require(read(target) == output, "Native reductions changed")


def validate_responses(case, station_values, registry):
    checks = [*station_values[:3], station_values[-1]]
    for station, t in zip(registry["sites"], station_values, strict=True):
        require(t["id"] == station["id"], "Coordinate register")
        h = np.array(t["hourly"])
        cells = np.array(t["nine_means_south_to_north"])
        require(h.shape == (12,) and cells.shape == (3, 3), "Support")
        np.testing.assert_allclose(
            [h.mean(), h.max(), cells.min(), cells.max(), cells[1, 1]],
            [t["mean"], t["peak"], *t["mean_range"], t["mean"]],
            atol=1.0e-28,
        )
        require(
            t["peak_utc"] == case["hours"][int(h.argmax())]["utc"], "Peak timestamp"
        )
    for j, item in enumerate(checks):
        vals = [1.0e6 * t["mean"]["cells_s_m3"][j]["value"] for t in case["hours"]]
        np.testing.assert_allclose(vals, item["hourly"], rtol=1.0e-10, atol=1.0e-30)


def shifts(ferrania, cengio):
    a, b = (np.array(q["nine_means_south_to_north"]) for q in (ferrania, cengio))
    return dict(
        centre=[ferrania["mean"], cengio["mean"]],
        square=[float(a.mean()), float(b.mean())],
        n_F_gt_C=int(np.sum(a > b)),
        n_C_gt_F=int(np.sum(a < b)),
        alternate=[ferrania["at_alternative"], cengio["at_alternative"]],
        bilinear=[ferrania["bilinear"], cengio["bilinear"]],
    )


def summarise(data, rows):
    reduced = read(data / "transport-reductions.json")
    original = read(ROOT / "surface-response.json")["cases"]
    registry = read(ROOT / "stations.json")
    require(
        len(reduced) == 20,
        "Expected 4 control repeats, 12 new wind cases and 4 shorter steps",
    )
    out = {}
    for day in (5, 8):
        series = [r for r in rows if int(r["utc"][8:10]) == day]
        response = {}
        metrics = {}
        for site in SOURCES:
            control = read_case(day, site, "P", data)
            for key in MODES:
                label = name(day, site, key)
                case = read_case(day, site, key, data)
                balance = check_run(day, site, key, case, control, series)
                v = reduced[label]["receptors"]
                require(len(v) == 15, "Station count")
                validate_responses(case, v, registry)
                if key == "P":
                    require(
                        v == original[control["id"]],
                        "Different ground response on repeat",
                    )
                overlap = reduced[label]["overlap"]
                for other, test in overlap.items():
                    require(test["reference"] == name(day, site, other), "Bad pair")
                    require(
                        0.0
                        <= test["min_overlap"]
                        <= test["final_overlap"]
                        <= 1.0 + 1.0e-12,
                        "Bad overlap",
                    )
                require(
                    (not overlap if key == "P" else set(overlap) == {"P", BEFORE[key]}),
                    "Unmatched methods",
                )
                metrics.setdefault(site, {})[key] = dict(**balance, vs=overlap)
                response.setdefault(key, []).append(v)
        receptors = {}
        for i, s in enumerate(registry["sites"]):
            means = {k: shifts(f[i], c[i]) for k, (f, c) in response.items()}
            centre = np.array([means[k]["centre"] for k in METHODS])
            square = np.array([means[k]["square"] for k in METHODS])
            differences = {
                k + "-" + base: {
                    support: (
                        np.array(means[k][support]) - np.array(means[base][support])
                    ).tolist()
                    for support in ("centre", "square")
                }
                for k, base in BEFORE.items()
            }
            receptors[s["id"]] = dict(
                name=s["name"],
                pairs=means,
                envelope={
                    "centre": [centre.min(0).tolist(), centre.max(0).tolist()],
                    "square": [square.min(0).tolist(), square.max(0).tolist()],
                },
                absolute_changes=differences,
            )
        out[str(day)] = dict(
            columns=metrics,
            stack_wind=thermal_wind(series),
            change_by_distance_m_s=trend(series),
            receptors=receptors,
        )
    return dict(
        unit="Twelve-hour mean µg/m³ for a continuous passive 1 g/s release, empty initial field",
        support="Bottom cell (1 km × 1 km × 20 m) or nine-cell mean. No chemistry, deposition or measured background.",
        order=["Ferrania", "Cengio"],
        per100=["inland", "coastal land", "above water", "net lateral", "net top"],
        impact="Field-sensitivity experiment only. Neither wind scores nor air monitors validate these tracer values.",
        methods={
            "P": "pressure-only ICON-2I control",
            "S": "other surface stations",
            "H": "also local history",
            "L": "also previous local hour",
            "L30": "L at 30 s time step, outside the four-field envelope",
        },
        days=out,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("--stage", type=Path)
    parser.add_argument("--data", type=Path, default=HERE / "data")
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--fields-only", action="store_true")
    a = parser.parse_args()
    install(a.project)
    rows = fields(a.stage, a.data, a.write)
    verify_fields(rows)
    print("Verified 4 × 24 conservative projections and 24 ICON controls.")
    if a.fields_only:
        return
    if a.stage is not None:
        extract_all(a.project, a.stage, a.data, a.write, rows)
    score = summarise(a.data, rows)
    output = a.data / "transport.json"
    if a.write:
        save(output, score)
    require(read(output) == score, "Transport summary changed")
    for day, r in score["days"].items():
        print(day, r["stack_wind"]["L-S"], r["change_by_distance_m_s"]["L-S"]["mean"])
        for code in ("1043", "1044", "1187"):
            item = r["receptors"][code]
            print(
                item["name"],
                " ".join(
                    k + " %.5g / %.5g" % tuple(v["centre"])
                    for k, v in item["pairs"].items()
                ),
            )


if __name__ == "__main__":
    main()
