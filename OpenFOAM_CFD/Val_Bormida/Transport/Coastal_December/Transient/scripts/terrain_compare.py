"""Separate changes in lateral extent, grid spacing, injection width and sampling support.

Uses only the published tag-60 surface response and the 12 terrain diagnostics.
Nameplate tracer rate 1 g/s. Signed values are not rounded or clipped.
"""

from pathlib import Path
import argparse
import json
from statistics import fmean
from math import isclose, isfinite, fsum

SUPPORT = ("nearest", "km1", "km3")
TESTS = ("full", "1000-split", "500-split", "500-compact")
CHANGES = dict(extent=(0, 1), resolution=(1, 2), release=(2, 3))
DAY = {5: 2, 8: 5}
SITES = ("ferrania", "cengio")


def read(p):
    return json.loads(p.read_bytes())


def require(test, reason):
    if not test:
        raise ValueError(reason)


def series(
    directory,
    day,
    source,
    test,
    stations,
    *,
    folder="relief",
    step_s=60,
    scheme="upwind",
):
    task = f"{day}-{source}-{test}"
    a = read(directory / folder / (task + ".json"))
    require(step_s in (60, 30) and scheme in ("upwind", "blend"), task)
    require(
        a["id"] == task
        and a["resolution_m"] == int(test.split("-")[0])
        and a["step_s"] == step_s
        and a.get("scheme", "upwind") == scheme
        and a["day"] == day
        and a["site"] == source
        and a["inputs"]["mode"] == test.split("-")[1],
        task,
    )
    h = a["hours"]
    require(len(h) == 12 and len(set(t["phi_sha256"] for t in h)) == 12, task)
    inventory = 0.0
    flux = []
    for j, t in enumerate(h):
        require(t["utc"] == f"2026-12-{day:02d}T{DAY[day] + j:02d}:00:00Z", task)
        b = t["budget"]
        require(
            b["steps"] == 3600 // step_s
            and b["dt_s"] == step_s
            and abs(b["source_per_s"] - 1) < 1e-8
            and abs(b["initial_s"] - inventory) < 1e-4
            and max(
                abs(b["relative_hour_closure"]),
                t["end_neg_fraction"],
                t["mean_neg_fraction"],
            )
            <= 1e-6,
            task + " budget",
        )
        inventory = b["final_s"]
        flux.extend(b["net_out_s"].values())
        require(set(t["cells"]) == set(stations), task + " station coverage")
    closure = abs(inventory + fsum(flux) - 43200) / 43200
    require(closure < 1e-6, task + " integrated")
    result = {}
    for k in stations:
        values = []
        for i in range(3):
            x = [t["cells"][k][i] for t in h]
            require(
                None not in x and all(isfinite(v) for v in x), task + " coverage " + k
            )
            values.append(fmean(x) * 1e6)
        if test.startswith("1000"):
            require(values[0] == values[1], task + " support")
        result[k] = values
    info = dict(
        closure=closure, in_domain=inventory / 43200, span_m=a["inputs"]["spread_rms_m"]
    )
    match = [a["mesh_sha256"], a["inputs"]["nut_sha256"], *[t["phi_sha256"] for t in h]]
    return result, info, match


def change(x, y):
    # Sign positive if the second model produces a greater mean.
    den = abs(x) + abs(y)
    return dict(delta=y - x, symmetric=2 * (y - x) / den if den else None)


def analyze(directory):
    labels = {s["id"]: s["name"] for s in read(directory / "stations.json")["sites"]}
    responses = read(directory / "surface-response.json")["cases"]
    records = {}
    order = []
    agreement = {}
    hashes = {}
    budgets = {}
    for day in DAY:
        for source in SITES:
            run = f"{day}-{source}"
            original = {}
            for s in responses[run + "-tag-60"]:
                v = s["mean"]
                require(
                    isclose(fmean(s["hourly"]), v, abs_tol=1e-25, rel_tol=1e-10), run
                )
                original[s["id"]] = [
                    v,
                    v,
                    fmean(j for r in s["nine_means_south_to_north"] for j in r),
                ]
            require(set(original) == set(labels), run)
            table = [original]
            for test in TESTS[1:]:
                v, info, identity = series(directory, day, source, test, labels)
                budgets[run + "-" + test] = info
                size = test.split("-")[0]
                key = f"{day}-{size}"
                require(
                    hashes.setdefault(key, identity) == identity,
                    key + " carrier mismatch",
                )
                table.append(v)
            records[run] = {}
            for k in labels:
                row = {}
                for j, u in enumerate(SUPPORT):
                    a = [item[k][j] for item in table]
                    row[u] = dict(
                        values=a,
                        **{
                            name: change(a[i], a[right])
                            for name, (i, right) in CHANGES.items()
                        },
                    )
                records[run][k] = row
        for k in labels:
            for u in SUPPORT:
                diff = [
                    y - x
                    for x, y in zip(
                        records[f"{day}-ferrania"][k][u]["values"],
                        records[f"{day}-cengio"][k][u]["values"],
                        strict=True,
                    )
                ]

                def sign(x):
                    return (x > 0) - (x < 0)

                changes = [
                    name
                    for name, (i, j) in CHANGES.items()
                    if sign(diff[i]) != sign(diff[j])
                ]
                order.append(
                    dict(
                        day=day,
                        id=k,
                        support=u,
                        cengio_minus_ferrania=diff,
                        reversals=changes,
                    )
                )
        for u in SUPPORT:
            for name, (i, j) in CHANGES.items():
                pairs = [
                    records[f"{day}-{s}"][k][u]["values"]
                    for s in SITES
                    for k in ("1043", "1044", "1187")
                ]
                agreement[f"{day}-{u}-{name}"] = dict(
                    sum_absolute_difference=fsum(abs(a[i] - a[j]) for a in pairs),
                    relative_to_first=fsum(abs(a[i] - a[j]) for a in pairs)
                    / fsum(abs(a[i]) for a in pairs),
                )
    return dict(
        unit="µg/m³ for 1 g/s passive tracer, 12 h time mean in lowest 20 m AGL",
        series=TESTS,
        definitions=dict(
            support="Cell containing station, then identical 1 km and 3 km squares surrounding the original cell centre",
            extent="full first, then 60 km at 1 km",
            resolution="same 60 km extent, same release footprint, 1 km then 500 m",
            release="same 60 km extent at 500 m, split then narrower injection",
            symmetric="2*(second-first)/(|first|+|second|), null when both zero",
            signs="Raw sign changes, including near-zero differences. Not a significance test.",
            cairo="Both sources and three Cairo locations, sum of absolute differences divided by sum of absolute responses in the first simulation. Distinct from wind error.",
        ),
        sites=labels,
        budgets=budgets,
        means=records,
        contrasts=order,
        cairo=agreement,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--data", type=Path, default=Path(__file__).resolve().parents[1] / "data"
    )
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    report = analyze(a.data)
    content = (
        json.dumps(report, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
        + "\n"
    )
    dest = a.data / "terrain-comparison.json"
    if a.write:
        dest.write_text(content)
    else:
        require(json.loads(content) == read(dest), "Unexpected comparison")
    for day in DAY:
        for k in ("1043", "1044", "1187", "ME00045"):
            x = next(
                t
                for t in report["contrasts"]
                if t["id"] == k and t["day"] == day and t["support"] == "km1"
            )
            print(
                day,
                k,
                *["%.4g" % v for v in x["cengio_minus_ferrania"]],
                x["reversals"],
            )
    for k, v in report["cairo"].items():
        print(k, round(v["relative_to_first"], 5))
