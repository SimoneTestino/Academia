"""Trace ground concentrations to the local terrain and hourly face fluxes."""

import argparse
from math import isclose
from statistics import fmean

from local_flow import CONFIG, DATA, require
from surface import TRANSIENT, WINDOW, content, read
from terrain_compare import DAY, SITES, SUPPORT, change, series

LOCATIONS = ("1043", "1044", "1187")
STEPS = (
    ("extent", "regional", "A"),
    ("grid", "A", "B"),
    ("terrain", "B", "C"),
    ("refinement", "C", "D"),
    ("compact_grid", "B_compact", "C_compact"),
    ("compact_refinement", "C_compact", "D_compact"),
    *((t + "_injection", t, t + "_compact") for t in "BCD"),
)


def compare_one(rows, i, j):
    return {
        code: {
            k: change(u, v) for k, u, v in zip(SUPPORT, old, rows[j][code], strict=True)
        }
        for code, old in rows[i].items()
    }


def change_order(f, c):
    return {
        k: {
            n: dict(
                delta=x - y,
                larger="ferrania" if x > y else ("cengio" if y > x else "equal"),
            )
            for n, x, y in zip(SUPPORT, f[k], c[k], strict=True)
        }
        for k in f
    }


def local_labels(root):
    labels = {}
    for s in read(root / "stations.json")["sites"]:
        x, y = s["main"]["utm_m"]
        a, b, c, d = WINDOW
        if a <= x < c and b <= y < d:
            require(
                min(
                    (int(x) - a) // 1000,
                    (int(y) - b) // 1000,
                    (c - int(x) - 1) // 1000,
                    (d - int(y) - 1) // 1000,
                )
                >= 1,
                "Incomplete common 3 km support",
            )
            labels[s["id"]] = s["name"]
    require(
        set(LOCATIONS) <= labels.keys() and len(labels) == 7, "Local receptor coverage"
    )
    return labels


def reference(records, labels):
    out = {}
    for s in records:
        if s["id"] in labels:
            x = s["mean"]
            require(
                isclose(fmean(s["hourly"]), x, abs_tol=1.0e-25, rel_tol=1.0e-10),
                "Regional hourly means",
            )
            patch = s["nine_means_south_to_north"]
            require(
                len(patch) == 3
                and all(len(r) == 3 for r in patch)
                and isclose(patch[1][1], x, abs_tol=1.0e-25, rel_tol=1.0e-10),
                "Regional 3 km support",
            )
            out[s["id"]] = [x, x, fmean(v for r in patch for v in r)]
    require(out.keys() == labels.keys(), "Missing full-domain receptor")
    return out


def verify(write, partial):
    root = TRANSIENT / "data"
    labels = local_labels(root)
    regional = read(root / "surface-response.json")["cases"]
    records = {}
    order = {}
    panel = {}
    for key, (dx, _) in CONFIG.items():
        p = DATA / f"wind-{key}.json"
        if partial and not p.exists():
            continue
        wind = read(p)
        require(
            wind["configuration"] == key
            and wind["spacing_m"] == dx
            and wind["mesh"]["bounds_m"] == WINDOW,
            "Wind extent",
        )
        panel[key] = (
            wind["mesh"]["ordered_mesh_npz_sha256"],
            {t["utc"]: t["sha256"]["phi"] for t in wind["fields"]},
        )
    for day, h0 in DAY.items():
        for site in SITES:
            run = f"{day}-{site}"
            table = {"regional": reference(regional[run + "-tag-60"], labels)}
            budget = {}
            for key, (mesh, flux) in panel.items():
                dx = CONFIG[key][0]
                folder = f"receptors/{key}"
                saved = None
                for mode in ("split", "compact") if dx < 1000 else ("split",):
                    test = f"{dx}-{mode}"
                    if partial and not (DATA / folder / f"{run}-{test}.json").exists():
                        continue
                    cells, info, hashes = series(
                        DATA, day, site, test, labels, folder=folder
                    )
                    require(
                        hashes[0] == mesh
                        and hashes[2:]
                        == [
                            flux[f"2026-12-{day:02d}T{i:02d}:00:00Z"]
                            for i in range(h0, h0 + 12)
                        ],
                        "Changed mesh or hourly face flux",
                    )
                    if saved is not None:
                        require(
                            hashes == saved,
                            "The compact test changed more than the injection",
                        )
                    saved = hashes
                    label = key if mode == "split" else key + "_compact"
                    table[label] = cells
                    budget[label] = info
            dif = {
                k: compare_one(table, u, v)
                for k, u, v in STEPS
                if u in table and v in table
            }
            records[run] = dict(means=table, budgets=budget, contrasts=dif)
            if not partial:
                require(len(table) == 8 and len(dif) == 9, "Incomplete tracer set")
        f, c = [records[f"{day}-{site}"]["means"] for site in SITES]
        order[str(day)] = {k: change_order(f[k], c[k]) for k in f if k in c}
        for site in SITES:
            r = records[f"{day}-{site}"]["means"]
            print(
                day,
                site,
                ", ".join(
                    k + " %.6g/%.6g/%.6g" % tuple(v["1044"]) for k, v in r.items()
                ),
            )
    if partial:
        return
    steps = sum(len(v["budgets"]) * 12 for v in records.values())
    require(steps == 336, "Incomplete hours")
    content(
        DATA / "tracer-scores.json",
        dict(
            units="ug/m3 per 1 g/s passive tracer",
            supports=list(SUPPORT),
            hours=steps,
            sites=labels,
            records=records,
            order=order,
        ),
        write,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--partial", action="store_true")
    mode.add_argument("--write", action="store_true")
    a = p.parse_args()
    require(__debug__, "Use assertions")
    verify(a.write, a.partial)
