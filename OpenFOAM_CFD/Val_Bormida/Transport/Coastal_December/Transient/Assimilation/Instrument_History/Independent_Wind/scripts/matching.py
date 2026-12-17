"""Independent, equal-window wind comparison. Never assign a grouped wind to an hour."""

from argparse import ArgumentParser
from datetime import datetime
import hashlib
import json
from pathlib import Path
import numpy as np
from pyproj import Transformer
from appendices import HERE, PLACE, collect, need, save

CLOCK = {"standard": (6, 8), "early": (5, 8), "late": (7, 8), "inclusive": (6, 9)}
TRIO = ("ME00338", "ME00200", "ME00045")
BASE = datetime(2021, 1, 1)


def round_output(obj):
    if isinstance(obj, dict):
        return {k: round_output(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [round_output(x) for x in obj]
    if isinstance(obj, (float, np.floating)):
        return round(float(obj), 8)
    if isinstance(obj, np.integer):
        return int(obj)
    return obj


def circular_cost(a, b):
    # Equal angular spacing. Each edge carries the prefix sum imbalance plus an
    # arbitrary circulating flow. Its L1 minimum occurs at a median imbalance.
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    need(
        a.shape == b.shape == (8,)
        and np.all(np.isfinite([a, b]))
        and min(a.min(), b.min()) >= 0,
        "Axis bins",
    )
    need(min(a.sum(), b.sum()) > 0, "Missing axis")
    imbalance = np.cumsum(a / a.sum() - b / b.sum())
    return float(22.5 * np.abs(imbalance - np.median(imbalance)).sum())


def table(rows, t):
    _, a, totals = rows[t]
    mass = a[:16].sum(axis=1)
    v = mass[:8] + mass[8:]
    need(v.sum() > 0, "Missing orientation")
    return v / v.sum(), float(totals[2:].sum() / totals.sum())


def reference(speed, bearing, day, clock, threshold=5):
    offset = (day - BASE).days * 24 + clock[0]
    s = speed[offset : offset + clock[1]]
    b = bearing[offset : offset + clock[1]]
    if (
        offset < 0
        or s.size != clock[1]
        or b.size != s.size
        or not np.isfinite(s).all()
        or s.min() < 0
    ):
        return None
    valid = (b > 0) & (b <= 360) & (s >= threshold)
    if np.count_nonzero(valid) < 4:
        return None
    axis = np.bincount(((b[valid] % 180) // 22.5).astype(int), minlength=8)
    return (
        axis / axis.sum(),
        float((s > 23).mean()),
        float((s >= 23).mean()),
        int(valid.sum()),
    )


def control(t, dates):
    group = sorted(d for d in dates if d.month == t.month and d.year == t.year)
    swapped = sorted(d for d in dates if d.month == t.month and d.year != t.year)
    need(len(group) == len(swapped) == 3, "Monthly triple")
    return swapped[group.index(t)], tuple(d for d in group if d != t)


def pair_days(tables, station, placement):
    response = {}
    for t, (axis, f) in tables.items():
        alt, same = placement[t]
        if station[t] is None:
            continue
        obs, low, high, n = station[t]

        def cost(j):
            return circular_cost(axis, station[j][0])

        response[t] = dict(
            degrees=cost(t),
            strict=low,
            inclusive=high,
            grouped_fast=f,
            bearings=n,
            other_year=cost(alt) if station[alt] is not None else None,
            same_campaign=np.mean([cost(j) for j in same])
            if all(station[j] is not None for j in same)
            else None,
        )
    return response


def evaluate(resp, support):
    if not support:
        return dict(windows=0)
    ts = sorted(support)

    def vector(q):
        return np.array([resp[t][q] for t in ts])

    dist = vector("degrees")
    daily = vector("grouped_fast")
    lo, hi = vector("strict"), vector("inclusive")
    report = dict(
        windows=len(ts),
        campaigns=len(set((d.year, d.month) for d in ts)),
        median_deg=np.median(dist),
        mean_deg=dist.mean(),
        total_usable_bearings=vector("bearings").sum(),
        classified_fast=dict(
            grouped=daily.mean(),
            other_strict=lo.mean(),
            other_inclusive=hi.mean(),
            higher_all_ties=int((lo > daily + 1e-4).sum()),
            lower_all_ties=int((hi + 1e-4 < daily).sum()),
        ),
    )
    for tag in ("other_year", "same_campaign"):
        ok = [d for d in ts if resp[d][tag] is not None]
        if not ok:
            report[tag] = {"n": 0}
            continue
        matched = np.array([resp[d]["degrees"] for d in ok])
        control = np.array([resp[d][tag] for d in ok])
        delta = control - matched
        months = np.array([t.month for t in ok])
        gains = [
            np.mean(delta[months != month])
            for month in sorted(set(months))
            if (months != month).any()
        ]
        report[tag] = dict(
            n=len(ok),
            simultaneous=matched.mean(),
            alternate=control.mean(),
            gain=delta.mean(),
            leave_month_range=[min(gains), max(gains)] if gains else None,
            positive=int((delta > 1e-7).sum()),
            tie=int((np.abs(delta) <= 1e-7).sum()),
            negative=int((delta < -1e-7).sum()),
        )
    return report


def source_data(folder):
    parent = HERE.parent
    geo = json.loads((parent.parent / "data/geography.json").read_text())["liguria"][
        "locations"
    ]
    fingerprints = json.loads((parent / "data/change.json").read_text())["sites"]
    need(geo.keys() == fingerprints.keys() and len(geo) == 19, "Station set")
    x, y = Transformer.from_crs(4326, 32632, always_xy=True).transform(*PLACE[::-1])
    out = {}
    names = {}
    for key, meta in geo.items():
        with np.load(folder / (key + ".npz"), allow_pickle=False) as data:
            speed = data["speed"]
            bearing = data["bearing"]
        packed = np.column_stack([speed, bearing]).astype("<f8").tobytes()
        sig = hashlib.sha256(packed).hexdigest()
        need(sig == fingerprints[key]["sha256"], "Series changed " + key)
        out[key] = (speed, bearing)
        names[key] = dict(
            name=meta["name"],
            distance_km=np.hypot(x - meta["x"], y - meta["y"]) / 1000.0,
            input_sha256=sig,
        )
    return out, names


def compute(paths, windows, write):
    table_by_time = {t: table(windows, t) for t in sorted(windows)}
    placement = {t: control(t, windows) for t in windows}
    shared = np.array([row[2] / row[2].sum() for t, row in sorted(windows.items())])
    observed = dict(
        windows=len(windows),
        six_classes=shared.mean(axis=0).tolist(),
        empty_lowest_bin=int(np.count_nonzero(shared[:, 0] == 0)),
        windows_with_calms_row=sum(1 for _, a, _ in windows.values() if a[17].sum()),
        windows_with_variable_row=sum(1 for _, a, _ in windows.values() if a[16].sum()),
    )
    records, names = source_data(paths)
    comparison = {}
    daily = []
    for version, clock in {**CLOCK, "low_speed_direction": CLOCK["standard"]}.items():
        aligned = {}
        for k, inputs in records.items():
            f = {
                t: reference(
                    *inputs, t, clock, 3 if version == "low_speed_direction" else 5
                )
                for t in windows
            }
            aligned[k] = pair_days(table_by_time, f, placement)
        primary = set.intersection(*(set(aligned[k]) for k in TRIO))
        both = {
            t
            for t in primary
            if all(
                aligned[k][t][test] is not None
                for test in ("other_year", "same_campaign")
                for k in TRIO
            )
        }
        comparison[version] = dict(
            all_sites={k: evaluate(resp, set(resp)) for k, resp in aligned.items()},
            common={k: evaluate(aligned[k], primary) for k in TRIO},
            common_controls={k: evaluate(aligned[k], both) for k in TRIO},
        )
        if version == "standard":
            for t in sorted(windows):
                daily.append(
                    dict(
                        date=t.date().isoformat(),
                        page=windows[t][0],
                        included_common=t in primary,
                        included_controls=t in both,
                        trio={k: aligned[k].get(t) for k in TRIO},
                    )
                )
    need(len(daily) == 72, "Dates")
    report = round_output(
        dict(stations=names, comparison=comparison, grouped=observed, dates=daily)
    )
    save("matching", report, write)
    print("Observed", report["grouped"])
    for k, item in report["comparison"]["standard"]["common"].items():
        print(k, item)


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("reports", type=Path)
    p.add_argument("observations", type=Path)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    w, meta = collect(a.reports)
    save("inventory", meta, False)
    compute(a.observations, w, a.write)


if __name__ == "__main__":
    main()
