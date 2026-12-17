"""How often was the upper site warmer? No mast profile is implied."""

import argparse
from collections import Counter
from pathlib import Path

import numpy as np
from local_state import PANELS, thermal
from thermometers import HOUR, ROOT, load

from panel import SITES, install, read, require, save


def describe(x, selection):
    v = x[selection]
    n = len(v)
    return dict(
        n=n,
        upper_warmer=int(np.sum(v > 0)),
        equal=int(np.sum(v == 0)),
        upper_colder=int(np.sum(v < 0)),
        median_c=float(np.median(v)) if n else None,
    )


def summarise(q, y, keep):
    calms = (y < 0.5) & keep
    other = (y >= 0.5) & keep
    a, b = describe(q, calms), describe(q, other)
    return dict(calm=a, other=b, n=int(keep.sum()))


def panel(ts, t, y, a, b):
    dates = np.array([a <= time < b for time in ts])
    eligible = dates & np.isfinite(y)
    nights = np.array([time.hour >= 20 or time.hour < 6 for time in ts])
    names = ("winter", "spring", "summer", "autumn")
    seasons = np.array([names[(time.month % 12) // 3] for time in ts])
    months = Counter(
        time.strftime("%Y-%m") for time, ok in zip(ts, dates, strict=True) if ok
    )
    windows = {"all": dates, "night": nights, "day": ~nights}
    for seq in names:
        if np.any((seasons == seq) & dates):
            for part in ("day", "night"):
                windows[seq + "_" + part] = (seasons == seq) & windows[part]
    result = {}
    for i, k in (
        (4, "Montenotte_minus_Ferrania"),
        (5, "Montenotte_minus_Cairo"),
        (6, "Cairo_minus_Ferrania"),
        (7, "Settepani_minus_Ferrania"),
    ):
        x = t[:, i]
        same = eligible & np.isfinite(x)
        reference = {}
        for key, z in windows.items():
            entry = summarise(x, y, z & same)
            require(
                entry["n"] == entry["calm"]["n"] + entry["other"]["n"], "Lost speed"
            )
            reference[key] = entry
        require(
            reference["all"]["n"] == reference["night"]["n"] + reference["day"]["n"],
            "Night overlap",
        )
        # Use a common mask. Reject offsets crossing the panel limits.
        valid = (
            same
            & np.roll(np.isfinite(x) & dates, 1)
            & np.roll(np.isfinite(x) & dates, -1)
        )
        valid[0] = valid[-1] = False
        offsets = {str(n): summarise(np.roll(x, -n), y, valid) for n in (-1, 0, 1)}
        result[k] = dict(same_utc=reference, thermometer_offset_hours=offsets)
    return dict(
        available=int(dates.sum()),
        observed=int(eligible.sum()),
        by_month=dict(months),
        results=result,
    )


def run(a):
    ic = install(a.project)
    import weak_flow as wf

    locations, (s, _), _, ts = wf.read_panel(a.project, a.cache, ic / "data")
    ts = ts[:-1]
    require(all(v - u == HOUR for u, v in zip(ts, ts[1:])), "UTC support")
    values, rec = load(a.project, a.temperatures)
    require(rec == read(ROOT / "data/temperatures.json"), "Input archive")
    u = thermal(values, ts)
    y = s[:, list(locations).index(SITES[0])]
    require(SITES[0] == "ME00338", "Dego identifier")
    result = {k: panel(ts, u, y, first, last) for k, (first, last) in PANELS.items()}
    dst = ROOT / "data/contrast.json"
    if a.write:
        save(dst, result)
    require(read(dst) == result, "Thermal differences changed")
    for mode, d in result.items():
        for key, r in d["results"].items():
            for block in ("all", "night", "day"):
                h = r["same_utc"][block]
                print(
                    mode,
                    key,
                    block,
                    [(h[g]["upper_warmer"], h[g]["n"]) for g in ("calm", "other")],
                )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("project", "cache", "temperatures"):
        p.add_argument(key, type=Path)
    p.add_argument("--write", action="store_true")
    run(p.parse_args())
