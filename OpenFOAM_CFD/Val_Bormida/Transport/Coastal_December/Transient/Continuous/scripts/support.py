"""Audit how much first-layer wind registration can explain at four instruments."""

from datetime import datetime, timedelta

import numpy as np
from atmosphere_flow import ASSETS, SITES, args, pp, sha, tag
from wind_check import FIELDS, TIMES, pointwise, selections
from window import install, read, require, save


def support(b, records):
    xy = [complex(records[s]["x"], records[s]["y"]) for s in (*SITES, "1043")]
    require(np.max(abs(b.points - xy[:3])) < 0.001, "Coordinates")
    a = np.asarray(xy)[None, :]
    j = np.argmin(abs(b.geo.y[:, None] - a.imag), axis=0)
    i = np.argmin(abs(b.geo.x[:, None] - a.real), axis=0)
    y = j[:, None] + np.repeat([-1, 0, 1], 3)
    x = i[:, None] + np.tile([-1, 0, 1], 3)
    require(
        min(x.min(), y.min()) >= 0
        and x.max() < len(b.geo.x)
        and y.max() < len(b.geo.y),
        "At edge",
    )
    return xy, x, y


def surface(a, b, loc):
    geo = b.geo
    xy, x, y = support(b, loc)
    results = {}
    registry = read(ASSETS / "projections.json")["hours"]
    for field in FIELDS:
        site = []
        cells = []
        for t, r in zip(TIMES, registry, strict=True):
            p = a.work / field / (tag(t) + ".npz")
            require(
                sha(p.read_bytes()) == r["cases"][field]["met"], "Meteorology changed"
            )
            with np.load(p) as data:
                m = data["surface"].astype(float)
            site.append([geo.wind(m, h) for h in xy])
            grid = m[:, :, 0, 0] + 1j * m[:, :, 0, 1]
            cells.append(grid[y, x] / geo.grid_rotation[y, x])
        site = np.array(site)
        c = np.array(cells)
        require(c.shape == (144, 4, 9) and np.isfinite(c).all(), "Coverage")
        results[field] = dict(
            probe=site, cell=c[:, :, 4], neighbourhood=c.mean(axis=2), all_cells=c
        )
    return results


def observed(a, b):
    pairs = read(a.project / "Observations/Cairo_Stations/Wind_Pairing/data/pairs.json")
    require(pairs["columns"][:2] == ["speed", "from_deg"], "Channel")
    readings = {
        datetime.fromisoformat(pairs["first"]) + timedelta(hours=i - 1): z[:2]
        for i, z in enumerate(pairs["values"])
    }
    s, d = np.array([readings[t] for t in TIMES], float).T
    seq = [b.dates.index(t) for t in TIMES]
    return np.c_[b.panel["speed"][seq][:, b.codes], s], np.c_[
        b.panel["bearing"][seq][:, b.codes], np.where((d > 0) & (s >= 0.5), d, np.nan)
    ]


def score(v, d, s, k, mask, ref):
    cases = {name: val[:, k] for name, val in v.items() if name != "all_cells"}
    stats = pointwise(s, d, cases, mask)
    anchor = stats["scores"]["probe"]
    require(abs(anchor["nmae"] - ref["nmae"]) < 1.0e-6, "Registration or time mismatch")
    low = mask & (s < 0.5)
    high = mask & (s >= 0.5)
    c = np.abs(v["all_cells"][:, k, :])
    # The envelope is deliberately an optimistic lower bound, never a station estimate.
    # A true vector average may be slower than every constituent scalar speed.
    minv, maxv = c.min(axis=1), c.max(axis=1)
    error = abs(abs(cases["probe"]) - s)

    def mean(y, ok):
        return float(y[ok].mean()) if ok.any() else None

    displacement = abs(cases["cell"] - cases["probe"])
    report = dict(
        metrics=stats,
        observed_calms=int(low.sum()),
        all_nine_noncalm=int(np.sum(low & (minv >= 0.5))),
        all_nine_above=int(np.sum(mask & (minv > s + 1.0e-8))),
        all_nine_below=int(np.sum(mask & (maxv < s - 1.0e-8))),
        no_cell_within_twenty=int(
            np.sum(
                mask
                & (s > 0)
                & (abs(c - s[:, None]) > 0.2 * s[:, None] + 1.0e-12).all(axis=1)
            )
        ),
        probe_error_low_m_s=mean(error, low),
        probe_error_other_m_s=mean(error, high),
        obs_low_m_s=mean(s, low),
        calc_low_m_s=mean(abs(cases["probe"]), low),
        total_error_from_low=float(error[low].sum() / error[mask].sum())
        if error[mask].sum() > 0
        else None,
        mean_abs_vector_shift_m_s=mean(displacement, mask),
        mean_of_nine_speeds_m_s=mean(c.mean(axis=1), mask),
        nearest_3_by_3_center_to_center_km=2,
    )
    require(
        report["all_nine_noncalm"] <= report["observed_calms"], "Inverted comparison"
    )
    return report


def main(a):
    install(a.project)
    b = pp.prepare(a)
    report = read(ASSETS / "wind-check.json")
    vf = surface(a, b, report["locations"])
    speed, d = observed(a, b)
    results = {}
    for j, key in enumerate((*SITES, "1043")):
        ref = report["primary"][key] if j < 3 else report["mazzucca"]["blocks"]
        z = {}
        for name, mask in selections().items():
            if name in ("all", "after_spinup", "episode_5", "episode_8"):
                z[name] = {
                    f: score(v, d[:, j], speed[:, j], j, mask, ref[name]["scores"][f])
                    for f, v in vf.items()
                }
        results[key] = z
    path = ASSETS / "spatial-support.json"
    if a.write:
        save(path, results)
    require(read(path) == results, "Spatial score changed")
    for key, v in results.items():
        for f, r in v["all"].items():
            print(
                key,
                f,
                [round(m["nmae"], 4) for m in r["metrics"]["scores"].values()],
                r["all_nine_noncalm"],
                r["observed_calms"],
                r["no_cell_within_twenty"],
            )


if __name__ == "__main__":
    main(args())
