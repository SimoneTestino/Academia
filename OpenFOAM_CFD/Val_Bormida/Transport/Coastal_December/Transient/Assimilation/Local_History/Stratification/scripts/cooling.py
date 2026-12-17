"""Relate the measured contrasts to the actual six-day carrier errors."""

import argparse
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import LinearNDInterpolator
from scipy.spatial import Delaunay
from thermal_check import ASSIM, CONT, NAMES, OUT, H, describe, observations, sha

sys.path.insert(0, str(CONT / "scripts"))
import wind_check as wc
from window import file, fingerprint, read, require, save, utc

ENV = ("HFX", "UST", "PBLH", "T2", "hgt")


def met(cache, location):
    x = read(CONT / "data/atmosphere.json")["hours"]
    clock = wc.TIMES + [wc.TIMES[-1] + H]
    target = np.array([[location["x"], location["y"]]])
    fields = []
    for i, (ref, t) in enumerate(zip(x, clock, strict=True)):
        with np.load(cache / "wrf-profiles" / file(t)) as snap:
            low = ref["low"]
            require(
                low["utc"] == utc(t)
                and low["etag"] == str(snap["etag"])
                and low["arrays_sha256"] == fingerprint(snap),
                "WRF integrity",
            )
            pts = np.c_[snap["x_m"].ravel(), snap["y_m"].ravel()]
            if i == 0:
                original = pts
                triangulation = Delaunay(pts)
                idx = triangulation.find_simplex(target)[0]
                require(idx >= 0, "Point outside WRF grid")
                vertices = triangulation.simplices[idx]
                transform = triangulation.transform[idx]
                first = transform[:2] @ (target[0] - transform[2])
                weights = np.r_[first, 1 - first.sum()]
                require(weights.min() >= 0 and weights.max() <= 1, "Invalid support")
            np.testing.assert_array_equal(original, pts)
            ground = np.column_stack([snap[k].ravel() for k in ENV])
            sample = weights @ ground[vertices]
            if i in (0, 72, 144):
                np.testing.assert_allclose(
                    sample,
                    LinearNDInterpolator(pts, ground)(target)[0],
                    atol=1.0e-10,
                    rtol=0.0,
                )
            require(
                np.isfinite(sample).all()
                and sample[1] >= 0
                and sample[2] > 0
                and 220 < sample[3] < 340,
                "Weather",
            )
            fields.append(sample)
    y = np.asarray(fields)
    m = 0.5 * (y[1:] + y[:-1])
    return dict(
        coords=target[0].tolist(),
        support=vertices.tolist(),
        weights=weights.tolist(),
        sha256=sha(m),
    ), dict(zip(ENV, m.T))


def flow(args, reference):
    wc.install(args.project)
    b = wc.pp.prepare(args)
    pie, _, maz, _ = wc.general(args)
    stations = {**b.station, "1043": maz, **pie}
    loc, records = wc.points(b, stations)
    require(records["1043"] == reference["locations"]["1043"], "New address")
    fields, _, receipt = wc.read_surface(args, b, loc)
    require(receipt == reference["verification"], "Changed mast checks")
    j = list(stations).index("1043")
    return {k: np.abs(x[:, j]) for k, x in fields.items()}


def group(x, fields, keep, weather):
    result = describe(x, keep)
    result["observed"] = result.pop("mean_m_s")
    if keep.sum():
        result["weather"] = {k: float(v[keep].mean()) for k, v in weather.items()}
        result["errors"] = {}
        for name, f in fields.items():
            error = f[keep] - x[keep]
            result["errors"][name] = dict(
                calc=float(f[keep].mean()),
                mae=float(np.abs(error).mean()),
                nmae=float(np.abs(error).sum() / x[keep].sum())
                if x[keep].sum() > 0
                else None,
                bias=float(error.mean()),
                hits=int(((x[keep] < 0.5) & (f[keep] < 0.5)).sum()),
                false=int(((x[keep] >= 0.5) & (f[keep] < 0.5)).sum()),
            )
    return result


def run(a):
    t, _, _, contrast, obs = observations(a)
    idx = np.array([t.index(instant) for instant in wc.TIMES])
    ref = read(CONT / "data/wind-check.json")
    location = ref["locations"]["1043"]
    receipt, weather = met(a.cache, location)
    wind = flow(a, ref)
    low = weather["HFX"] < 0.0
    dark = np.array([instant.hour >= 20 or instant.hour < 6 for instant in wc.TIMES])
    delta = contrast[idx]
    filters = dict(
        all=dark | ~dark,
        night=dark,
        day=~dark,
        cooling=low,
        other=~low,
        night_cooling=dark & low,
        night_other=dark & ~low,
    )
    for j, key in enumerate(NAMES):
        valid = np.isfinite(delta[:, j])
        warm = delta[:, j] > 0.0
        for n, mask in (("warmer", warm), ("other", ~warm)):
            mark = valid & mask
            filters[key + "_" + n] = mark
            filters[key + "_" + n + "_cooling"] = mark & low
            filters[key + "_" + n + "_not_cooling"] = mark & ~low
    comparison = {}
    for d, s in obs.items():
        mast = s[idx, 0]
        require(np.isfinite(mast).all(), "Missing observed speed")
        sets = {**filters, "calm": mast < 0.5, "moving": mast >= 0.5}
        stats = {k: group(mast, wind, mask, weather) for k, mask in sets.items()}
        if d == 0:
            baseline = ref["mazzucca"]["blocks"]["all"]["scores"]
            for field, values in stats["all"]["errors"].items():
                for k, v in values.items():
                    np.testing.assert_allclose(
                        baseline[field][k], v, atol=1.0e-10, rtol=0
                    )
        comparison[str(d)] = stats
    dest = OUT / "cooling.json"
    result = dict(surface=receipt, station="1043", offsets=comparison)
    if a.write:
        save(dest, result)
    require(result == read(dest), "Different six-day accounting")
    for k, item in comparison["0"].items():
        print(
            k,
            item["calm"],
            item["n"],
            round(item["errors"]["L"]["mae"], 4) if item["n"] else "missing",
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("project", "cache", "temperatures", "stage", "native", "work"):
        p.add_argument(key, type=Path)
    p.add_argument("--data", type=Path, default=ASSIM / "data")
    p.add_argument("--write", action="store_true")
    run(p.parse_args())
