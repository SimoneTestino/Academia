"""Disk-bounded driver for the same finite-volume, fixed-geometry potential correction.

Each direct solve exchanges native doubles via anonymous pipes. In this linear step
a projected field increment can be assembled from projected spatial basis functions.
The nonlinear tracer solve and the hot-gas calculation never use this property.
"""

import hashlib
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from panel import HERE, METHODS, SITES, calendar, install, read, require, save
from prior import digest
from reconstruct import (
    LAGL,
    SIG_B,
    SIG_D,
    SIG_V,
    complex_xy,
    evaluate,
    forcing,
    matrix,
    template,
    trend,
    update,
    vectors,
)


def dc(x):
    return hashlib.sha256(x.astype("<f8", copy=False).tobytes()).hexdigest()


def direct(geo, work, t, project, native, field, base):
    """Face and cell conservation verified before any reduction of the field."""
    env = os.environ.copy()
    if env.get("WIND_FOAM_LIBRARY_PATH"):
        env["DYLD_LIBRARY_PATH"] = env["WIND_FOAM_LIBRARY_PATH"]
    f = np.empty((geo.ids.size, 3), float)
    f[geo.ids] = field
    require(np.isfinite(f).all() and f.itemsize == 8, "Non-finite or unsupported input")
    with tempfile.TemporaryDirectory(dir=work) as folder:
        root = Path(folder)
        template(project, root, native, t)
        case = root / "wrf-5"
        (case / "constant").mkdir()
        (case / "constant/polyMesh").symlink_to(
            (native / "wind-5/constant/polyMesh").resolve()
        )
        run = subprocess.run(
            ["terrainPanel", "-case", str(case)],
            env=env,
            input=f.tobytes(),
            capture_output=True,
            timeout=240,
        )
        log, sep, payload = run.stdout.partition(b"PANEL-DP-BEGIN\n")
        if run.returncode or not sep:
            raise RuntimeError(
                run.stderr.decode(errors="replace")[-600:]
                + log[-600:].decode(errors="replace")
            )
    text = log.decode()
    n, m = map(int, re.search(r"^panelDimensions (\d+) (\d+)", text, re.M).groups())
    require(n == len(f) and len(payload) == 8 * (4 * n + m), "Incomplete native field")
    arr = np.frombuffer(payload, dtype=np.float64)
    vel = arr[: 3 * n].reshape(-1, 3)
    phi = arr[4 * n :]
    div = arr[3 * n : 4 * n]
    require(np.isfinite(arr).all(), "Non-finite projection")
    flux = {
        p: float(y)
        for p, x, y in re.findall(r"^boundaryFlux (\w+) (\S+) (\S+)", text, re.M)
    }
    metrics = closure(div, base, flux)
    proof = dict(
        **metrics, flux=flux, hashes={"import": dc(f), "U": dc(vel), "phi": dc(phi)}
    )
    return vel[geo.ids], div.copy(), proof


def closure(div, base, flux):
    keys = ("ground", "west", "east", "south", "north", "top")
    require(
        sorted(flux) == sorted(keys) and abs(flux["ground"]) < 1.0e-4,
        "Boundary condition failed",
    )
    ratio = abs(sum(flux.values())) / sum(map(abs, flux.values()))
    peak = float(np.max(abs(div)))
    mean = float(np.dot(abs(div), base))
    require(
        ratio < 1.0e-8 and peak < 1.0e-7 and mean < 1.0e-10,
        f"Divergence check, ratio {ratio}, absolute {abs(sum(flux.values()))} m3/s, maximum {peak}, mean {mean}",
    )
    return dict(max_abs_div=peak, mean_abs_div=mean, closure=ratio)


def prepare(a, dates=None):
    install(a.project)
    from wind_sequence import setup

    cc, rr, c, geo = setup(a.project, a.native)
    from diagnostics import field

    vol = field((a.native / "wind-5/0/V").read_text(), "internalField", rr.N)
    require(vol.shape == (rr.N,) and vol.min() > 0, "Cell volume order")
    network = read(cc / "WRF/Network/data/stations.json")
    station = network["stations"]
    codes = np.array([list(station).index(s) for s in SITES])
    loc = complex_xy(station)
    points = loc[codes]
    sites = np.array(
        [complex(*network["pilot_sites_m"][s]) for s in ("Ferrania", "Cengio")]
    )
    dist = abs(geo.xy[..., None] - points).min(axis=-1)
    system = matrix(station, geo)
    eligible = abs(loc[:, None] - points).min(axis=1) > c.CLEARANCE
    require(not eligible[codes].any() and c.HOLDOUT == SITES, "Unexpected exclusions")
    dates = calendar() if dates is None else dates
    with np.load(a.stage / "panel.npz", allow_pickle=False) as p:
        panel = {k: p[k] for k in p.files}
    require(
        panel["sites"].tolist() == list(station)
        and panel["utc"].tolist() == [v.isoformat() + "Z" for v in dates],
        "Panel sequence",
    )
    prior = read(a.data / "prior.json")
    for k, h in prior["sha256_f64"].items():
        require(digest(panel[k]) == h, "Prior changed")
    register = None
    if (a.data / "profiles.json").is_file():
        register = {(r["key"], r["chunk"]): r for r in read(a.data / "profiles.json")}
    from types import SimpleNamespace

    return SimpleNamespace(
        geo=geo,
        c=c,
        base=vol / vol.sum(),
        station=station,
        codes=codes,
        loc=loc,
        points=points,
        sites=sites,
        dist=dist,
        system=system,
        eligible=eligible,
        panel=panel,
        dates=dates,
        register=register,
    )


def projected_basis(a, b):
    geo = b.geo
    dest = a.stage / "basis-shifted"
    dest.mkdir(exist_ok=True)
    # A local kernel changes almost no air across the perimeter. Use a fixed
    # nonzero through-flow for every physical solve so the relative check
    # is defined, and subtract its projected response *after* verification.
    carrier = np.empty((*geo.agl.shape, 3))
    carrier[...] = [1.0, 1.0, 0.0]
    background, div0, baseproof = direct(
        geo, dest, "2000-01-01T00:00:00Z", a.project, a.native, carrier, b.base
    )
    save(a.data / "basis-offset.json", baseproof)
    records = []
    for j, key in enumerate(b.station):
        kernel = b.system[1][..., j]
        corr = (kernel * geo.grid_rotation)[..., None] * np.exp(
            -np.maximum(geo.agl - 10.0, 0) / LAGL
        )
        for label, vector in (("E", corr), ("N", 1j * corr)):
            name = key + "-" + label
            p = dest / (name + ".npz")
            rec = dest / (name + ".json")
            if not (p.exists() and rec.exists()):
                require(
                    shutil.disk_usage(dest).free > a.reserve * 1024**2,
                    "Insufficient disk",
                )
                f = np.stack(
                    (vector.real, vector.imag, np.zeros_like(vector.real)), axis=-1
                )
                v, d, r = direct(
                    geo,
                    dest,
                    "2000-01-01T00:00:00Z",
                    a.project,
                    a.native,
                    f + carrier,
                    b.base,
                )
                v -= background
                d -= div0
                r["delta_flux"] = {
                    k: q - baseproof["flux"][k] for k, q in r["flux"].items()
                }
                term = dict(
                    velocity=v[:, :, 0, :2],
                    residual=d,
                    **{
                        k: np.asarray(u)
                        for k, u in evaluate(geo, b.points, b.sites, v).items()
                        if k == "stations"
                    },
                )
                state = evaluate(geo, b.points, b.sites, v)["stack_grid"]
                for k, sub in state.items():
                    term["height" + k] = np.array(sub)
                np.savez_compressed(p, **term)
                save(
                    rec, dict(name=name, **r, check={k: dc(x) for k, x in term.items()})
                )
                print("Verified", name, flush=True)
            data = read(rec)
            require(data["name"] == name, "Wrong basis vector")
            with np.load(p) as saved:
                require(
                    data["check"] == {k: dc(x) for k, x in saved.items()},
                    "Damaged basis",
                )
            records.append(data)
    save(a.data / "projected-basis.json", records)


def load_basis(a):
    rows = read(a.data / "projected-basis.json")
    require(len(rows) == 38, "Incomplete basis")
    collection = {}
    for i, r in enumerate(rows):
        p = a.stage / "basis-shifted" / (r["name"] + ".npz")
        with np.load(p) as saved:
            for k in saved.files:
                v = saved[k]
                require(dc(v) == r["check"][k], "Corrupt basis")
                if k not in collection:
                    collection[k] = np.empty((len(rows),) + v.shape, dtype=float)
                collection[k][i] = v
    collection["flux"] = {
        k: np.array([r["delta_flux"][k] for r in rows]) for k in rows[0]["flux"]
    }
    collection["names"] = [r["name"] for r in rows]
    return collection


def coefficients(b, rows, uv, nominal, pred):
    k, _ = b.system
    weights = np.zeros(len(b.station), complex)
    sub = k[np.ix_(rows, rows)] + np.diag((nominal / SIG_B) ** 2)
    weights[rows] = np.linalg.solve(sub, uv - pred[rows])
    return np.column_stack((weights.real, weights.imag)).ravel()


def local(b, t, i, table, raw, v, d, proof):
    geo = b.geo
    pred = np.array([geo.wind(raw, x) for x in b.loc])
    s = b.panel["speed"][i]
    bearing = b.panel["bearing"][i]
    take = b.eligible & np.isfinite(bearing) & (s >= b.c.CALM) & np.isfinite(s)
    rows = np.flatnonzero(take)
    names = b.panel["sites"][rows].tolist()
    require(
        len(rows) > 0 and not set(names).intersection(SITES),
        "Crossed the exclusion boundary",
    )
    uv = -1j * s[take] * np.exp(-1j * np.deg2rad(bearing[take]))
    err = np.full(len(rows), SIG_D)
    control = evaluate(geo, b.points, b.sites, v)
    result = {
        "P": dict(
            **proof,
            before=evaluate(geo, b.points, b.sites, raw),
            after=control,
            used=[],
        )
    }
    for method in ("S", "H", "L"):
        if method == "S":
            idx, target, noise = rows, uv, err
        else:
            idx, target, noise = (
                np.r_[rows, b.codes],
                np.r_[uv, vectors(b.panel[method][i])],
                np.r_[err, np.full(len(SITES), SIG_V)],
            )
        w = coefficients(b, idx, target, noise, pred)

        def term(key):
            return np.tensordot(w, table[key], axes=(0, 0))

        flux = {
            k: f + float(np.dot(w, table["flux"][k])) for k, f in proof["flux"].items()
        }
        audit = closure(d + term("residual"), b.base, flux)
        unprojected = update(geo, raw, pred, idx, target, noise, b.system)
        # Evaluation and vertical interpolation are linear at the registered sites.
        sample = term("stations") + np.asarray(control["stations"])
        velocity = term("velocity") + v[:, :, 0, :2]
        stack = {
            k: (term("height" + k) + np.asarray(x)).tolist()
            for k, x in control["stack_grid"].items()
        }
        actual = np.array([geo.sample(velocity, z) for z in b.points])
        rot = np.array(
            [b.c.rotation(*b.c.TO_MAP.transform(z.real, z.imag)) for z in b.points]
        )
        np.testing.assert_allclose(
            vectors(actual) / rot, vectors(sample), atol=1.0e-10, rtol=0.0
        )
        case = dict(
            **audit,
            before=evaluate(geo, b.points, b.sites, unprojected),
            after={"stations": sample.tolist(), "stack_grid": stack},
            used=names,
            coefficients=w.tolist(),
        )
        if method == "S":
            ref = velocity
        else:
            case["local_estimator"] = method
            case["surface_difference_from_S"] = trend(
                geo, ref[:, :, None, :], velocity[:, :, None, :], b.dist
            )
        result[method] = case
    return result


def check_ref(a, slug, res):
    """Compare direct and factored solutions, including native air-volume flux in the unperturbed cases."""
    path = a.stage / "fields" / (slug + ".json")
    if not path.is_file():
        return None
    direct = read(path)
    require(
        res["utc"] == direct["utc"] and res["sources"] == direct["sources"],
        "Different time or model source",
    )
    err = {}
    for method, row in direct["cases"].items():
        got = res["cases"][method]
        require(row["used"] == got["used"], "Station list")
        diff = []
        for instant in ("before", "after"):

            def values(x):
                x = x[instant]
                return np.vstack(
                    [x["stations"], x["stack_grid"]["10"], x["stack_grid"]["60"]]
                )

            diff.append(float(np.max(abs(values(row) - values(got)))))
        require(
            max(diff) < 1.0e-5,
            "Direct comparison failed at " + slug + " " + method + " " + str(diff),
        )
        err[method] = diff
    return err


def ready(cache, t):
    from datetime import timedelta

    from get_icon import LOWER, UPPER
    from panel import where
    from reconstruct import split_utc

    return all(
        (where(cache, k, n) / f"{k}-{n}.npz").is_file()
        for n in {split_utc(x)[0] for x in [t, t + timedelta(hours=1)]}
        for k in LOWER + UPPER
    )


def bulk(a, b):
    from reconstruct import split_utc

    os.environ.setdefault("OMP_NUM_THREADS", "1")
    feed = forcing(a.cache, b.geo, b.c, b.register)
    next(feed)
    dest = a.stage / "evaluation"
    dest.mkdir(exist_ok=True)
    table = load_basis(a)
    require(
        table["names"] == [k + "-" + d for k in b.station for d in ("E", "N")],
        "Basis order",
    )
    events = {
        r["utc"]: r
        for day in (5, 8)
        for r in read(HERE.parent / "data" / f"wind-{day}-icon_levels.json")
    }
    done = 0
    for i, date in enumerate(b.dates):
        start = date.isoformat() + "Z"
        if a.month and date.month != a.month or a.episodes and start not in events:
            continue
        if a.chunk and split_utc(date)[0] != a.chunk:
            continue
        slug = date.strftime("%Y%m%d-%H")
        path = dest / (slug + ".json")
        if path.exists() and not a.repeat:
            r = read(path)
            require(
                r["utc"] == start and set(r["cases"]) == set(METHODS),
                "Incomplete checkpoint",
            )
            continue
        if a.available and not ready(a.cache, date):
            continue
        require(
            shutil.disk_usage(dest).free > a.reserve * 1024**2,
            "Insufficient scratch space",
        )
        raw, epochs = feed.send(date)
        v, d, proof = direct(b.geo, a.stage, start, a.project, a.native, raw, b.base)
        res = {
            "utc": start,
            "sources": epochs,
            "cases": local(b, start, i, table, raw, v, d, proof),
        }
        err = check_ref(a, slug, res)
        if path.exists():
            require(read(path) == res, "Repeated projection changed")
        else:
            save(path, res)
        print("Verified", start, err if err is not None else "", flush=True)
        done += 1
        if a.limit and done >= a.limit:
            break


def driver():
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    for name in ("project", "cache", "stage", "native"):
        p.add_argument(name, type=Path)
    p.add_argument("--data", type=Path, default=HERE / "data")
    for name in ("chunk", "month", "limit"):
        p.add_argument("--" + name, type=int)
    p.add_argument("--reserve", type=int, default=1800)
    for name in ("episodes", "repeat", "basis", "available"):
        p.add_argument("--" + name, action="store_true")
    a = p.parse_args()
    b = prepare(a)
    if a.basis:
        projected_basis(a, b)
    else:
        bulk(a, b)


if __name__ == "__main__":
    driver()
