"""Conservative multiday pressure-column experiments. Reuse an invariant native mesh."""

import argparse
import gc
import hashlib
import json
import shutil
import sys
import tempfile
from datetime import timedelta
from pathlib import Path

import numpy as np
from panel import (
    HERE,
    METHODS,
    SITES,
    calendar,
    install,
    read,
    require,
    save,
    tile,
)
from prior import digest

# These scales describe a fixed regularisation, not a sensor calibration or precision.
LXY = 4000.0
LZ = 120.0
LAGL = 80.0
SIG_B = 1.5
SIG_D = 0.5
SIG_V = 0.8


def split_utc(date):
    from get_icon import START, index

    num = index(date)
    hour = int((date - START).total_seconds() // 3600) - num * 96
    require(
        0 <= hour < 96 and START + timedelta(hours=num * 96 + hour) == date,
        "hour offset",
    )
    return num, hour


def decoded(cache, num, register=None):
    import get_icon as g

    f = {}
    trace = {}
    for key in ["static", *g.LOWER, *g.UPPER]:
        chunk = num if key != "static" else 0
        meta, v = tile(cache, key, chunk, False)
        if register is not None:
            require(
                register[(key, chunk)] == dict(key=key, chunk=chunk, **meta),
                "Changed input " + key,
            )
        require(
            tuple(meta["crop"]) == g.GRID and v.shape[:2] == (70, 69),
            "Pressure grid or orientation changed",
        )
        if key.startswith("wind_direction"):
            require(
                meta["scale"] > 0
                and np.nanmin(v) >= 0
                and np.nanmax(v) <= 360 + 0.5 / meta["scale"] + 1.0e-4,
                "Bearing rounding",
            )
            v = v.astype(float) % 360
        f[key] = v
        trace[key] = meta["digest"]
    return f, hashlib.sha256(json.dumps(trace, sort_keys=True).encode()).hexdigest()


def forcing(cache, geo, c, register):
    """Stream adjacent time edges across file boundaries. No rolled hours."""
    from regional_carrier import Carrier

    current, source = None, None
    edge = (None, None, None)
    t = yield
    while True:
        values = []
        tags = []
        for time in (t, t + timedelta(hours=1)):
            if time == edge[0]:
                vector, tag = edge[1:]
            else:
                index, k = split_utc(time)
                if index != current:
                    source = None
                    gc.collect()
                    source = Carrier(
                        geo,
                        c.TO_MAP.transform,
                        None,
                        True,
                        decoded=decoded(cache, index, register),
                    )
                    current = index
                # A non-finite value in one of the source arrays cannot become a zero wind.
                for field in source.data.values():
                    require(
                        np.isfinite(field if field.ndim == 2 else field[..., k]).all(),
                        "Missing pressure-level input",
                    )
                vector, n = source.hour(k)
                tag = dict(index=index, offset=k, digest=source.sha, excluded=n)
            values.append(vector)
            tags.append(tag)
        edge = (time, vector, tag)
        true_field = (values[0] + values[1]) * 0.5
        rotated = true_field * geo.grid_rotation[..., None]
        t = yield (
            np.stack(
                (rotated.real, rotated.imag, np.zeros_like(rotated.real)), axis=-1
            ),
            tags,
        )


def matrix(rows, geo):
    """Return all point and grid covariances in the true east/north frame."""
    coords = complex_xy(rows)
    heights = np.array([geo.sample(geo.ground, z) for z in coords])

    def cov(x, z):
        return np.exp(
            -0.5
            * (
                (abs(x[..., None] - coords) / LXY) ** 2
                + ((z[..., None] - heights) / LZ) ** 2
            )
        )

    K = cov(coords, heights)
    A = cov(geo.xy, geo.ground)
    require(
        np.max(np.abs(K - K.T)) < 1.0e-12 and np.min(np.linalg.eigvalsh(K)) > 0,
        "Invalid covariance",
    )
    return K, A


def complex_xy(rows):
    return np.array([s["x_m"] + 1j * s["y_m"] for s in rows.values()])


def vectors(values):
    return values[..., 0] + 1j * values[..., 1]


def paired(u):
    return np.stack((u.real, u.imag), axis=-1).tolist()


def evaluate(geo, probe, sites, field):
    s = np.array([geo.wind(field, z) for z in probe])
    stack = {}
    for m in (10, 60):
        use = []
        for z in sites:
            column = geo.sample(field[:, :, :, :2], z)
            use.append(np.interp(m, geo.sample(geo.agl, z), vectors(column)))
        stack[str(m)] = paired(np.array(use))
    return dict(stations=paired(s), stack_grid=stack)


def update(geo, raw, g, idx, values, noise, system):
    k, a = system
    sub = k[np.ix_(idx, idx)] + np.diag((noise / SIG_B) ** 2)
    weight = np.linalg.solve(sub, values - g[idx])
    du = (a[..., idx] @ weight) * geo.grid_rotation
    correction = du[..., None] * np.exp(-np.maximum(geo.agl - 10.0, 0) / LAGL)
    field = raw.copy()
    field[..., 0] += correction.real
    field[..., 1] += correction.imag
    return field


def template(project, work, native, t):
    from wind_sequence import reference

    sys.path.insert(0, str(project / "scripts"))
    from solve import write

    reference(native, work, t)
    folder = work / "wrf-5"
    (folder / "0").mkdir(parents=True)
    for path in ["system", "0/correctionPotential"]:
        (folder / path).symlink_to((native / "wrf-5" / path).resolve())
    cfg = read(native / "wrf-5/input.json")
    cfg["forcing"] = {"utc": t, "basis": "ICON-2I"}
    save(folder / "input.json", cfg)
    sides = ("west", "east", "south", "north", "ground", "top")
    ubc = " ".join(
        p + " {type " + ("slip" if p == "ground" else "zeroGradient") + ";}"
        for p in sides
    )
    write(
        folder,
        "0/Uwrf",
        "dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0); boundaryField {"
        + ubc
        + "}",
        "volVectorField",
    )


def export_flux(a, t, method, case, proof, field):
    import gzip

    slug = t[0:4] + t[5:7] + t[8:10] + "-" + t[11:13]
    label = t[8:10] + "-" + t[11:13]
    control = read(a.stage / "fields" / (slug + ".json"))["cases"][method]
    require(
        proof["sha256"] == control["sha256"],
        "Replayed input, wind or face field changed",
    )
    key = "panel" + method
    folder = a.transport / key
    folder.mkdir(exist_ok=True, parents=True)
    pack = folder / (label + ".phi.gz")
    with (
        (case / "0/phi").open("rb") as src,
        gzip.GzipFile(filename=pack, mode="wb", mtime=0, compresslevel=2) as dst,
    ):
        shutil.copyfileobj(src, dst)
    with gzip.open(pack, "rb") as f:
        require(
            hashlib.sha256(f.read()).hexdigest() == control["sha256"]["phi"],
            "Flux round trip",
        )
    wind = folder / (label + ".wind.npz")
    np.savez_compressed(wind, velocity=field.astype("<f4"))
    save(
        folder / (label + ".json"),
        dict(
            utc=t,
            carrier=key,
            projection=control,
            velocity_file_sha256=hashlib.sha256(wind.read_bytes()).hexdigest(),
        ),
    )


def already(a, date, path):
    import gzip

    if not a.transport:
        return True
    target = read(path)["cases"]
    for k in METHODS:
        root = a.transport / ("panel" + k)
        label = date.strftime("%d-%H")
        if not (root / (label + ".json")).is_file():
            return False
        rec = read(root / (label + ".json"))
        require(
            rec["projection"] == target[k] and rec["utc"] == date.isoformat() + "Z",
            "Handoff time",
        )
        with gzip.open(root / (label + ".phi.gz"), "rb") as f:
            require(
                hashlib.sha256(f.read()).hexdigest() == target[k]["sha256"]["phi"],
                "Handoff changed",
            )
        require(
            hashlib.sha256((root / (label + ".wind.npz")).read_bytes()).hexdigest()
            == rec["velocity_file_sha256"],
            "Wind changed",
        )
    return True


def project_hour(a, c, geo, scratch, t, field, donors, test, sites, method=None):
    with tempfile.TemporaryDirectory(dir=scratch) as root:
        work = Path(root)
        template(a.project, work, a.native, t)
        case = work / "projection"
        proof = c.project(case, work, "5", geo, field, list(donors), list(SITES))
        out = geo.read(case / "0/U")
        if a.transport and method:
            export_flux(a, t, method, case, proof, out)
        return {
            "sha256": proof["sha256"],
            "max_abs_div": proof["volume_projection"]["maxAbsDivergenceAfter"],
            "mean_abs_div": proof["volume_projection"]["meanAbsDivergenceAfter"],
            "closure": proof["boundary_relative_closure"],
            "before": evaluate(geo, test, sites, field),
            "after": evaluate(geo, test, sites, out),
            "used": list(donors),
        }, out


def trend(geo, previous, current, dist):
    change = np.linalg.norm(current[:, :, 0, :2] - previous[:, :, 0, :2], axis=2)
    return [
        [
            int(mask.sum()),
            float(np.mean(change[mask])),
            float(np.quantile(change[mask], 0.95)),
        ]
        for mask in [dist < 4000, (dist >= 4000) & (dist < 10000), dist >= 10000]
    ]


def run(a):
    install(a.project)
    from verify_carriers import validate_velocity
    from wind_sequence import setup

    cc, rr, c, geo = setup(a.project, a.native)
    network = read(cc / "WRF/Network/data/stations.json")
    station = network["stations"]
    ids = list(station)
    codes = np.array([ids.index(s) for s in SITES])
    loc = complex_xy(station)
    points = loc[codes]
    sites = np.array(
        [complex(*network["pilot_sites_m"][s]) for s in ("Ferrania", "Cengio")]
    )
    dist = abs(geo.xy[..., None] - points).min(axis=-1)
    system = matrix(station, geo)
    events = {
        r["utc"]: r
        for day in (5, 8)
        for r in read(HERE.parent / "data" / f"wind-{day}-icon_levels.json")
    }
    eligible = abs(loc[:, None] - points).min(axis=1) > c.CLEARANCE
    require(
        not eligible[codes].any() and len(events) == 24 and c.HOLDOUT == SITES,
        "Unexpected exclusions",
    )
    dates = calendar()
    with np.load(a.stage / "panel.npz", allow_pickle=False) as p:
        panel = {k: p[k] for k in p.files}
    require(
        panel["sites"].tolist() == ids
        and panel["utc"].tolist() == [v.isoformat() + "Z" for v in dates],
        "Panel sequence",
    )
    prior = read(a.data / "prior.json")
    for k, h in prior["sha256_f64"].items():
        require(digest(panel[k]) == h, "Prior changed")
    register = None
    if (a.data / "profiles.json").is_file():
        register = {(r["key"], r["chunk"]): r for r in read(a.data / "profiles.json")}
    feed = forcing(a.cache, geo, c, register)
    next(feed)
    dest = a.stage / "fields"
    dest.mkdir(exist_ok=True)
    done = 0
    for i, date in enumerate(dates):
        start = date.isoformat() + "Z"
        if a.month and date.month != a.month or a.episodes and start not in events:
            continue
        interval = (date, date + timedelta(hours=1))
        if a.chunk and not all(split_utc(v)[0] == a.chunk for v in interval):
            continue
        path = dest / (date.strftime("%Y%m%d-%H") + ".json")
        if a.transport:
            require(
                start in events and path.exists(),
                "Handoff requires prior direct episode replay",
            )
        if path.exists() and not a.repeat and already(a, date, path):
            r = read(path)
            require(
                r["utc"] == start and set(r["cases"]) == set(METHODS),
                "Incomplete checkpoint",
            )
            continue
        require(
            shutil.disk_usage(dest).free > a.reserve * 1024**2,
            "Insufficient scratch space",
        )
        raw, epochs = feed.send(date)
        pred = np.array([geo.wind(raw, x) for x in loc])
        speeds, bearings = panel["speed"][i], panel["bearing"][i]
        active = (
            eligible & np.isfinite(bearings) & (speeds >= c.CALM) & np.isfinite(speeds)
        )
        rows = np.flatnonzero(active)
        names = [ids[v] for v in rows]
        require(
            len(rows) > 0 and not set(names).intersection(SITES),
            "Crossed the exclusion boundary",
        )
        uv = -1j * speeds[active] * np.exp(-1j * np.deg2rad(bearings[active]))
        standard = np.full(len(rows), SIG_D)
        result = {"utc": start, "sources": epochs, "cases": {}}
        ref = None
        for method in METHODS:
            if method == "P":
                field = raw
            elif method == "S":
                field = update(geo, raw, pred, rows, uv, standard, system)
            else:
                field = update(
                    geo,
                    raw,
                    pred,
                    np.r_[rows, codes],
                    np.r_[uv, vectors(panel[method][i])],
                    np.r_[standard, np.full(len(SITES), SIG_V)],
                    system,
                )
            receipt, out = project_hour(
                a,
                c,
                geo,
                a.stage,
                start,
                field,
                names if method != "P" else [],
                points,
                sites,
                method,
            )
            if method == "P" and start in events:
                old = events[start]
                require(
                    old["projection"]["sha256"] == receipt["sha256"],
                    "Projection replay mismatch " + start,
                )
                for j, k in enumerate(SITES):
                    validate_velocity(
                        vectors(np.array(receipt["after"]["stations"]))[j], old, k
                    )
                    np.testing.assert_allclose(
                        speeds[codes[j]],
                        old["withheld"][k]["observed"]["speed_m_s"],
                        rtol=0,
                        atol=1.0e-6,
                    )
            if method == "S":
                ref = out
            if method in ("H", "L"):
                receipt["local_estimator"] = method
                receipt["surface_difference_from_S"] = trend(geo, ref, out, dist)
            result["cases"][method] = receipt
        if start in events and done == 0 and not a.repeat:
            proof, _ = project_hour(a, c, geo, a.stage, start, raw, [], points, sites)
            require(proof == result["cases"]["P"], "Repeated projection changed")
        if path.exists():
            require(read(path) == result, "Rerun changed")
        else:
            save(path, result)
        print("Verified", start, flush=True)
        done += 1
        if a.limit and done >= a.limit:
            break


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("project", "cache", "stage", "native"):
        p.add_argument(name, type=Path)
    p.add_argument("--data", type=Path, default=HERE / "data")
    for name in ("chunk", "month", "limit"):
        p.add_argument("--" + name, type=int)
    p.add_argument(
        "--reserve",
        type=int,
        default=1800,
        help="Minimum free space before a new hour, MiB",
    )
    for name in ("episodes", "repeat"):
        p.add_argument("--" + name, action="store_true")
    p.add_argument(
        "--transport",
        type=Path,
        help="Verify all previous hashes and retain hourly native face fluxes and velocities",
    )
    run(p.parse_args())
