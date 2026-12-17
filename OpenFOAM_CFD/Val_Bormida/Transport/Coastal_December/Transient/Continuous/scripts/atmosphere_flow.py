"""Build the two continuous face histories on one registered OpenFOAM mesh."""

import argparse
import gzip
import hashlib
import shutil
import sys
import tempfile
from datetime import timedelta
from pathlib import Path

import numpy as np
from window import (
    COUNT,
    HERE,
    ROOT,
    file,
    install,
    read,
    require,
    save,
    slots,
    utc,
)

R = HERE.parent
PA = next(p for p in (R / "assimilation", R / "Assimilation") if p.is_dir())
sys.path[:0] = [str(PA / "scripts"), str(R / "scripts")]
import boundary_layer as bl
import projection_panel as pp
import reconstruct as rc
import wind_sequence as ws
from aloft import verify
from panel import SITES

LABELS = ("regional", "L")
DEG = 180 / np.pi
ASSETS = HERE / "data"


def tag(t):
    return file(t).split(".")[0]


def sha(z):
    return hashlib.sha256(z).hexdigest()


def indexed():
    return {f["utc"]: f for f in read(ROOT / "profiles.json")["hours"]}


def record(t, cache, first):
    reg = first.get(utc(t))
    low = reg or read(cache / "wrf-receipts" / (tag(t) + ".json"))
    require(low["utc"] == utc(t), "Weather chronology")
    return low, verify(low, cache / "wrf-aloft" / file(t))


def weather(a, t, old, g):
    f, h = record(t, a.cache, old)
    km = bl.coefficient(
        f, a.cache / "wrf-profiles" / file(t), a.cache / "wrf-aloft" / file(t), h, g
    )
    with tempfile.TemporaryDirectory(dir=a.work) as d:
        m, pbl = ws.read_forcing(
            t.day, t.hour, a.cache / "wrf-profiles", Path(d), {utc(t): f}
        )
    return f, km, m, pbl


def regional(a, t, b, i, work, pair):
    import project_wrf

    ref = dict(pair[0][2])
    for k in ("x_m", "y_m", "z_agl_m", "ground_wrf_m"):
        np.testing.assert_array_equal(ref[k], pair[1][2][k])
    for k in ws.FIELDS:
        ref[k] = 0.5 * (ref[k].astype(float) + pair[1][2][k].astype(float))
    np.savez(work / "mean.npz", **ref)
    ws.reference(a.native, work, utc(t))
    project_wrf.imported_wind(a.project, work, work / "mean.npz", "5")
    raw = b.geo.read(work / "wrf-5/0/Uwrf")
    network = {"stations": {}}
    for s, speed, d in zip(
        b.station, b.panel["speed"][i], b.panel["bearing"][i], strict=True
    ):
        if not np.isfinite(speed):
            continue
        obs = {
            "speed_m_s": float(speed),
            "from_deg": float(d) if np.isfinite(d) else None,
        }
        network["stations"][s] = dict(b.station[s], hours={utc(t): obs})
    rows, _ = b.c.stations_for_day(network, utc(t), b.geo)
    field, names = b.c.innovate(b.geo, raw, rows, SITES)
    return field, names


def history(a, t, b, i, work, feed):
    raw, epochs = feed.send(t)
    pred = np.array([b.geo.wind(raw, x) for x in b.loc])
    s = b.panel["speed"][i]
    d = b.panel["bearing"][i]
    take = b.eligible & np.isfinite(d) & (s >= b.c.CALM) & np.isfinite(s)
    rows = np.flatnonzero(take)
    names = b.panel["sites"][rows].tolist()
    uv = -1j * s[take] * np.exp(-1j * np.deg2rad(d[take]))
    vals = np.r_[uv, rc.vectors(b.panel["L"][i])]
    err = np.r_[np.full(len(rows), rc.SIG_D), np.full(len(SITES), rc.SIG_V)]
    field = rc.update(b.geo, raw, pred, np.r_[rows, b.codes], vals, err, b.system)
    rc.template(a.project, work, a.native, utc(t))
    return field, names


def archive_phi(src, dst, key):
    p = dst.with_suffix(".tmp")
    with (
        src.open("rb") as f,
        gzip.GzipFile(filename=p, mode="wb", mtime=0, compresslevel=2) as z,
    ):
        shutil.copyfileobj(f, z)
    with gzip.open(p, "rb") as f:
        require(sha(f.read()) == key, "Lost face precision")
    p.replace(dst)


def receipt(a, t, b, i, method, feed, pair, registered):
    folder = a.work / method
    folder.mkdir(exist_ok=True, parents=True)
    label = tag(t)
    stamp = utc(t)
    start = folder / (label + ".json")
    phi = folder / (label + ".phi.gz")
    met = folder / (label + ".npz")
    if start.exists():
        r = read(start)
        require(r["utc"] == stamp and r["method"] == method, "Field changed")
        with gzip.open(phi, "rb") as z:
            require(sha(z.read()) == r["sha256"]["phi"], "Face checksum")
        require(sha(met.read_bytes()) == r["met"], "Meteorological input")
        return r
    with tempfile.TemporaryDirectory(dir=a.work) as d:
        work = Path(d)
        if method == "regional":
            field, names = regional(a, t, b, i, work, pair)
        elif method == "L":
            field, names = history(a, t, b, i, work, feed)
        else:
            raise ValueError(method)
        require(
            len(names) > 0 and not set(names).intersection(SITES),
            "Leaked station or missing donor",
        )
        case = work / "analysis"
        info = b.c.project(case, work, "5", b.geo, field, names, SITES)
        out = b.geo.read(case / "0/U")
        check = rc.evaluate(b.geo, b.points, b.sites, out)
        if stamp in registered:
            original = (
                registered[stamp]["projection"]
                if method == "regional"
                else read(a.stage / "fields" / (t.strftime("%Y%m%d-%H") + ".json"))[
                    "cases"
                ]["L"]
            )
            require(
                info["sha256"] == original["sha256"],
                "Replayed projection changed " + stamp,
            )
        archive_phi(case / "0/phi", phi, info["sha256"]["phi"])
        z = np.arange(40, 651, 10, dtype=float)
        wind = []
        for j, point in enumerate(b.sites):
            col = b.geo.sample(out[..., :2], point)
            heights = b.geo.sample(b.geo.agl, point)
            w = np.array([np.interp(z, heights, v) for v in col.T]).T
            np.testing.assert_allclose(
                w[z == 60][0], check["stack_grid"]["60"][j], rtol=0.0, atol=2.0e-14
            )
            wind.append(w)
        np.savez_compressed(
            met,
            velocity=wind,
            z=z,
            sites=b.sites,
            surface=out[:, :, :1, :2].astype("<f4"),
        )
        r = dict(
            utc=stamp,
            method=method,
            sha256=info["sha256"],
            met=sha(met.read_bytes()),
            max_div=info["volume_projection"]["maxAbsDivergenceAfter"],
            closure=info["boundary_relative_closure"],
            used=names,
            after=check,
        )
        save(start, r)
        return r


def met_fields(a, b, t, pair, common):
    label = tag(t)
    dest = a.work / "mixing"
    dest.mkdir(exist_ok=True)
    pack = dest / (label + ".npz")
    km = ((pair[0][1] + pair[1][1]) * 0.5).astype("<f4")
    require(
        np.isfinite(km).all() and km.min() >= 0.0999 and km.max() <= 1000.00001,
        "Mixing bounds",
    )
    if label in common:
        with np.load(a.mixing / (label + ".npz")) as f:
            require(sha(f["km"].tobytes()) == common[label]["km_sha256"], "Prior K")
            np.testing.assert_array_equal(km, f["km"][..., :13])
    met = ws.summarize_pbl(b.geo, [e[3] for e in pair])
    keep = {k: np.array([b.geo.sample(v, x) for x in b.sites]) for k, v in met.items()}
    for k in ("PBLH", "UST", "PSFC"):
        require(keep[k].min() > 0, "Weather " + k)
    np.savez_compressed(pack, km=km, **keep)
    return dict(
        sha256=sha(km.tobytes()),
        weather={k: v.tolist() for k, v in keep.items()},
        profiles=[e[0]["arrays_sha256"] for e in pair],
    )


def validate_field(a, r, archive):
    t = r["utc"]
    if t in archive:
        path = (
            a.stage
            / "evaluation"
            / (t[:10].replace("-", "") + "-" + t[11:13] + ".json")
        )
        ref = read(path)["cases"]["L"]

        def stack(p):
            x = p["after"]
            return np.vstack(
                [x["stations"], x["stack_grid"]["10"], x["stack_grid"]["60"]]
            )

        require(r["cases"]["L"]["used"] == ref["used"], "L inputs changed")
        dv = float(np.max(abs(stack(ref) - stack(r["cases"]["L"]))))
        require(dv < 1.0e-5, "Factored velocity check")
        return dv
    return None


def build(a):
    install(a.project)
    old = indexed()
    common = read(ROOT / "mixing.json")
    reg = {r["utc"]: r for d in (5, 8) for r in read(ROOT / f"wind-{d}-regional.json")}
    b = pp.prepare(a)
    feed = rc.forcing(a.cache / "icon", b.geo, b.c, b.register)
    next(feed)
    dest = a.work / "flows"
    dest.mkdir(exist_ok=True, parents=True)
    rows = []
    edge = None
    for ix, t in enumerate(slots()):
        if a.first > ix or ix >= a.stop:
            continue
        i = b.dates.index(t)
        start = dest / (tag(t) + ".json")
        if not start.exists():
            if a.check:
                raise FileNotFoundError("Incomplete record " + utc(t))
            require(
                shutil.disk_usage(dest).free > a.reserve * 1024**2,
                "Insufficient scratch space",
            )
            nt = t + timedelta(hours=1)
            if not (a.cache / "wrf-aloft" / file(nt)).exists():
                if a.ready:
                    break
                raise FileNotFoundError(file(nt))
            if edge is None:
                edge = weather(a, t, old, b.geo)
            pair = [edge, weather(a, nt, old, b.geo)]
            m = met_fields(a, b, t, pair, common)
            res = {
                method: receipt(a, t, b, i, method, feed, pair, reg)
                for method in LABELS
            }
            row = dict(utc=utc(t), met=m, cases=res)
            save(start, row)
            edge = pair[1]
            print(ix, utc(t), *[e["max_div"] for e in res.values()], flush=True)
        else:
            edge = None
            row = read(start)
            require(row["utc"] == utc(t), "Shifted row")
            for key in LABELS:
                require(
                    row["cases"][key] == receipt(a, t, b, i, key, None, None, reg),
                    "Stored projection",
                )
        rows.append(row)
    if a.first != 0 or len(rows) < COUNT:
        return
    archive = {
        r["low"]["utc"]: r["low"]["arrays_sha256"]
        for r in read(ASSETS / "atmosphere.json")["hours"]
    }
    for row, t in zip(rows, slots(), strict=True):
        row["L_max_check_m_s"] = validate_field(a, row, archive)
        name = file(t)
        with np.load(a.work / "mixing" / name) as mix:
            require(sha(mix["km"].tobytes()) == row["met"]["sha256"], "K changed")
            for k, v in row["met"]["weather"].items():
                np.testing.assert_array_equal(mix[k], v)
        require(
            [archive[utc(t + timedelta(hours=j))] for j in (0, 1)]
            == row["met"]["profiles"],
            "Changed time bounds",
        )
    out = dict(holdout=list(SITES), pilot_sites_m=rc.paired(b.sites), hours=rows)
    path = ASSETS / "projections.json"
    if a.write:
        save(path, out)
    require(out == read(path), "Wind history changed")


def args():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("project", "cache", "stage", "native", "mixing", "work"):
        p.add_argument(k, type=Path)
    p.add_argument("--data", type=Path, default=PA / "data")
    p.add_argument("--first", type=int, default=0)
    p.add_argument("--stop", type=int, default=COUNT)
    p.add_argument("--reserve", type=int, default=4096)
    p.add_argument("--ready", action="store_true")
    p.add_argument("--check", action="store_true")
    p.add_argument("--write", action="store_true")
    return p.parse_args()


if __name__ == "__main__":
    build(args())
