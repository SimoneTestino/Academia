"""Independent temporal and spatial verification on two measurement networks."""

import argparse
import gc
import hashlib
import shutil
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
from panel import COAST, HERE, SITES, encode, read, require, save
from projection_panel import closure, coefficients, direct, load_basis, prepare
from reconstruct import (
    SIG_D,
    SIG_V,
    complex_xy,
    decoded,
    forcing,
    paired,
    split_utc,
    vectors,
)
from score import compare, meteorological


def general(a):
    parent = a.project / COAST / "WRF"
    stations = read(parent / "Network/data/piemonte.json")["stations"]
    piem = read(parent / "Verification/data/piemonte-window.json")["instruments"]
    maz = read(parent / "Network/data/context.json")["stations"]["1043"]
    ref = read(parent / "Verification/data/valley.json")["hours"]
    require(stations.keys() == piem.keys() and len(piem) == 12, "Station register")
    for k, t in stations.items():
        valid = all(
            piem[k][field]["sensor_altitude"] == 10 for field in ("speed", "direction")
        )
        require(valid == t["eligible"], "Height exclusion changed")
    return {k: x for k, x in stations.items() if x["eligible"]}, piem, maz, ref


def points(b, stations):
    xy = complex_xy(stations)
    info = {}
    geo = b.geo
    for (key, t), z in zip(stations.items(), xy):
        edge = min(
            z.real - geo.xy.real.min(),
            geo.xy.real.max() - z.real,
            z.imag - geo.xy.imag.min(),
            geo.xy.imag.max() - z.imag,
        )
        require(edge > 0, "Cannot interpolate outside surface cell centres")
        ground = float(geo.sample(geo.ground, z))
        info[key] = dict(
            name=t["name"],
            x=z.real,
            y=z.imag,
            ground_m=ground,
            elevation_m=t["elevation_m"],
            anemometer_height_m=t.get("anemometer_height_m"),
            to_edge_m=float(edge + 500.0),
        )
    return xy, info


def period():
    return [datetime(2026, 12, 10) + timedelta(hours=i) for i in range(144)]


def utc(t):
    return t.isoformat() + "Z"


def path(a, t, instant):
    return (
        a.stage
        / ("instant" if instant else "geography")
        / (t.strftime("%Y%m%d-%H") + ".json")
    )


def proj_piedmont(a, b):
    from regional_carrier import Carrier

    st, _, _, _ = general(a)
    points_pie, _ = points(b, st)
    chunk = None
    for t in period():
        dest = path(a, t, True)
        dest.parent.mkdir(exist_ok=True)
        if dest.exists() and not a.repeat:
            require(read(dest)["utc"] == utc(t), "Wrong clock")
            continue
        require(
            shutil.disk_usage(dest.parent).free > a.reserve * 1024**2,
            "Insufficient space",
        )
        index, k = split_utc(t)
        if chunk != index:
            src = None
            gc.collect()
            src = Carrier(
                b.geo,
                b.c.TO_MAP.transform,
                None,
                True,
                decoded=decoded(a.cache, index, b.register),
            )
            chunk = index
        for array in src.data.values():
            require(
                np.isfinite(array if array.ndim == 2 else array[..., k]).all(),
                "Missing pressure input",
            )
        v, n = src.hour(k)
        v *= b.geo.grid_rotation[..., None]
        raw = np.stack((v.real, v.imag, np.zeros_like(v.real)), axis=-1)
        wind, _, record = direct(
            b.geo, a.stage, utc(t), a.project, a.native, raw, b.base
        )
        stations = {
            key: paired(np.array([b.geo.wind(value, z) for value in (raw, wind)]))
            for key, z in zip(st, points_pie)
        }
        result = dict(
            utc=utc(t),
            index=index,
            offset=k,
            digest=src.sha,
            omitted=n,
            stations=stations,
            verification=record,
        )
        if dest.exists():
            require(read(dest) == result, "Changed instantaneous field")
        save(dest, result)
        print("Piedmont", utc(t), flush=True)


def arguments():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("project", "cache", "stage", "native"):
        p.add_argument(name, type=Path)
    p.add_argument("--data", type=Path, default=HERE / "data")
    p.add_argument("--limit", type=int)
    p.add_argument("--reserve", type=int, default=4096)
    for name in ("repeat", "piedmont", "liguria", "write", "score", "check-pie"):
        p.add_argument("--" + name, action="store_true")
    p.add_argument("--pie", type=Path)
    return p.parse_args()


def sampled(b, targets, values, rot):
    s = np.array([b.geo.sample(values, z) for z in targets])
    return vectors(s) / rot


def proj_liguria(a, b):
    _, _, maz, _ = general(a)
    stations = {**b.station, "1043": maz}
    loc, _ = points(b, stations)
    # The last location is independent of all 19 instruments.
    separation = abs(loc[:, None] - b.loc)
    require(min(separation[-1]) > b.c.CLEARANCE, "Contaminated external check")
    table = load_basis(a)
    require(
        table["names"] == [k + "-" + d for k in b.station for d in ("E", "N")],
        "Basis order",
    )
    rot = np.array([b.c.rotation(*b.c.TO_MAP.transform(z.real, z.imag)) for z in loc])
    response = np.stack([sampled(b, loc, v, rot) for v in table["velocity"]], axis=1)
    feed = forcing(a.cache, b.geo, b.c, b.register)
    next(feed)
    for i, t in enumerate(b.dates[: a.limit]):
        dest = path(a, t, False)
        dest.parent.mkdir(exist_ok=True)
        if dest.exists() and not a.repeat:
            require(read(dest)["utc"] == utc(t), "Wrong clock")
            continue
        require(
            shutil.disk_usage(dest.parent).free > a.reserve * 1024**2,
            "Insufficient space",
        )
        raw, epochs = feed.send(t)
        field, d, record = direct(
            b.geo, a.stage, utc(t), a.project, a.native, raw, b.base
        )
        pred = sampled(b, loc, raw[:, :, 0, :2], rot)
        P = sampled(b, loc, field[:, :, 0, :2], rot)
        s = b.panel["speed"][i]
        direction = b.panel["bearing"][i]
        resolved = (
            b.eligible & np.isfinite(direction) & (s >= b.c.CALM) & np.isfinite(s)
        )
        methods = {}
        assigned = []
        weights = []
        uv = meteorological(s, direction)
        for j, key in enumerate(stations):
            ix = np.flatnonzero(resolved & (separation[j] > b.c.CLEARANCE))
            require(
                len(ix) > 0 and j not in ix and not set(ix) & set(b.codes),
                "Withholding failed",
            )
            row = coefficients(b, ix, uv[ix], np.full(len(ix), SIG_D), pred[:-1])
            require(
                np.all(row.reshape(-1, 2)[separation[j] <= b.c.CLEARANCE] == 0.0),
                "Withheld residual entered analysis",
            )
            weights.append(row)
            assigned.append(ix.tolist())
            u = P[j] + response[j] @ row
            methods[key] = paired(np.array([pred[j], P[j], u]))
        for role in ("H", "L"):
            idx = np.r_[ix, b.codes]
            values = np.r_[uv[ix], vectors(b.panel[role][i])]
            err = np.r_[np.full(len(ix), SIG_D), np.full(len(SITES), SIG_V)]
            row = coefficients(b, idx, values, err, pred[:-1])
            weights.append(row)
            methods["1043"] += paired(np.array([P[-1] + response[-1] @ row]))
        weights = np.stack(weights)
        divs = weights @ table["residual"] + d
        audits = []
        for row, dres in zip(weights, divs):
            flux = {
                k: f + float(np.dot(row, table["flux"][k]))
                for k, f in record["flux"].items()
            }
            audits.append(closure(dres, b.base, flux))
        result = dict(
            utc=utc(t),
            sources=epochs,
            stations=methods,
            used=[[b.panel["sites"][h].item() for h in row] for row in assigned],
            projection=record,
            maximum={k: max(r[k] for r in audits) for k in audits[0]},
        )
        if dest.exists():
            require(read(dest) == result, "Changed spatial check")
        save(dest, result)
        print("Liguria", utc(t), flush=True)


def piedmont_observations(a):
    """The first verification window stopped on 13 December. Recover 14–15
    December from the very same archived payloads, with no change of source."""
    import sys

    sys.path.insert(0, str(a.project / COAST / "WRF/Network/scripts"))
    import piemonte as p

    st, ref, _, _ = general(a)
    new = {}
    for key, r in st.items():
        expected = {
            "geometry": {
                "type": "Point",
                "coordinates": [r[k] for k in ("longitude", "latitude", "elevation_m")],
            }
        }
        code = key.removeprefix(p.PREFIX)
        for suffix in (".geojson", ".dirv.geojson"):
            require(
                (a.pie / (code + suffix)).is_file(),
                "Use archived snapshot, not rolling data",
            )
        s, si = p.load_feed(a.pie, code, "velv", expected)
        d, di = p.load_feed(a.pie, code, "dirv", expected)
        require(
            si == ref[key]["speed"] and di == ref[key]["direction"], "Archive signature"
        )
        hours = {}
        for t in period():
            stamp = t.isoformat(timespec="minutes")
            v, z = s.get(stamp), d.get(stamp)
            speed, bearing = p.valid(v), p.valid(z)
            require(speed is None or speed >= 0, "Negative speed")
            item = dict(
                **p.pair(speed, 360 if bearing == 0 else bearing),
                speed_flag=p.flag(v),
                direction_flag=p.flag(z),
            )
            if utc(t) in ref[key]["hours"]:
                require(item == ref[key]["hours"][utc(t)], "Clock or unit mismatch")
            hours[utc(t)] = item
        new[key] = hours
    return new


def group_scores(speed, bearing, rows, names, keys):
    active = np.ones(speed.shape, dtype=bool)
    methods = {name: rows[:, :, j] for j, name in enumerate(names)}
    overall = compare(speed, bearing, methods, active)
    scores = {}
    for j, key in enumerate(keys):
        scores[key] = compare(
            speed[:, j],
            bearing[:, j],
            {k: v[:, j] for k, v in methods.items()},
            active[:, j],
        )
    median = {}
    for name in names:
        available = [
            s["scores"][name]["nmae"]
            for s in scores.values()
            if s["scores"][name]["nmae"] is not None
        ]
        median[name] = float(np.median(available)) if available else None
    return dict(all=overall, median_across_stations=median, stations=scores)


def readout(pairs, dates, keys, col):
    return np.array([[pairs[k][utc(t)][col] for k in keys] for t in dates], dtype=float)


def pie_report(a, b):
    st, ref, _, _ = general(a)
    _, info = points(b, st)
    r = piedmont_observations(a)
    speed, direction = (readout(r, period(), st, k) for k in ("speed_m_s", "from_deg"))
    out = []
    digest = hashlib.sha256()
    for t in period():
        row = read(path(a, t, True))
        require(
            row["utc"] == utc(t) and set(row["stations"]) == set(st),
            "Piedmont time or stations",
        )
        out.append([row["stations"][k] for k in st])
        digest.update(encode(row))
    metrics = group_scores(
        speed, direction, vectors(np.array(out)), ["unprojected", "P"], st
    )
    flags = {}
    from collections import Counter

    for key in st:
        flags[key] = {
            col: dict(Counter(t[col] for t in r[key].values()))
            for col in ("speed_flag", "direction_flag")
        }
    return dict(
        first=utc(period()[0]),
        last=utc(period()[-1]),
        field_sha256=digest.hexdigest(),
        snapshot_sha256=hashlib.sha256(encode(r)).hexdigest(),
        locations=info,
        flag_counts=flags,
        excluded_heights_m={
            k: m["speed"]["sensor_altitude"] for k, m in ref.items() if k not in st
        },
        **metrics,
    )


def liguria_report(a, b):
    _, _, maz, ref = general(a)
    _, info = points(b, b.station)
    _, location = points(b, {"1043": maz})
    digest = hashlib.sha256()
    models, extra, metrics = [], [], []
    worst = 0.0
    for t in b.dates:
        row = read(path(a, t, False))
        origin = read(a.stage / "evaluation" / path(a, t, False).name)
        require(
            row["utc"] == origin["utc"] == utc(t)
            and row["sources"] == origin["sources"],
            "Clock mismatch",
        )
        require(
            row["projection"]["hashes"] == origin["cases"]["P"]["hashes"],
            "Native field mismatch",
        )
        x = vectors(np.array([row["stations"][k] for k in b.station]))
        for j, key in enumerate(b.station):
            require(
                not set(row["used"][j]) & set(SITES + (key,)),
                "Withheld instrument used",
            )
        for j, method in enumerate(("P", "S"), start=1):
            target = vectors(np.array(origin["cases"][method]["after"]["stations"]))
            worst = max(worst, float(np.max(abs(target - x[b.codes, j]))))
        models.append(x)
        extra.append(vectors(np.array(row["stations"]["1043"])))
        metrics.append(row["maximum"])
        digest.update(encode(row))
    require(worst < 1e-10, "Difference at primary targets")
    obs, ang = b.panel["speed"], b.panel["bearing"]
    names = ["unprojected", "P", "S"]
    scores = group_scores(obs, ang, np.array(models), names, b.station)
    lig = dict(
        first=utc(b.dates[0]),
        last=utc(b.dates[-1]),
        field_sha256=digest.hexdigest(),
        matched_native=len(models),
        maximum_target_difference=worst,
        maximum={k: max(m[k] for m in metrics) for k in metrics[0]},
        locations=info,
        **scores,
    )
    t0 = datetime(2026, 12, 5)
    times = [t0 + timedelta(hours=h) for h in range(216)]
    intervals = np.array([b.dates.index(t) for t in times])
    # The OPAS file contains nine local CET days. The last UTC hour of the
    # declared period falls outside the archive. Keep the requested grid
    # and keep that slot missing, including in the three-way comparison.
    missing = [utc(t) for t in times if utc(t) not in ref]
    require(missing == ["2026-12-13T23:00:00Z"], "Verify OPAS support before re-use")

    def observed(t, col):
        key = utc(t)
        return ref[key][col] if key in ref else np.nan

    s, d = [
        np.array(
            [
                [observed(t + timedelta(hours=dt), col) for t in times]
                for dt in (-1, 0, 1)
            ],
            float,
        )
        for col in ("speed_m_s", "from_deg")
    ]
    keep = np.all(np.isfinite(s), axis=0)
    # Hold direction eligibility fixed as well for the clock check.
    d[:, ~np.all(np.isfinite(d) & (s >= 0.5), axis=0)] = np.nan
    inputs = {
        k: np.asarray(extra)[intervals, i] for i, k in enumerate(names + ["H", "L"])
    }
    seen = {
        str(off): compare(s[i], d[i], inputs, keep) for i, off in enumerate((-1, 0, 1))
    }
    sd = np.array([observed(t, "speed_m_s") for t in times], float)
    dd = np.array([observed(t, "from_deg") for t in times], float)
    valley = dict(
        first=utc(times[0]),
        last=utc(times[-1]),
        locations=location,
        shifts=seen,
        outside_archive=missing,
        unshifted=compare(sd, dd, inputs, np.ones(len(times), dtype=bool)),
    )
    return lig, valley


def report(a, b):
    require(a.pie is not None, "Specify --pie with the captured Piedmont directory")
    obj = {"piedmont": pie_report(a, b)}
    if not a.check_pie:
        obj["liguria"], obj["mazzucca"] = liguria_report(a, b)
        target = a.data / "geography.json"
        if a.write:
            save(target, obj)
        require(read(target) == obj, "Geographical comparison changed")
    for key, r in obj.items():
        x = r["all"] if key != "mazzucca" else r["unshifted"]
        print(
            key,
            x["with_speed"],
            {
                k: (round(v["nmae"], 4), v["hits"], v["false"])
                for k, v in x["scores"].items()
            },
        )


if __name__ == "__main__":
    a = arguments()
    b = prepare(a)
    if a.piedmont:
        proj_piedmont(a, b)
    if a.liguria:
        proj_liguria(a, b)
    if a.score or a.check_pie:
        report(a, b)
