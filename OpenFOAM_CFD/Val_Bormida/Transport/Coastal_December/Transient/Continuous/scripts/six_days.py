"""Six-day playback. Air, release, travel history and instrument values share a clock."""

import argparse
import hashlib
import json
import sys
from collections import Counter
from datetime import timedelta
from pathlib import Path

import numpy as np
from assess import DATA, FIELDS, SITES
from window import COUNT, HERE, ROOT, read, require, save, slots, utc

sys.path.insert(0, str(HERE.parent / "scripts"))
from traces import traces
from view_packet import pack, sha, volume


def encode(o):
    return (
        json.dumps(
            o,
            allow_nan=False,
            sort_keys=True,
            ensure_ascii=False,
            separators=(",", ":"),
        ).encode()
        + b"\n"
    )


def packet(dest, name, payload, write):
    raw = encode(payload)
    sig = hashlib.sha256(raw).hexdigest()
    filename = f"{name}-{sig[:12]}.json"
    path = dest / filename
    require(len(raw) < 9_000_000, "Oversized chunks")
    if write:
        if path.exists():
            require(path.read_bytes() == raw, "Corrupt playback asset")
        else:
            tmp = path.with_suffix(".tmp")
            tmp.write_bytes(raw)
            tmp.replace(path)
    require(path.read_bytes() == raw, "Web playback mismatch")
    return dict(name=filename, sha256=sig, length=len(raw))


def bases(mesh):
    with np.load(mesh) as f:
        cells = f["thickness_m"].astype(float)
        nodes = f["ground_m"].astype(float)
        terrain = (
            nodes[1:, 1:] + nodes[:-1, 1:] + nodes[1:, :-1] + nodes[:-1, :-1]
        ) / 4
        np.testing.assert_allclose(terrain + cells.sum(axis=2), 4000.0, atol=0.005)
        first = f["z_msl_m"][:, :, 0] - terrain
        require(np.max(abs(first - 10.0)) < 1.0, "Unexpected first layer")
        require(cells.shape == (130, 121, 13), "Incompatible native grid")
        return terrain, cells, [float(first.min()), float(first.max())]


def line(a, ix, field, receipts, terrain):
    t = slots()[ix]
    orig = receipts[ix]
    row = orig["cases"][field]
    source = a.work / field / t.strftime("%d-%H.npz")
    require(
        row["utc"] == orig["utc"] == utc(t) and row["met"] == sha(source),
        "Wind archive",
    )
    with np.load(source) as content:
        surface = content["surface"]
    require(
        surface.shape == (130, 121, 1, 2) and np.isfinite(surface).all(),
        "Surface shape",
    )
    wind = np.dstack((surface[:, :, 0, :].astype(float), terrain))
    paths = traces(wind.tolist())
    counts = np.array([len(p) for p in paths], dtype="<i2")
    coords = np.array([z for p in paths for z in p])
    resolution = np.array([100.0, 100.0, 1.0, 100.0])
    encoded = np.rint(coords * resolution).astype("<i2")
    require(
        np.max(abs(coords * resolution - encoded)) < 0.5001
        and len(counts) > 0
        and counts.min() > 1,
        "Wind drawing precision",
    )
    return dict(
        n=pack(counts), p=pack(encoded), segments=len(counts), phi=row["sha256"]["phi"]
    )


def tracer(a, id, row, clock, stock, dz, overlay, addresses):
    f = a.work / "tracer" / id / clock.strftime("%d-%H.npz")
    require(
        row["utc"] == utc(clock) and row["arrays_sha256"] == sha(f),
        "Trajectory mismatch",
    )
    require(row["phi"] == overlay["phi"], "Wrong wind for tracer")
    q = row["budget"]
    require(
        q["dt_s"] == 60 and q["steps"] == 60 and abs(q["source_per_s"] - 1.0) < 1.0e-9,
        "Source not continuous",
    )
    with np.load(f) as fields:
        z = fields["volume"].astype(float)
        payload, loss = volume(z, dz, q["final_s"], decades=10)
        np.testing.assert_allclose(
            fields["end"], np.sum(z * dz * 1e6, axis=-1), atol=1.0e-10, rtol=1.0e-6
        )
        level = [float(fields["gl"][j, i] * 1.0e6) for i, j in addresses]
        np.testing.assert_array_equal(level, row["cell"])
    sea = row["end"]["sea_s"]
    coast = row["end"]["coast_s"]
    emitted = stock["input"]
    mass = (
        100
        * np.array(
            [
                q["final_s"] - sea - coast,
                coast,
                sea,
                sum(stock[p] for p in ("west", "east", "south", "north")),
                stock["top"],
            ]
        )
        / emitted
    )
    require(
        abs(mass.sum() - 100.0) < 1.0e-4 and mass.min() > -1.0e-4,
        "Broken material balance",
    )
    note = dict(mode=row["mode"], issue=row["issue"], height=row["assigned_mean_agl_m"])
    return (
        dict(
            end=(clock + timedelta(hours=1)).strftime("%H:%M"),
            level=level,
            mass=mass.tolist(),
            over10_s=row["end"]["over_10km_s"],
            over50_s=row["end"]["over_50km_s"],
            in_grid_s=q["final_s"],
            utc=row["utc"],
            **note,
        ),
        payload,
        dict(utc=row["utc"], **loss),
    )


def wind(a, i, field, receipts, terrain):
    t = slots()[i]
    actual = receipts[i]["cases"][field]
    require(actual["utc"] == utc(t), "Wrong velocity")
    require(
        actual["met"] == sha(a.work / field / t.strftime("%d-%H.npz")),
        "Source modified",
    )
    cache = a.work / "drawing" / (field + "-" + t.strftime("%d-%H") + ".json")
    if not cache.is_file() or a.retrace:
        cache.parent.mkdir(exist_ok=True, parents=True)
        record = line(a, i, field, receipts, terrain)
        if cache.exists():
            require(record == read(cache), "Changed streamlines")
        else:
            save(cache, record)
    out = read(cache)
    require(out["phi"] == actual["sha256"]["phi"], "Wrong face flux")
    return out


def ledgers(a, field, span):
    result = []
    for site in SITES:
        name = f"{site}-{field}-history"
        p = DATA / "runs" / (name + ".json")
        if not p.is_file() and a.pilot:
            p = a.work / "tracer" / name / "restart.json"
        series = read(p)
        meta = series["config"]
        require(
            meta["site"] == site
            and meta["field"] == field
            and meta["test"] == "history"
            and meta["start"] == 0
            and meta["stop"] == COUNT
            and meta["id"] == name,
            "Wrong history",
        )
        require(
            len(series["hours"]) >= span and (a.pilot or len(series["hours"]) == span),
            "Missing hour",
        )
        result.append((name, series["hours"][:span]))
    return result


def assemble(a):
    a.dest.mkdir(parents=True, exist_ok=True)
    require(
        not a.dest.is_symlink() and (not a.pilot or not a.dest.is_relative_to(HERE)),
        "Use a separate pilot folder",
    )
    terrain, dz, layer = bases(a.mesh)
    projection = read(DATA / "projections.json")["hours"]
    require(len(projection) == COUNT, "Wind period")
    span = a.pilot or COUNT
    require(span % 24 == 0 and 24 <= span <= COUNT, "Only complete days")
    sites = read(ROOT / "stations.json")["sites"]
    addresses = [s["main"]["cell"] for s in sites]
    display, checks = {}, {}
    for field in FIELDS:
        packets = {}
        registered = {}
        sources = ledgers(a, field, span)
        fluxes = [Counter() for x in sources]
        for j in range(0, span, 24):
            date = j // 24 + 3
            k = field + "-" + str(date)
            series = []
            dust = [[], []]
            for i, t in enumerate(slots()[j : j + 24], j):
                streams = wind(a, i, field, projection, terrain)
                series.append(streams)
                for idx, (site, (identity, rows)) in enumerate(
                    zip(SITES, sources, strict=True)
                ):
                    history = fluxes[idx]
                    history.update(rows[i]["budget"]["net_out_s"])
                    history.update({"input": 3600.0})
                    info, vol, loss = tracer(
                        a, identity, rows[i], t, history, dz, streams, addresses
                    )
                    checks.setdefault(identity, []).append(loss)
                    dust[idx].append(vol)
                    registered.setdefault(site, []).append(info)
            blobs = {"wind": series, **dict(zip(SITES, dust, strict=True))}
            packets[str(date)] = {
                name: packet(a.dest, f"journey-{k}-{name}", payload, a.write)
                for name, payload in blobs.items()
            }
            print(
                "Packed",
                k,
                "bytes",
                sum(q["length"] for q in packets[str(date)].values()),
                flush=True,
            )
        display[field] = dict(assets=packets, hours=registered)
    ledger = dict(
        decades=10,
        first_layer_m=layer,
        station_ids=[s["id"] for s in sites],
        fields=display,
    )
    path = a.dest / "six-days.json"
    if a.write:
        save(path, ledger)
    require(read(path) == ledger, "Inconsistent web series")
    verified = dict(
        first_layer_m=layer,
        sha256=sha(path),
        checks=checks,
        assets={k: v["assets"] for k, v in display.items()},
    )
    if not a.pilot:
        p = DATA / "playback.json"
        if a.write:
            save(p, verified)
        require(verified == read(p), "Web receipt mismatch")
    for identity, loss in checks.items():
        print(
            identity,
            len(loss),
            max(x["rel_L1"] for x in loss),
            max(x["not_drawn"] for x in loss),
            flush=True,
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("mesh", "work", "dest"):
        p.add_argument(k, type=Path)
    p.add_argument("--write", action="store_true")
    p.add_argument("--pilot", type=int)
    p.add_argument("--retrace", action="store_true")
    assemble(p.parse_args())
