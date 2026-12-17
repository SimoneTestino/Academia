"""Hourly OpenVDB display sequences from the actual six-day finite-volume histories.

Uses a conservative geometric transfer first. The only final quantisation is
binary16 for OpenVDB display. The source of all reported concentrations and
balances remains the independent finite-volume ledger.
"""

import argparse
import json
import shutil
import sys
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
import openvdb as vdb

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE.parent / "scripts"))
from export_vdb import digest, read, transfer

DZ = 25.0
SCALE = 1.0e-7
SITES = ("ferrania", "cengio")
MET = ("regional", "L")
AFFINE = [
    [1, 0, 0, 0],
    [0, 1, 0, 0],
    [0, 0, DZ * 0.001, 0],
    [-64.5, -54.5, DZ * 0.0005, 1],
]
START = datetime(2026, 12, 3, 0)


def require(cond, key):
    if not cond:
        raise ValueError(key)


def check(path, x, q, meta):
    grid = vdb.read(str(path), "density")
    require(grid.gridClass == vdb.GridClass.FOG_VOLUME, "Density")
    for k, v in meta.items():
        native = grid[k]
        if isinstance(v, float):
            np.testing.assert_allclose(native, v, atol=1.0e-15, rtol=2.0e-7)
        else:
            require(v == native, k)
    values = np.empty_like(x)
    grid.copyToArray(values)
    np.testing.assert_array_equal(values, q)
    np.testing.assert_allclose(grid.transform.indexToWorld((0, 0, 0)), AFFINE[-1][:3])
    np.testing.assert_allclose(
        grid.transform.indexToWorld((120, 129, 159)), [55.5, 74.5, 3.9875]
    )
    denom = x.sum(dtype=float)
    errors = dict(
        relative_mass=float(abs(values.sum(dtype=float) / denom - 1.0)),
        relative_L1=float(abs(values - x).sum(dtype=float) / denom),
        relative_columns_L1=float(
            abs(values.sum(axis=2, dtype=float) - x.sum(axis=2, dtype=float)).sum()
            / denom
        ),
        relative_peak=float(abs(values.max() / x.max() - 1)),
        dropped_underflow=float(x[values == 0].sum(dtype=float) / denom),
    )
    require(
        errors["relative_L1"] < 0.00051
        and errors["relative_mass"] < 0.00051
        and errors["relative_columns_L1"] < 0.00051
        and errors["relative_peak"] < 0.00051
        and abs(errors["dropped_underflow"]) < 0.00001,
        "OpenVDB precision",
    )
    return errors


def emit(path, x, meta):
    q = x.astype("<f2").astype("<f4")
    require(np.isfinite(q).all() and q.max() > 0.0, "Out of range")
    if not path.exists():
        g = vdb.FloatGrid()
        g.name = "density"
        g.gridClass = vdb.GridClass.FOG_VOLUME
        g.saveFloatAsHalf = True
        g.transform = vdb.createLinearTransform(AFFINE)
        for k, v in meta.items():
            g[k] = v
        # Turning true binary16 underflows into inactive zero tiles saves disk
        # without an opacity cutoff or a per-frame change in exposure.
        g.copyFromArray(q)
        tmp = path.with_suffix(".writing.vdb")
        vdb.write(str(tmp), grids=[g])
        err = check(tmp, x, q, meta)
        tmp.replace(path)
        return err
    return check(path, x, q, meta)


def run(a):
    with np.load(a.mesh) as m:
        g = m["ground_m"].astype(float)
        z = 0.25 * (g[:-1, :-1] + g[1:, :-1] + g[:-1, 1:] + g[1:, 1:])
        t = m["thickness_m"].astype(float)
        np.testing.assert_allclose(m["x_m"], 380500 + np.arange(121) * 1000)
        np.testing.assert_allclose(m["y_m"], 4855500 + np.arange(130) * 1000)
    edges = z[..., None] + np.cumsum(
        np.concatenate((np.zeros((*z.shape, 1)), t), axis=2), axis=2
    )
    require(
        np.max(np.abs(edges[:, :, -1] - 4000)) < 0.005 and t.min() > 0 and z.min() >= 0,
        "Geometry",
    )
    manifest = read(HERE / "data/projections.json")["hours"]
    receipts = {}
    for met in MET:
        for site in SITES:
            run = site + "-" + met + "-history"
            series = read(HERE / "data/runs" / (run + ".json"))
            require(
                series["config"]["id"] == run
                and len(series["hours"]) == 144
                and series["config"]["dt"] == 60,
                "History",
            )
            dest = a.volumes / run
            dest.mkdir(exist_ok=True, parents=True)
            frames = []
            for i, (r, proof) in enumerate(
                zip(series["hours"], manifest, strict=True), 1
            ):
                moment = START + timedelta(hours=i - 1)
                require(r["utc"] == proof["utc"] == moment.isoformat() + "Z", "Time")
                require(r["phi"] == proof["cases"][met]["sha256"]["phi"], "Advection")
                src = a.work / "tracer" / run / moment.strftime("%d-%H.npz")
                require(digest(src) == r["arrays_sha256"], "Native source")
                with np.load(src) as f:
                    c = f["volume"]
                    column = f["end"].astype(float)
                diff = (c.astype(float) * t).sum(axis=-1) * 1.0e6 - column
                require(np.abs(diff).sum() < 1.0e-6 * column.sum(), "Native column")
                values, err = transfer(c, edges, DZ)
                values /= SCALE
                stock = values.sum(dtype=float) * SCALE * DZ * 1.0e6
                close = float(abs(stock / r["budget"]["final_s"] - 1))
                require(close < 1.0e-6, "Mass transfer")
                meta = dict(
                    utc_end=(moment + timedelta(hours=1)).isoformat() + "Z",
                    source_sha256=r["arrays_sha256"],
                    carrier_sha256=r["phi"],
                    release_sha256=r["source"],
                    frame=i,
                    C_over_Q_per_density=SCALE,
                    vertical_bin_m=DZ,
                )
                file = dest / f"volume_{i:04d}.vdb"
                if not file.exists():
                    require(not a.verify_only, "Missing verified asset")
                    require(
                        shutil.disk_usage(dest).free > a.reserve * 1024**2,
                        "Scratch reserve",
                    )
                precision = emit(file, values, meta)
                frames.append(
                    dict(
                        **meta,
                        name=file.name,
                        sha256=digest(file),
                        precision=precision,
                        bytes=file.stat().st_size,
                        remap_l1=err,
                        remap_inventory=close,
                    )
                )
                if i % 12 == 0:
                    print(
                        run,
                        i,
                        "frames",
                        sum(f["bytes"] for f in frames) // 1024**2,
                        "MiB",
                        flush=True,
                    )
            data = {
                "name": run,
                "tag": "OpenFOAM • 1 g/s • 25 m • binary16",
                "frames": frames,
            }
            out = dest / "sequence.json"
            if not out.exists() and not a.verify_only:
                temp = out.with_suffix(".tmp")
                temp.write_text(
                    json.dumps(data, ensure_ascii=False, allow_nan=False, indent=2)
                    + "\n"
                )
                temp.replace(out)
            require(data == read(out), "Sequence identity")
            receipts[run] = dict(
                sha256=digest(out),
                size=sum(z["bytes"] for z in frames),
                frame_count=len(frames),
                maximum={k: max(z["precision"][k] for z in frames) for k in precision},
            )
    final = a.volumes / "receipt.json"
    if not final.exists() and not a.verify_only:
        final.write_text(json.dumps(receipts, indent=2, allow_nan=False) + "\n")
    require(receipts == read(final), "Final receipt")
    print(
        "Verified", sum(r["frame_count"] for r in receipts.values()), "VDBs", flush=True
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("mesh", "work", "volumes"):
        p.add_argument(key, type=Path)
    p.add_argument("--reserve", type=int, default=7600)
    p.add_argument("--verify-only", action="store_true")
    run(p.parse_args())
