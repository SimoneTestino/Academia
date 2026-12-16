"""Remap evolving terrain columns onto fixed-height Blender/OpenVDB voxels.

The density grid is a concentration divided by a fixed concentration. It is
linear, signed and recoverable. Only the shader applies a nonlinear display
curve. The quantitative methods use the native 3D fields.
"""

import argparse
import hashlib
import json
from pathlib import Path
import numpy as np


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_text())


def transfer(matrix, edges, dz):
    """Finite-volume vertical overlap in metres. Endpoints are physical heights."""
    nz = int(np.ceil(edges.max() / dz))
    result = np.zeros((*matrix.shape[:2], nz), dtype=np.float32)
    rows = edges.reshape(-1, edges.shape[-1])
    phi = matrix.astype(float).reshape(-1, matrix.shape[-1])
    col = np.arange(len(rows))
    total = np.zeros(len(rows), float)
    k = np.zeros(len(rows), np.intp)
    integrated = np.c_[
        np.zeros(len(rows)), np.cumsum(np.diff(rows, axis=1) * phi, axis=1)
    ]
    flat = result.reshape(len(rows), nz)
    for i in range(nz):
        height = (i + 1) * dz
        changed = rows[col, k + 1] <= height
        while changed.any():
            update = changed & (k < phi.shape[1] - 1)
            if not update.any():
                break
            k[update] += 1
            changed = rows[col, k + 1] <= height
        partial = np.maximum(0.0, np.minimum(height, rows[col, k + 1]) - rows[col, k])
        cur = integrated[col, k] + partial * phi[col, k]
        flat[:, i] = (cur - total) / dz
        total = cur
    # Compare each column rather than just compensating biases in domain totals.
    ref = integrated[:, -1]
    eps = float(np.abs(flat.astype(float).sum(axis=1) * dz - ref).sum() / ref.sum())
    if not 0 <= eps < 2.0e-6:
        raise ValueError(f"Remap changed columns {eps}")
    return result.transpose(1, 0, 2).copy(), eps


def write(target, phi, meta, dz):
    import openvdb as vdb

    affine = [
        [1, 0, 0, 0],
        [0, 1, 0, 0],
        [0, 0, dz * 0.001, 0],
        [-64.5, -54.5, dz * 0.0005, 1],
    ]

    def check(file):
        grid = vdb.read(str(file), "density")
        if (
            grid["source_sha256"] != meta["source_sha256"]
            or grid["utc_end"] != meta["utc_end"]
        ):
            raise ValueError(f"Unexpected input {file}")
        np.testing.assert_allclose(
            grid.transform.indexToWorld((0, 0, 0)), affine[-1][:3]
        )
        np.testing.assert_allclose(
            grid.transform.indexToWorld((120, 129, 1)), (55.5, 74.5, dz * 0.0015)
        )
        values = np.empty_like(phi)
        grid.copyToArray(values)
        np.testing.assert_array_equal(values, phi)

    if not target.is_file():
        temp = target.with_suffix(".writing.vdb")
        grid = vdb.FloatGrid()
        grid.name = "density"
        grid.gridClass = vdb.GridClass.FOG_VOLUME
        grid.transform = vdb.createLinearTransform(affine)
        for k, v in meta.items():
            grid[k] = v
        grid.copyFromArray(phi)
        vdb.write(str(temp), grids=[grid])
        check(temp)
        temp.replace(target)
    else:
        check(target)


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
    if z.min() < 0 or t.min() <= 0:
        raise ValueError("Invalid remap layer")
    for day in a.days:
        for site in a.sites:
            ident = f"{day}-{site}-{a.variant}-60"
            record = read(a.data / "runs" / (ident + ".json"))
            if record["id"] != ident or len(record["hours"]) != 12:
                raise ValueError("Unexpected integration")
            stats = []
            dest = a.volumes / ident
            dest.mkdir(exist_ok=True, parents=True)
            for i, h in enumerate(record["hours"], 1):
                key = h["utc"][8:13].replace("T", "-")
                path = a.work / ident / (key + ".npz")
                if digest(path) != h["output_sha256"]:
                    raise ValueError("Field provenance mismatch")
                with np.load(path) as raw:
                    phi = raw["volume"]
                    native = raw["end"].astype(float)
                col = (phi.astype(float) * t).sum(axis=-1) * 1.0e6
                if np.abs(col - native).sum() / native.sum() >= 1.0e-6:
                    raise ValueError("Reference field mismatch")
                result, err = transfer(phi, edges, a.dz)
                scale = 1.0e-7
                result /= scale
                inventory = result.sum(dtype=float) * scale * a.dz * 1.0e6
                closure = float(abs(inventory / h["budget"]["final_s"] - 1))
                if closure > 1.0e-6:
                    raise ValueError("Inventory mismatch")
                file = dest / f"volume_{i:04d}.vdb"
                end = h["utc"][:11] + f"{int(h['utc'][11:13]) + 1:02d}:00:00Z"
                meta = dict(
                    utc_end=end,
                    source_sha256=h["output_sha256"],
                    interval_index=i,
                    unit="s/m3 per density unit",
                    C_over_Q_per_density=scale,
                    carrier_sha256=h["phi_sha256"],
                    vertical_bin_m=float(a.dz),
                )
                write(file, result, meta, a.dz)
                stats.append(
                    dict(
                        **meta,
                        name=file.name,
                        sha256=digest(file),
                        column_l1=err,
                        inventory_error=closure,
                        stock_s=float(inventory),
                        size=file.stat().st_size,
                    )
                )
                print(ident, i, file.stat().st_size, err, closure, flush=True)
                if i >= a.frames:
                    break
            if len(stats) == 12:
                (dest / "sequence.json").write_text(
                    json.dumps(
                        dict(id=ident, mesh_sha256=digest(a.mesh), frames=stats),
                        ensure_ascii=False,
                        allow_nan=False,
                        indent=2,
                    )
                    + "\n"
                )


if __name__ == "__main__":
    import sys

    p = argparse.ArgumentParser(description=__doc__)
    for k in ("mesh", "data", "work", "volumes"):
        p.add_argument(k, type=Path)
    p.add_argument("--variant", default="tag")
    p.add_argument("--days", type=int, nargs="+", default=[5, 8], choices=[5, 8])
    p.add_argument(
        "--sites",
        nargs="+",
        default=["ferrania", "cengio"],
        choices=["ferrania", "cengio"],
    )
    p.add_argument("--frames", type=int, default=12)
    p.add_argument("--dz", type=float, default=25.0)
    run(
        p.parse_args(sys.argv[sys.argv.index("--") + 1 :] if "--" in sys.argv else None)
    )
