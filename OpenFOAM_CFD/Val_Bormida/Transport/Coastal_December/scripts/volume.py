"""Conservatively transfer a solved coastal tracer field to a Blender OpenVDB."""

import json
from pathlib import Path
import numpy as np
import openvdb as vdb


def export_volume(results, key, destination):
    qa = json.loads((results / (key + ".json")).read_text())
    with np.load(results / "mesh.npz") as mesh, np.load(
        results / (key + ".npz")
    ) as field:
        g = mesh["ground_m"]
        bottom = (g[:-1, :-1] + g[1:, :-1] + g[:-1, 1:] + g[1:, 1:]) * 0.25
        thick = (
            mesh["thickness_m"] if "thickness_m" in mesh else mesh["volume_m3"] / 1e6
        )
        scalar = field["scalar"]
    native = np.asarray(qa["columns"]).reshape(bottom.shape)
    column = (scalar.astype(float) * thick).sum(axis=2)
    if np.abs(native - column).sum() / native.sum() > 1e-6:
        raise ValueError("Reconstructed column differs from native volume integral")
    edges = bottom[:, :, None] + np.concatenate(
        (np.zeros((*bottom.shape, 1)), np.cumsum(thick, axis=2)), axis=2
    )
    dz = 25.0
    z0 = np.floor(edges.min() / dz) * dz
    nz = int(np.ceil((edges.max() - z0) / dz))
    result = np.empty((bottom.shape[1], bottom.shape[0], nz), dtype=np.float32)
    for k in range(nz):
        lo = z0 + k * dz
        overlap = np.maximum(
            0, np.minimum(edges[:, :, 1:], lo + dz) - np.maximum(edges[:, :, :-1], lo)
        )
        result[:, :, k] = (scalar * overlap).sum(axis=2).T / dz
    inventory = result.sum(dtype=float) * dz
    error = float(abs(inventory / native.sum() - 1))
    if error > 1e-6:
        raise ValueError(f"VDB mass mismatch {error}")
    west, south, _, _ = qa["bounds_m"]
    affine = [
        [1, 0, 0, 0],
        [0, 1, 0, 0],
        [0, 0, dz / 1000, 0],
        [
            (west + 500 - 445000) / 1000,
            (south + 500 - 4910000) / 1000,
            (z0 + dz / 2) / 1000,
            1,
        ],
    ]
    grids = []
    for name, value in [
        ("C_over_Q_s_m3", result),
        ("density", np.minimum(0.30 * np.sqrt(np.maximum(result, 0) / 1e-7), 2)),
    ]:
        grid = vdb.FloatGrid()
        grid.name = name
        grid.gridClass = vdb.GridClass.FOG_VOLUME
        grid.transform = vdb.createLinearTransform(affine)
        grid.copyFromArray(np.ascontiguousarray(value))
        grids.append(grid)
    destination.mkdir(parents=True, exist_ok=True)
    file = destination / (key + ".vdb")
    vdb.write(str(file), grids=grids)
    test = np.zeros_like(result)
    vdb.read(str(file), "C_over_Q_s_m3").copyToArray(test)
    if not np.array_equal(test, result):
        raise ValueError("Physical OpenVDB readback failed")
    return file, qa, error
