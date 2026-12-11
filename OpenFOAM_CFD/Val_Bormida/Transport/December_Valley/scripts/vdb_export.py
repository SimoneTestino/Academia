"""Export a georeferenced OpenVDB concentration grid and a display-only density grid."""

import argparse
import sys
import json
from pathlib import Path

import numpy as np
import openvdb as vdb

sys.path.insert(0, str(Path(__file__).resolve().parent))
from diagnostics import field, native_centres
from prepare import digest
from view_payload import points


def export_volume(root, key, destination):
    run = root / "runs" / key
    qa = json.loads((root / "results" / (key + ".json")).read_text())
    step = qa["snapshots"][-1]
    tracer = run / str(int(step["time_label"])) / "T"
    assert digest(tracer) == step["field_sha256"]
    c = native_centres(run / "0/C", qa["cells"])
    i, j = np.floor(c[:, :2] / 500).astype(int).T
    order = np.lexsort((c[:, 2], i, j)).reshape(60, 60, 13)
    values = field(tracer.read_text(), "internalField", qa["cells"])[order]
    v = field((run / "0/V").read_text(), "internalField", qa["cells"])[order]
    nodes = points(run / "constant/polyMesh/points")[:, :, 0]
    bottom = (nodes[1:, 1:] + nodes[1:, :-1] + nodes[:-1, 1:] + nodes[:-1, :-1]) / 4
    edges = np.concatenate(
        (bottom[:, :, None], bottom[:, :, None] + np.cumsum(v / 250000, axis=2)), axis=2
    )
    base = int(np.floor(edges.min() / 20)) * 20
    levels = int(np.ceil((edges.max() - base) / 20))
    grid = np.zeros((60, 60, levels), np.float32)
    for k in range(levels):
        lo = base + 20 * k
        overlap = np.maximum(
            0, np.minimum(edges[:, :, 1:], lo + 20) - np.maximum(edges[:, :, :-1], lo)
        )
        grid[:, :, k] = (values * overlap).sum(axis=2).T / 20
    total = step["inventory_source_time_units"]
    remapped = float(grid.sum(dtype=np.float64)) * 5e6
    assert abs(remapped / total - 1) < 1e-6
    physical = vdb.FloatGrid()
    physical.name = "C_over_Q_s_m3"
    optical = vdb.FloatGrid()
    optical.name = "density"
    matrix = [
        [0.5, 0, 0, 0],
        [0, 0.5, 0, 0],
        [0, 0, 0.02, 0],
        [-19.75, -3.75, (base + 10) / 1000, 1],
    ]
    for g, a in [
        (physical, grid),
        (optical, np.minimum(np.sqrt(np.maximum(grid, 0) / 1e-7) * 0.30, 2.0)),
    ]:
        g.gridClass = vdb.GridClass.FOG_VOLUME
        g.transform = vdb.createLinearTransform(matrix)
        g.copyFromArray(np.ascontiguousarray(a))
    path = destination / (key + ".vdb")
    path.parent.mkdir(parents=True, exist_ok=True)
    vdb.write(str(path), grids=[physical, optical])
    done = vdb.read(str(path), physical.name)
    restored = np.zeros_like(grid)
    done.copyToArray(restored)
    assert np.array_equal(grid, restored)
    return path, qa, base, abs(remapped / total - 1)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("case_root", type=Path)
    cli.add_argument(
        "key",
        choices=[f"{d}-{s}-thermal" for d in (5, 8) for s in ("ferrania", "cengio")]
        + ["8-matched", "8-reference"],
    )
    cli.add_argument("destination", type=Path)
    args = cli.parse_args(
        sys.argv[sys.argv.index("--") + 1 :] if "--" in sys.argv else None
    )
    path, qa, base, error = export_volume(args.case_root, args.key, args.destination)
    print(path, qa["interval_utc"], "inventory relative difference", error)
