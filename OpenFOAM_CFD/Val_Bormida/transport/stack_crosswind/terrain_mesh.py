"""Warp an OpenFOAM blockMesh to the Ferrania grade, keeping the 60 m lip horizontal."""

import argparse
import hashlib
import json
from pathlib import Path
import re

import numpy as np


AZIMUTH_DEGREES = 35.0
STACK_M = 60.0


def terrain_sample(terrain, x, y):
    """Project local downwind/left coordinates into the east/north DTM and bilinearly sample."""
    theta = np.deg2rad(AZIMUTH_DEGREES)
    east = x * np.sin(theta) - y * np.cos(theta)
    north = x * np.cos(theta) + y * np.sin(theta)
    xy = terrain["xy"]
    h = terrain["ground"]
    if min(east.min(), north.min()) < xy[0] or max(east.max(), north.max()) > xy[-1]:
        raise ValueError("Domain outside the supplied terrain")
    i = np.clip(np.searchsorted(xy, east) - 1, 0, len(xy) - 2)
    j = np.clip(np.searchsorted(xy, north) - 1, 0, len(xy) - 2)
    a = (east - xy[i]) / (xy[i + 1] - xy[i])
    b = (north - xy[j]) / (xy[j + 1] - xy[j])
    return (
        (1 - a) * (1 - b) * h[j, i]
        + a * (1 - b) * h[j, i + 1]
        + (1 - a) * b * h[j + 1, i]
        + a * b * h[j + 1, i + 1]
    )


def mesh_points(path):
    s = path.read_text()
    m = re.search(r"\n(\d+)\s*\(\n((?:\([^\n]+\)\n)+)\)", s)
    if not m:
        raise ValueError("Expected ASCII native vertices from blockMesh")
    pts = np.fromstring(
        m.group(2).replace("(", " ").replace(")", " "), sep=" "
    ).reshape(-1, 3)
    assert len(pts) == int(m.group(1))
    return s, m, pts


def warp(case, terrain_path):
    p = case / "constant/polyMesh/points"
    meta = case / "terrain-warp.json"
    if meta.exists():
        raise ValueError("Terrain already applied to this mesh")
    fingerprint = hashlib.sha256(terrain_path.read_bytes()).hexdigest()
    if (
        fingerprint
        != "211476deda0691cd05a978814e663a4f56ddacae16948ae21755a0ffc944859c"
    ):
        raise ValueError(
            "This georeferenced scenario requires the published Ferrania terrain derivative."
        )
    s, m, pts = mesh_points(p)
    with np.load(terrain_path) as t:
        h = terrain_sample(t, pts[:, 0], pts[:, 1])
    flat_z = pts[:, 2].copy()
    pts[:, 2] += h * np.maximum(0.0, 1 - flat_z / STACK_M)
    above = flat_z >= STACK_M
    assert np.array_equal(pts[above, 2], flat_z[above])
    ground = flat_z == 0.0
    body = "".join(f"({x:.11g} {y:.11g} {z:.11g})\n" for x, y, z in pts)
    p.write_text(s[: m.start(2)] + body + s[m.end(2) :])
    meta.write_text(
        json.dumps(
            {
                "terrain_npz_sha256": hashlib.sha256(
                    terrain_path.read_bytes()
                ).hexdigest(),
                "grid_downwind_azimuth_deg": AZIMUTH_DEGREES,
                "datum_m": 360.0,
                "horizontal_crs": "EPSG:3003",
                "origin_grid_east_north_m": [1445919.19189, 4912209.40548],
                "native_source_spacing_m": 5,
                "display_grade_spacing_m": 10,
                "includes_illustrative_flat_pad_and_12m_transition": True,
                "ground_vertex_min_max_m_relative_pad": [
                    float(h[ground].min()),
                    float(h[ground].max()),
                ],
                "ground_nodes": int(ground.sum()),
                "unchanged_nodes_at_and_above_lip": int(above.sum()),
                "input_flat_points_sha256": hashlib.sha256(s.encode()).hexdigest(),
                "warped_points_sha256": hashlib.sha256(p.read_bytes()).hexdigest(),
            },
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case", type=Path)
    p.add_argument("terrain", type=Path)
    a = p.parse_args()
    warp(a.case, a.terrain)
