"""A matched pair of local gas volumes. Use only native faces for flux estimates.

Reconstruct a Cartesian display grid from non-uniform OpenFOAM cell centres
(horizontal triangles on each layer, then linear interpolation between heights).
Use the *same* extent, colour calibration and optical transfer for both winds.
Neither this grid nor the display encoding enters the tracer transport.
"""

import argparse
import base64
import hashlib
import json
import zlib
from pathlib import Path
import numpy as np
from scipy.spatial import Delaunay

LOW = (-16, -72, 0)
HIGH = (344, 72, 192)
NX, NY, NZ = np.subtract(HIGH, LOW).tolist()
STEP = 1
FLOOR = 1e-5
DT = 0.02
T0 = 283.15
Q = 130.0


def check(ok, why):
    if not ok:
        raise ValueError(why)


def digest(b):
    return hashlib.sha256(b).hexdigest()


def decode(code):
    f = np.expm1(code[..., 0].astype(float) / 255 * np.log1p(1 / FLOOR)) * FLOOR
    t = np.expm1(code[..., 1].astype(float) / 255 * np.log1p(Q / DT)) * DT
    return f, t


def projector(points):
    grid_y, grid_x = np.mgrid[LOW[1] : HIGH[1], LOW[0] : HIGH[0]]
    grid = np.stack((grid_x + 0.5, grid_y + 0.5), axis=-1).reshape(-1, 2)
    tri = Delaunay(points)
    cells = tri.find_simplex(grid)
    check(np.all(cells >= 0), "Plot outside native layers")
    tr = tri.transform[cells]
    bary = np.einsum("ijk,ik->ij", tr[:, :2, :], grid - tr[:, 2, :])
    weights = np.c_[bary, 1 - bary.sum(axis=1)]
    check(weights.min() > -1e-10, "Extrapolation across triangle")
    vertices = tri.simplices[cells]
    np.testing.assert_allclose(
        np.einsum("ij,ijk->ik", weights, points[vertices]), grid, rtol=0, atol=1.0e-6
    )
    return vertices, weights


def fields(data, speed, display=None):
    name = f"fine-800-{speed}-damped"
    ref = json.loads((data / "nearfield" / (name + ".json")).read_text())
    path = data / "fields" / (name + ".npz")
    check(
        ref["field_sha256"] == digest(path.read_bytes())
        and ref["passed"]
        and ref["speed_m_s"] == speed,
        "Use only accepted stack fields",
    )
    final = ref["records"][-1]
    check(
        all(final["checks"].values()) and final["plane"]["plane_m"] == 150,
        "Unverified handoff",
    )
    with np.load(path) as a:
        x = a["xyz"]
        f = a["fraction"]
        t = a["temperature_K"].astype(float) - T0
        check(
            len(x) == ref["cells"] and int(a["iteration"]) == final["iteration"],
            "Incorrect field",
        )
    check(
        f.min() > -2.0e-5 and f.max() <= 1.001 and t.max() <= Q + 0.2,
        "Unexpected extrema",
    )
    z, layer = np.unique(np.round(x[:, 2], 3), return_inverse=True)
    check(len(z) == 78, "Irregular layer count")
    grids = {}

    def horizontal(i):
        if i not in samples:
            mask = layer == i
            pts = x[mask, :2].astype(float)
            stamp = digest(pts.tobytes())
            if stamp not in grids:
                grids[stamp] = projector(pts)
            indices, weights = grids[stamp]
            samples[i] = np.einsum(
                "ij,ijk->ik", weights, np.c_[f[mask], t[mask]][indices]
            ).reshape(NY, NX, 2)
        return samples[i]

    samples = {}
    physical = np.zeros((NZ, NY, NX, 2), dtype=np.float32) if display else None
    code = np.zeros((NZ, NY, NX, 2), dtype=np.uint8)
    y0, x0 = np.mgrid[LOW[1] : HIGH[1], LOW[0] : HIGH[0]] + 0.5
    norm = np.zeros(2)
    lost = np.zeros(2)
    r = ref["geometry"]["radius_m"]
    for iz, h in enumerate(np.arange(NZ) + 0.5):
        hi = np.searchsorted(z, h)
        lo = max(0, hi - 1)
        w = 0.0 if hi == lo else (h - z[lo]) / (z[hi] - z[lo])
        field = (1 - w) * horizontal(lo) + w * horizontal(hi)
        if h < 60:
            field[np.hypot(x0, y0) <= r] = 0.0
        for key in list(samples):
            if key < lo:
                del samples[key]
        a = np.clip(field[..., 0], 0.0, 1.0)
        dt = np.clip(field[..., 1], 0.0, Q)
        # The thermal colour is defined only inside the visible tracer.
        if display:
            physical[iz, :, :, 0] = a
            physical[iz, :, :, 1] = np.where(a > 0, dt, 0.0)
        mask = a >= FLOOR
        code[iz, :, :, 0] = np.where(
            mask, np.rint(255 * np.log1p(a / FLOOR) / np.log1p(1 / FLOOR)), 0
        ).astype("u1")
        code[iz, :, :, 1] = np.where(
            mask, np.rint(255 * np.log1p(dt / DT) / np.log1p(Q / DT)), 0
        ).astype("u1")
        f2, t2 = decode(code[iz])
        norm += [a.sum(), (a * dt).sum()]
        lost += [np.abs(f2 - a).sum(), np.sum(a * abs(t2 - dt))]
    error = lost / norm
    check((error < 0.025).all(), "Visible transfer too coarse")
    if display:
        display.mkdir(exist_ok=True, parents=True)
        np.savez_compressed(
            display / f"{speed}.npz",
            fraction=physical[..., 0],
            excess=physical[..., 1],
            field_sha256=ref["field_sha256"],
            lower=LOW,
        )
    blob = code.tobytes()
    packed = zlib.compress(blob, 9)
    check(zlib.decompress(packed) == blob, "Compression check")
    proof = dict(
        speed=speed,
        source=ref["configuration"],
        native_field_sha256=ref["field_sha256"],
        mesh=ref["mesh"],
        cells=ref["cells"],
        iteration=final["iteration"],
        height_m=final["plane"]["mean_agl_m"],
        plane_m=150,
        native_min=float(f.min()),
        native_max=float(f.max()),
        visual_fraction_l1=error[0],
        visual_thermal_weighted_l1=error[1],
        voxel_sha256=digest(blob),
        bytes=len(packed),
    )
    return (
        dict(height_m=proof["height_m"], packed=base64.b64encode(packed).decode()),
        proof,
        ref["geometry"],
    )


def build(data, dest, display=None):
    record = {}
    packets = {}
    geom = None
    for v in (3, 6):
        part, proof, g = fields(data, v, display)
        check(g.pop("wind_m_s") == v, "Unexpected wind setting")
        check(geom is None or g == geom, "Geometry changed")
        print(
            v,
            proof["height_m"],
            proof["bytes"],
            proof["visual_fraction_l1"],
            flush=True,
        )
        geom = g
        packets[str(v)] = part
        record[str(v)] = proof
    check(record["3"]["mesh"] == record["6"]["mesh"], "Different grids")
    payload = dict(
        order="z,y,x",
        lower=LOW,
        upper=HIGH,
        metres=STEP,
        floor=FLOOR,
        tScale=DT,
        geometry=geom,
        wind=packets,
    )
    encoded = (
        json.dumps(payload, separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_bytes(encoded)
    (data / "stack-volume.json").write_text(
        json.dumps(
            dict(sha256=digest(encoded), volumes=record), indent=2, allow_nan=False
        )
        + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path)
    p.add_argument("dest", type=Path)
    p.add_argument(
        "--display",
        type=Path,
        help="Float32 channels for OpenVDB, before browser coding",
    )
    a = p.parse_args()
    build(a.data, a.dest, a.display)
