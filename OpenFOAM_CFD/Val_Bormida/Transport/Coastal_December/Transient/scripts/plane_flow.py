"""Reconstruct shared physical layer faces before comparing thermal plume cross sections."""

import argparse
import json
import hashlib
from pathlib import Path
import numpy as np

# Every limit is a real horizontal block face in both industrial-case grids.
EDGES = (0, 24, 48, 60, 78, 130, 300, 800)
HERE = Path(__file__).resolve().parents[1]


def plane(p):
    z = np.array(p["height_m"])
    f = np.array(p["flux_fraction"])
    # The sampling plane consists of successive rectangular faces. Their
    # reported heights are corners averaged and rounded to 1 micrometre.
    edges = [0.0]
    for x in z:
        edges.append(2 * x - edges[-1])
    indices = [np.argmin(abs(np.asarray(edges) - val)) for val in EDGES]
    np.testing.assert_allclose(np.asarray(edges)[indices], EDGES, atol=0.0002, rtol=0.0)
    assert indices[-1] == len(z) and np.all(np.diff(edges) > 0)
    assert (
        p["plane_m"] == 150
        and p["mouth_kg_s"] > 0
        and p["signed_reverse_flux_fraction"] < 1.0e-8
    )
    assert len(z) == len(f) and np.all(f >= -1.0e-14)
    np.testing.assert_allclose(
        [f.sum(), f @ z], [1.0, p["mean_agl_m"]], rtol=0.0, atol=1.0e-9
    )
    net = p["plane_kg_s"] / p["mouth_kg_s"]
    assert abs(net - 1.0) < 1.0e-5
    totals = [float(f[a:b].sum()) for a, b in zip(indices[:-1], indices[1:])]
    below = float(f[z < 60].sum())
    assert abs(below - sum(totals[:3])) < 1.0e-10
    return dict(
        mean_m=float(f @ z),
        below_lip=below,
        below_24=totals[0],
        band_fraction=totals,
        flux_relative_to_mouth=net,
    )


def extract(data):
    table = {}
    hardware = None
    for v in (3, 6):
        for grid in ("fine", "coarse"):
            name = f"{grid}-800-{v}-damped"
            b = (data / "nearfield" / (name + ".json")).read_bytes()
            r = json.loads(b)
            geom = r["geometry"].copy()
            assert r["passed"] and geom.pop("wind_m_s") == v and geom["height_m"] == 60
            if hardware is None:
                hardware = geom
            assert geom == hardware
            row = r["records"][-1]
            assert all(row["checks"].values())
            info = plane(row["plane"])
            prev = plane(r["records"][-2]["plane"])
            table[f"{v}-{grid}"] = dict(
                **info,
                mesh=r["mesh"],
                cells=r["cells"],
                iteration=row["iteration"],
                input_sha256=hashlib.sha256(b).hexdigest(),
                previous=prev,
                below_change=info["below_lip"] - prev["below_lip"],
            )
    changes = {}
    for grid in ("fine", "coarse"):
        slow, fast = table[f"3-{grid}"], table[f"6-{grid}"]
        assert slow["mesh"] == fast["mesh"]
        changes[grid] = dict(
            height_drop_m=slow["mean_m"] - fast["mean_m"],
            below_increase_pp=100 * (fast["below_lip"] - slow["below_lip"]),
        )
    return dict(
        band_edges_m=list(EDGES),
        distance_m=150,
        stack_m=60,
        ambient_C=10,
        outlet_C=140,
        definition="Net forward mass flow of passive tracer below a given elevation, divided by total through a vertical plane. No deposition or air-quality inference.",
        fields=table,
        differences=changes,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=HERE / "data")
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    if not __debug__:
        raise RuntimeError("Run with checks enabled")
    data = extract(a.data)
    dest = a.data / "plane-flow.json"
    if a.write:
        dest.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    assert json.loads(dest.read_bytes()) == data
    for k, item in data["fields"].items():
        print(
            k,
            round(item["mean_m"], 3),
            round(item["below_lip"] * 100, 4),
            round(100 * item["below_change"], 5),
        )
