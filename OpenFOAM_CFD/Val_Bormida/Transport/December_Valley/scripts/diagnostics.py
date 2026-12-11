"""Whole-domain conservation diagnostics for an incompressible passive scalar (OpenFOAM ASCII)."""

import argparse
import hashlib
import json
from pathlib import Path
import re

import numpy as np


def field(text, key, size):
    """Read an OpenFOAM scalar field, expanding uniform entries only to the known size."""
    if not re.search(r"\bformat\s+ascii\s*;", text) and key == "internalField":
        raise ValueError("An ASCII field file is required")
    pattern = (
        r"\b"
        + key
        + r"\s+(?:uniform\s+([^;]+)|nonuniform\s+List<scalar>\s+(\d+)\s*\(([^()]*)\))\s*;"
    )
    m = re.search(pattern, text)
    if m is None:
        raise ValueError(f"Missing scalar field {key}")
    if m[1] is not None:
        values = np.full(size, float(m[1]))
    else:
        values = np.fromstring(m[3], sep=" ")
        if int(m[2]) != size or values.size != size:
            raise ValueError(f"Wrong number of entries for {key}")
    if not np.all(np.isfinite(values)):
        raise ValueError("Nonfinite field entry")
    return values


def patches(text):
    return {name: body for name, body in re.findall(r"\b([\w-]+)\s*\{([^{}]*)\}", text)}


def boundary_flux(phi_text, tracer_text, counts, owner_values=None):
    p = patches(phi_text.split("boundaryField", 1)[1])
    q = patches(tracer_text.split("boundaryField", 1)[1])
    if set(p) != set(counts) or set(q) != set(counts):
        raise ValueError("Boundary patch set mismatch")
    adv = 0.0
    inflow = 0.0
    outflow = 0.0
    for name, count in counts.items():
        flux = field(p[name], "value", count)
        inflow -= float(np.minimum(flux, 0).sum())
        outflow += float(np.maximum(flux, 0).sum())
        if not np.any(flux):
            continue
        if re.search(r"\bvalue\s+(uniform|nonuniform)\b", q[name]):
            concentration = field(q[name], "value", count)
        elif owner_values is not None and re.search(
            r"\btype\s+zeroGradient\s*;", q[name]
        ):
            concentration = owner_values[name]
        else:
            raise ValueError(f"No supported face value on {name}")
        adv += float(np.dot(flux, concentration))
    return {
        "fluid_inflow_m3_s": inflow,
        "fluid_outflow_m3_s": outflow,
        "fluid_relative_net_outflow": (outflow - inflow) / inflow if inflow else None,
        "scalar_net_outward_advection_source_units": adv,
    }


def signature(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def native_centres(path, count):
    text = path.read_text()
    m = re.search(
        r"internalField\s+nonuniform\s+List<vector>\s+(\d+)\s*\(\s*((?:\([^()]+\)\s*)+)\)\s*;",
        text,
    )
    if not m or int(m[1]) != count:
        raise ValueError("Invalid centre field")
    arr = np.fromstring(m[2].replace("(", " ").replace(")", " "), sep=" ").reshape(
        count, 3
    )
    if not np.isfinite(arr).all():
        raise ValueError("Nonfinite cell centre")
    return arr


def raster(centres, volumes, values, n=60, layers=13, edge_m=500.0, ny=None):
    ny = n if ny is None else ny
    # The native mesh origin is local; recover horizontal cells from centre coordinates.
    xy = np.floor(centres[:, :2] / edge_m).astype(int)
    if xy.min() < 0 or xy[:,0].max() >= n or xy[:,1].max() >= ny:
        raise ValueError("Cell outside local mesh coordinates")
    index = xy[:, 1] * n + xy[:, 0]
    if not np.all(np.bincount(index, minlength=n * ny) == layers):
        raise ValueError("Missing or repeated vertical layer")
    inventory = np.bincount(index, weights=volumes * values, minlength=n * ny)
    columns = inventory / edge_m**2
    total = float(np.dot(values, volumes))
    if not np.isclose(columns.sum() * edge_m**2, total, atol=1e-12, rtol=3e-13):
        raise ValueError("Column integral differs from native volume integral")
    return columns


def radial_inventory(centres, origin, volumes, q, bounds=(0, 1000, 5000, 10000, float("inf"))):
    # Distances in every variant are measured from the same reference stack.
    origin = np.asarray(origin, dtype=float)
    if origin.shape != (2,) or not np.isfinite(origin).all():
        raise ValueError("Invalid stack coordinates")
    distance = np.hypot(*(centres[:, :2] - origin).T)
    total = float(np.dot(q, volumes))
    if total <= 0:
        raise ValueError("Empty final scalar field")
    bins = []
    for lo, hi in zip(bounds, bounds[1:]):
        keep = (lo <= distance) & (distance < hi)
        value = float(np.dot(q[keep], volumes[keep]))
        bins.append(
            {
                "from_m": lo,
                "to_m_exclusive": hi if np.isfinite(hi) else None,
                "fraction_of_domain_inventory": value / total,
            }
        )
    if not np.isclose(
        sum(row["fraction_of_domain_inventory"] for row in bins), 1.0, rtol=2e-14
    ):
        raise ValueError("Incomplete radial support")
    return bins


def face_totals(path, counts):
    text = path.read_text()
    if not re.search(r"dimensions\s+\[0 0 0 0 0 0 0\]", text):
        raise ValueError("Expected normalised tracer flux")
    boundary = patches(text.split("boundaryField", 1)[1])
    if set(boundary) != set(counts):
        raise ValueError("Wrong tracerFlux patch set")
    return {k: float(field(boundary[k], "value", n).sum()) for k, n in counts.items()}


def inspect(case, rate, count):
    if not np.isfinite(rate) or rate <= 0 or count < 1:
        raise ValueError("Expected positive source normalisation and cell count")
    bp = case / "constant/polyMesh/boundary"
    counts = {
        n: int(m[1])
        for n, b in patches(bp.read_text()).items()
        if (m := re.search(r"\bnFaces\s+(\d+)\s*;", b))
    }
    if not counts:
        raise ValueError("Empty boundary definition")
    owner_text = (bp.parent / "owner").read_text()
    m = re.search(r"\n\s*(\d+)\s*\(\s*([0-9\s]+)\s*\)", owner_text)
    if not m:
        raise ValueError("Missing ASCII face-owner list")
    owner = np.fromstring(m[2], sep=" ", dtype=np.int64)
    if len(owner) != int(m[1]) or owner.min() < 0 or owner.max() >= count:
        raise ValueError("Invalid owner addressing")
    parts = patches(bp.read_text())
    owner_patches = {}
    for name, length in counts.items():
        first = int(re.search(r"\bstartFace\s+(\d+)\s*;", parts[name])[1])
        owner_patches[name] = owner[first : first + length]
        if len(owner_patches[name]) != length:
            raise ValueError("Incomplete face-owner range")
    phi = (case / "0/phi").read_text()
    if not re.search(r"dimensions\s+\[0 3 -1 0 0 0 0\]", phi):
        raise ValueError("Expected incompressible volumetric face flux")
    volumes = field((case / "0/V").read_text(), "internalField", count)
    if volumes.min() <= 0:
        raise ValueError("Nonpositive cell volume")
    times = sorted(
        (float(p.name), p)
        for p in case.iterdir()
        if p.is_dir() and re.fullmatch(r"\d+(?:\.\d+)?", p.name) and (p / "T").exists()
    )
    if not times or times[-1][0] <= 0:
        raise ValueError("No solved field")
    centres = native_centres(case / "0/C", count)
    source = field((case / "0/source").read_text(), "internalField", count)
    net_source = float(np.dot(source, volumes))
    if not np.isclose(net_source, rate, rtol=2e-6) or np.any(source < 0):
        raise ValueError("Normalisation disagrees with source integral")
    if not re.search(
        r"ddtSchemes\s*\{\s*default\s+steadyState\s*;",
        (case / "system/fvSchemes").read_text(),
    ):
        raise ValueError("This diagnostic requires the steady-state discretisation")
    rows = []
    previous_field = None
    for t, p in times:
        file = p / "T"
        text = file.read_text()
        if not re.search(r"dimensions\s+\[0 -3 1 0 0 0 0\]", text):
            raise ValueError("Expected T in s/m³")
        q = field(text, "internalField", count)
        inventory = float(np.dot(q, volumes))
        row = {
            "time_label": t,
            "inventory_source_time_units": inventory,
            "min_field": float(q.min()),
            "max_field": float(q.max()),
            "negative_cells": int((q < 0).sum()),
            "absolute_negative_inventory_source_time_units": float(
                -np.dot(np.minimum(q, 0), volumes)
            ),
            "field_sha256": signature(file),
        }
        if t > 0:
            patches_net = face_totals(p / "tracerFlux", counts)
            exported = sum(patches_net.values())
            row.update(
                {
                    "net_tracer_flux_per_patch": patches_net,
                    "net_tracer_flux": exported,
                    "steady_relative_global_imbalance": abs(net_source - exported)
                    / abs(net_source),
                }
            )
            row.update(
                boundary_flux(
                    phi,
                    text,
                    counts,
                    {k: q[indices] for k, indices in owner_patches.items()},
                )
            )
        if previous_field is not None and t > 0:
            row["relative_L1_change_since_previous_write"] = (
                float(
                    np.dot(np.abs(q - previous_field), volumes)
                    / np.dot(np.abs(q), volumes)
                )
                if inventory
                else None
            )
        previous_field = q
        rows.append(row)
    meta = json.loads((case / "input.json").read_text())
    nx,ny,nz=meta["grid"]
    edge=meta["cell_m"]
    if meta["iteration_indices"] != [int(t) for t,_ in times if t>0] or nx*ny*nz!=count:
        raise ValueError("Incomplete planned writes or unexpected mesh")
    if meta["normalised_source"] != rate:
        raise ValueError("Manifest rate mismatch")
    for k in ("C", "phi", "nut", "U"):
        if signature(case / "0" / k) != meta["field_sha256"][k]:
            raise ValueError(f"Native wind input hash mismatch: {k}")
    columns = raster(centres, volumes, previous_field,n=nx,ny=ny,layers=nz,edge_m=edge)
    report = {
        "case_id": meta["case_id"],
        "site": meta["site"],
        "interval_utc": meta["interval_utc"],
        "schmidt": meta["schmidt"],
        "release_height_agl_m": meta["release_agl_m"],
        "native_wind_sha256": meta["field_sha256"]["U"],
        "model_crs": "EPSG:32632",
        "bounds_m": meta["bounds_m"],
        "cells": count,
        "domain_volume_m3": float(volumes.sum()),
        "volume_range_m3": [float(volumes.min()), float(volumes.max())],
        "source_normalisation": rate,
        "integrated_native_source": net_source,
        "radial_inventory": radial_inventory(
            centres,
            np.asarray(meta["source_xy_m"]) - meta["bounds_m"][:2],
            volumes,
            previous_field,
            bounds=tuple(meta.get("radial_edges_m",[0,1000,5000,10000]))+(float("inf"),),
        ),
        "radial_origin": "reference stack position in all variants",
        "source_xy_m": meta["source_xy_m"],
        "injection_xy_m": meta.get("injection_xy_m", meta["source_xy_m"]),
        "heat_transfer": meta.get("heat_transfer"),
        "columns_info": {
            "units": "s/m²",
            "cell_m": edge,
            "rows": ny,
            "cols": nx,
            "order": "y ascending south to north, then x ascending west to east",
            "meaning": f"column inventory divided by horizontal footprint of {edge**2:g} m²",
        },
        "columns": [float(format(v, ".10g")) for v in columns],
        "snapshots": rows,
        "scope": "Steady normalised passive-scalar inventory over the full domain. tracerFlux is the discrete signed advection-plus-diffusion flux written by the solver. Iteration labels have no physical duration. The horizontal column integral uses all 13 terrain-following layers; it is not a ground-level concentration.",
    }
    return report


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("case", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--cells", type=int, required=True)
    cli.add_argument("--rate", type=float, required=True)
    opt = cli.parse_args()
    opt.output.write_text(
        json.dumps(inspect(opt.case, opt.rate, opt.cells), indent=2, allow_nan=False)
        + "\n"
    )
