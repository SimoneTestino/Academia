"""Audit the two native solutions and export cell-centred passive tracer for rendering."""

import argparse
import hashlib
import json
from pathlib import Path
import re

import numpy as np

from generate import AXES, COUNTS, GRADES, JET, PATCHES, WIDTH
from terrain_mesh import mesh_points


def foam_list(text):
    return np.fromstring(text.translate(str.maketrans({"(": " ", ")": " "})), sep=" ")


def internal_field(path, n_components=1):
    text = path.read_text()
    match = re.search(
        r"internalField\s+nonuniform\s+List<\w+>\s+(\d+)\s*\(\s*([\s\S]*?)\n\)\s*;",
        text,
    )
    if not match:
        raise ValueError(f"No native internal field list in {path}")
    values = foam_list(match.group(2)).reshape(int(match.group(1)), n_components)
    return values.squeeze() if n_components == 1 else values


def boundaries(path):
    body = path.read_text().split("boundaryField", maxsplit=1)[1]
    return {
        name: re.search(r"\b" + name + r"\s*\{([^}]*)\}", body).group(1)
        for name in PATCHES
    }


def patch_values(body, count):
    if match := re.search(r"\bvalue\s+uniform\s+([-\d.eE+]+)\s*;", body):
        return np.full(count, float(match.group(1)))
    match = re.search(
        r"\bvalue\s+nonuniform\s+List<scalar>\s+\d+\s*\(\s*([\s\S]*?)\n\)", body
    )
    if not match:
        raise ValueError("Missing patch values")
    values = foam_list(match.group(1))
    if values.size != count:
        raise ValueError("Patch length mismatch")
    return values


def edges(axis, resolution):
    blocks = []
    for lo, hi, n, g in zip(
        AXES[axis][:-1],
        AXES[axis][1:],
        COUNTS[resolution][axis],
        GRADES[axis],
        strict=True,
    ):
        widths = np.geomspace(1, g, n)
        blocks.extend(
            lo + (hi - lo) * np.r_[0.0, np.cumsum(widths[:-1])] / widths.sum()
        )
    return np.r_[blocks, AXES[axis][-1]]


def scalar_balance(case, step, native, coordinates):
    mesh = case / "constant/polyMesh"
    b = (mesh / "boundary").read_text()
    text = (mesh / "owner").read_text().split("// * *")[-1]
    match = re.search(r"\n\d+\s*\(\s*(\d[\s\d]*?)\s*\)", text)
    owners = np.fromstring(match.group(1), dtype=int, sep=" ")
    _, _, points = mesh_points(mesh / "points")
    face_data = (mesh / "faces").read_text()
    face_matches = re.search(r"\n\d+\s*\(\s*\n((?:4\([^\n]+\)\n)+)\)", face_data)
    if not face_matches:
        raise ValueError("Expected native quadrilateral faces")
    all_faces = np.fromstring(
        face_matches.group(1).replace("4(", " ").replace(")", " "), dtype=int, sep=" "
    ).reshape(-1, 4)
    if all_faces.shape[0] != owners.size:
        raise ValueError("Native owner and face lengths disagree")
    phi = boundaries(step / "phi")
    marker = boundaries(step / "marker")
    nut = boundaries(step / "nut")
    net, adv, diff, mouth, exit_max = {}, {}, {}, 0.0, 0.0
    normal_vectors = {}
    for patch in PATCHES:
        sec = re.search(r"\b" + patch + r"\s*\{([^}]*)\}", b).group(1)
        n = int(re.search(r"nFaces\s+(\d+)", sec).group(1))
        start = int(re.search(r"startFace\s+(\d+)", sec).group(1))
        cells = owners[start : start + n]
        vertices = points[all_faces[start : start + n]]
        # Area vectors of the two triangles making up each quadrilateral.
        area_a = (
            np.cross(vertices[:, 1] - vertices[:, 0], vertices[:, 2] - vertices[:, 0])
            / 2
        )
        area_b = (
            np.cross(vertices[:, 2] - vertices[:, 0], vertices[:, 3] - vertices[:, 0])
            / 2
        )
        vec = area_a + area_b
        area = np.linalg.norm(vec, axis=1)
        normal_vectors[patch] = vec.sum(axis=0).tolist()
        face_flux = patch_values(phi[patch], n)
        net[patch] = float(face_flux.sum())
        if patch not in {"inlet", "mouth", "outlet"}:
            adv[patch] = 0.0
            diff[patch] = 0.0
            assert np.max(abs(face_flux)) < 1e-14
            continue
        face_marker = patch_values(marker[patch], n)
        adv[patch] = float(face_marker @ face_flux)
        if patch == "outlet":
            # Outlet is outflow everywhere and has zero normal marker gradient.
            assert np.min(face_flux) > 0.0
            diff[patch] = 0.0
            exit_max = float(face_marker.max())
        else:
            diffusivity = 1.5e-5 + patch_values(nut[patch], n) / 0.7
            va, vb = np.linalg.norm(area_a, axis=1), np.linalg.norm(area_b, axis=1)
            fc = (
                (vertices[:, 0] + vertices[:, 1] + vertices[:, 2]) * va[:, None]
                + (vertices[:, 0] + vertices[:, 2] + vertices[:, 3]) * vb[:, None]
            ) / (3 * (va + vb)[:, None])
            distance = np.sum((fc - coordinates[cells]) * vec, axis=1) / area
            assert np.min(distance) > 0.0
            direction = (0.0, 0.0, JET) if patch == "mouth" else (3.0, 0.0, 0.0)
            np.testing.assert_allclose(face_flux, vec @ direction, rtol=1e-6, atol=1e-7)
            diff[patch] = float(
                np.sum(area * diffusivity * (native[cells] - face_marker) / distance)
            )
            if patch == "mouth":
                mouth = -adv[patch] - diff[patch]
    return {
        "air_flux_m3_s_outward": net,
        "marker_advective_flux_m3_s_outward": adv,
        "marker_diffusive_flux_m3_s_outward": diff,
        "relative_marker_flux_imbalance": (sum(adv.values()) + sum(diff.values()))
        / mouth,
        "relative_air_flow_imbalance_to_mouth": sum(net.values()) / abs(net["mouth"]),
        "outlet_plane_max_marker": exit_max,
        "reference_exit_volume_flow_m3_s": JET * WIDTH**2,
        "native_boundary_area_vectors_m2": normal_vectors,
    }


def assess(case, resolution, out_npz=None):
    if "Mesh OK." not in (case / "mesh-check.log").read_text():
        raise ValueError("Mesh not verified")
    steps = sorted(
        (p for p in case.iterdir() if p.name.isdigit() and int(p.name) > 0),
        key=lambda p: int(p.name),
    )
    prev, step = steps[-2:]
    pos = internal_field(step / "C", 3)
    native = internal_field(step / "marker")
    previous = internal_field(prev / "marker")
    U = internal_field(step / "U", 3)
    xs, ys, zs = (edges(i, resolution) for i in range(3))
    xc, yc, zc = ((e[1:] + e[:-1]) / 2 for e in (xs, ys, zs))
    ix = np.searchsorted(xs, pos[:, 0], side="right") - 1
    iy = np.searchsorted(ys, pos[:, 1], side="right") - 1
    ordered = np.lexsort((pos[:, 2], iy, ix))
    columns = ix[ordered] * len(yc) + iy[ordered]
    starts = np.r_[0, np.flatnonzero(np.diff(columns)) + 1]
    iz = np.empty(len(pos), dtype=int)
    for indices in np.split(ordered, starts[1:]):
        if not len(indices):
            raise ValueError("Empty column")
        # Full vertical columns except for the blocked stack below the outlet.
        iz[indices] = np.arange(len(zc) - len(indices), len(zc))
    expected_solid = (
        (zc[:, None, None] < 60.0)
        & (abs(yc[None, :, None]) < WIDTH / 2)
        & (abs(xc[None, None, :]) < WIDTH / 2)
    )

    def grid(values):
        field = np.full((len(zc), len(yc), len(xc)), np.nan)
        field[iz, iy, ix] = values
        return field

    field = grid(native)
    np.testing.assert_array_equal(~np.isfinite(field), expected_solid)
    dx, dy, dz = (np.diff(e) for e in (xs, ys, zs))
    physical = (case / "terrain-warp.json").exists()
    if physical:
        # The cells at and above the mouth retain their Cartesian coordinates.
        mask = zc[iz] > 60.0
        for axis, centres, indices in zip(range(3), (xc, yc, zc), (ix, iy, iz)):
            np.testing.assert_allclose(
                centres[indices[mask]], pos[mask, axis], atol=2e-6, rtol=0.0
            )
        volume = internal_field(step / "V")
        assert np.min(volume) > 0.0
    else:
        for axis, centres, indices in zip(range(3), (xc, yc, zc), (ix, iy, iz)):
            np.testing.assert_allclose(
                centres[indices], pos[:, axis], atol=2e-6, rtol=0.0
            )
        volume = dx[ix] * dy[iy] * dz[iz]
    metrics = {}
    for target in (5, 20, 50, 100, 150, 200, 225):
        i = np.argmin(abs(xc - target))
        mask = ix == i
        weights = native[mask] * volume[mask] / dx[i]
        y, z = pos[mask, 1], pos[mask, 2]
        # Integrate the native tracer per lateral cell. Interpolation of within-cell
        # quantiles assumes its finite-volume mean throughout that cell.
        lateral_weight = np.bincount(iy[mask], weights=weights, minlength=len(yc))
        cumulative = np.r_[0.0, np.cumsum(np.maximum(0.0, lateral_weight))]
        q05, q95 = np.interp([0.05, 0.95], cumulative / cumulative[-1], ys)
        ymean = (weights * y).sum() / weights.sum()
        zmean = (weights * z).sum() / weights.sum()
        metrics[str(target)] = {
            "actual_x_m": float(xc[i]),
            "marker_peak": float(native[mask].max()),
            "centroid_z_m": float(zmean),
            "centroid_y_m": float(ymean),
            "central_90pc_tracer_width_m": float(q95 - q05),
            "central_90pc_y_limits_m": [float(q05), float(q95)],
            "sigma_y_m": float(
                np.sqrt((weights * (y - ymean) ** 2).sum() / weights.sum())
            ),
            "sigma_z_m": float(
                np.sqrt((weights * (z - zmean) ** 2).sum() / weights.sum())
            ),
        }
    balance = scalar_balance(case, step, native, pos)
    stats = {
        "field": "Steady cell-mean dimensionless C/C0 of isothermal passive tracer",
        "model": "OpenCFD OpenFOAM v2512, simpleFoam k-epsilon + scalarTransport",
        "case": "Ferrania DTM with illustrative pad" if physical else "flat reference",
        "height_datum": "metres above stack-base plane",
        "exit_speed_m_s": JET,
        "crosswind_m_s": 3.0,
        "mouth_width_m": WIDTH,
        "mouth_height_m": 60.0,
        "turbulent_schmidt": 0.7,
        "cells": len(native),
        "iterations": int(step.name),
        "previous_iteration": int(prev.name),
        "mouth_cells_each_side": COUNTS[resolution][0][1],
        "relative_late_volume_weighted_L1_change": float(
            np.sum(volume * abs(native - previous)) / np.sum(volume * abs(native))
        ),
        "min_marker": float(native.min()),
        "max_marker": float(native.max()),
        "max_ground_adjacent_marker": float(np.nanmax(field[0])),
        "max_lid_adjacent_marker": float(np.nanmax(field[-1])),
        "max_side_adjacent_marker": float(np.nanmax(field[:, [0, -1], :])),
        "transverse_sections": metrics,
        **balance,
    }
    if not (
        np.isfinite(native).all()
        and stats["min_marker"] >= -1e-6
        and stats["max_marker"] <= 1 + 1e-6
        and stats["relative_late_volume_weighted_L1_change"] < 0.01
        and abs(balance["relative_marker_flux_imbalance"]) < 0.002
        and abs(balance["relative_air_flow_imbalance_to_mouth"]) < 0.005
        and abs(balance["air_flux_m3_s_outward"]["mouth"] + JET * WIDTH**2) < 1e-4
        and metrics["150"]["sigma_y_m"] > metrics["20"]["sigma_y_m"]
        and metrics["150"]["marker_peak"] < metrics["20"]["marker_peak"]
        and metrics["20"]["centroid_z_m"] > 60
        and np.median(U[:, 0]) > 0
    ):
        raise ValueError(f"Native physical checks failed: {stats}")
    if out_npz:
        np.savez_compressed(
            out_npz,
            x_m=xc,
            y_m=yc,
            z_m=zc,
            x_edges_m=xs,
            y_edges_m=ys,
            z_edges_m=zs,
            C=field.astype("float32"),
            solid=expected_solid,
            **(
                {
                    k: grid(pos[:, axis]).astype("float32")
                    for axis, k in enumerate(
                        ("x_physical_m", "y_physical_m", "z_physical_m")
                    )
                }
                if physical
                else {}
            ),
        )
        stats["npz_sha256"] = hashlib.sha256(out_npz.read_bytes()).hexdigest()
    if physical:
        stats["terrain"] = json.loads((case / "terrain-warp.json").read_text())
    stats["native_marker_sha256"] = hashlib.sha256(
        (step / "marker").read_bytes()
    ).hexdigest()
    return stats


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("coarse", type=Path)
    p.add_argument("base", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    args.output.mkdir(exist_ok=True, parents=True)
    stats = {
        key: assess(
            getattr(args, key),
            key,
            args.output / "field.npz" if key == "base" else None,
        )
        for key in ("coarse", "base")
    }
    (args.output / "checks.json").write_text(
        json.dumps(stats, indent=2, allow_nan=False) + "\n"
    )
