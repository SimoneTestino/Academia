"""Audit vertical wind, native layer flux and sensitivity to clean inflow at the open lid."""

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np
from regional_results import NX, NY, NZ, N, grid, modules, read
from scipy.spatial import Delaunay


def labels(path):
    match = re.search(r"\n\s*(\d+)\s*\(\s*([0-9\s]+)\s*\)", path.read_text())
    values = np.fromstring(match[2], sep=" ", dtype=np.int64)
    if len(values) != int(match[1]):
        raise ValueError(f"Invalid native face addressing at {path}")
    return values


def quantiles(values):
    return [float(v) for v in np.percentile(values, [0, 5, 50, 95, 100])]


VARIANTS = {"5": {"ferrania": (0,)}, "8": {"ferrania": (0, 1), "cengio": (0,)}}


def make_variant(work, day, site, fraction):
    base = work / f"tracer-{day}-{site}-wrf"
    case = work / f"lid-{fraction}-{day}-{site}-wrf"
    (case / "constant").mkdir(parents=True)
    (case / "constant/polyMesh").symlink_to(
        base / "constant/polyMesh", target_is_directory=True
    )
    (case / "0").symlink_to(base / "0", target_is_directory=True)
    shutil.copytree(base / "system", case / "system")
    shutil.copyfile(base / "input.json", case / "input.json")
    (case / "constant/transportProperties").write_text(
        (base / "constant/transportProperties").read_text()
        + f"lidDiffusivityFraction {fraction};\n"
    )
    env = os.environ.copy()
    if "WIND_FOAM_LIBRARY_PATH" in env:
        env["DYLD_LIBRARY_PATH"] = env["WIND_FOAM_LIBRARY_PATH"]
    with (case / "log.transport").open("w") as log:
        subprocess.run(
            ["valleyTransport", "-case", str(case)],
            check=True,
            env=env,
            stdout=log,
            stderr=subprocess.STDOUT,
        )


def direct_wind(native, heights, x, y):
    # Independently interpolate the original staggered vertical velocities at each
    # desired height first, then combine the three covering horizontal WRF vertices.
    points = np.column_stack([native[k].ravel() for k in ("x_m", "y_m")])
    tri = Delaunay(points)
    xx, yy = np.meshgrid(x, y)
    target = np.column_stack([xx.ravel(), yy.ravel()])
    simplex = tri.find_simplex(target)
    if np.any(simplex < 0):
        raise ValueError("Horizontal extrapolation required")
    vertices = tri.simplices[simplex]
    transform = tri.transform[simplex]
    first = np.einsum("ijk,ik->ij", transform[:, :2, :], target - transform[:, 2, :])
    weights = np.column_stack([first, 1 - first.sum(axis=1)])
    z = native["z_face"].reshape(-1, len(points)).T
    values = native["w_face"].reshape(-1, len(points)).T
    if np.any(np.diff(z, axis=1) <= 0):
        raise ValueError("Nonmonotonic WRF face heights")
    query = heights.ravel()
    if np.any(query[:, None] < z[vertices, 0]) or np.any(
        query[:, None] > z[vertices, -1]
    ):
        raise ValueError("Vertical extrapolation required")
    return np.sum(
        weights
        * np.array(
            [
                [np.interp(h, z[v], values[v]) for v in verts]
                for h, verts in zip(query, vertices)
            ]
        ),
        axis=1,
    ).reshape(heights.shape)


def vertical_wind(
    project, work, day, order, centres, top_owner, top_flux, ground, x, y
):
    from diagnostics import field, native_centres

    path = work / f"wrf-{day}"
    raw = native_centres(path / "0/Uwrf", N)[:, 2]
    corrected = native_centres(path / "0/U", N)[:, 2]
    native_file = project / f"Transport/Coastal_December/WRF/data/native-{day}.npz"
    highest_centres = order[:, :, -1]
    agl = centres[:, :, -1, 2] - ground
    with np.load(native_file) as native:
        original = direct_wind(native, agl, x, y)
        exact_lid = direct_wind(native, 4000.0 - ground, x, y)
    receipt = read(path / "input.json")
    info = read(project / f"Transport/Coastal_December/data/{day}-wrf-stations.json")
    np.testing.assert_allclose(
        raw[top_owner].sum() * 1e6,
        info["boundary_volume_flux_before_after_m3_s"]["top"][0],
        rtol=3e-9,
    )
    np.testing.assert_allclose(
        top_flux.sum(),
        info["boundary_volume_flux_before_after_m3_s"]["top"][1],
        rtol=3e-9,
    )
    eddy = field((work / f"wind-{day}/1300/nut").read_text(), "internalField", N)
    return {
        "native_crop_sha256": hashlib.sha256(native_file.read_bytes()).hexdigest(),
        "wrf_source": receipt["forcing"],
        "upper_cell_centre_agl_m": quantiles(agl),
        "upper_cell_centre_msl_m": quantiles(centres[:, :, -1, 2]),
        "native_w_interpolated_to_centre_m_s": quantiles(original),
        "native_w_interpolated_to_actual_lid_m_s": quantiles(exact_lid),
        "input_cell_w_m_s": quantiles(raw[highest_centres]),
        "projected_cell_w_m_s": quantiles(corrected[highest_centres]),
        "raw_vs_direct_native_w_rms_m_s": float(
            np.sqrt(np.mean((raw[highest_centres] - original) ** 2))
        ),
        "projected_lid_face_w_m_s": quantiles(top_flux / 1e6),
        "rms_change_lid_normal_flux_velocity_m_s": float(
            np.sqrt(np.mean((top_flux / 1e6 - raw[top_owner]) ** 2))
        ),
        "area_fraction_with_incoming_air": float(np.mean(top_flux < 0)),
        "top_net_air_flux_before_after_m3_s": info[
            "boundary_volume_flux_before_after_m3_s"
        ]["top"],
        "top_layer_RANS_nut_m2_s": quantiles(eddy[highest_centres]),
        "top_layer_DT_m2_s": quantiles(1.5e-5 + eddy[highest_centres] / 0.7),
    }


def layer_flux(case, boundary, owner, neighbour, indices, layer, area):
    from diagnostics import field, patches

    meta = read(case / "input.json")
    time = str(meta["iteration_indices"][-1])
    phi = (case / "0/phi").read_text()
    tracer = (case / time / "T").read_text()
    flux = (case / time / "tracerFlux").read_text()
    air = field(phi, "internalField", len(neighbour))[indices]
    total = field(flux, "internalField", len(neighbour))[indices]
    c = field(tracer, "internalField", N)
    upwind = air * np.where(air >= 0, c[owner[indices]], c[neighbour[indices]])
    kl, kr = layer[owner[indices]], layer[neighbour[indices]]
    sign = np.sign(kr - kl)
    profiles = []
    for k in range(1, NZ):
        sel = np.maximum(kl, kr) == k
        if sel.sum() != area:
            raise ValueError("Broken interlayer face addressing")
        net = float(total[sel] @ sign[sel])
        advective = float(upwind[sel] @ sign[sel])
        profiles.append(
            {
                "interface": k,
                "net_total": net,
                "net_advection": advective,
                "net_diffusion": net - advective,
            }
        )

    def top_value(text):
        return field(patches(text.split("boundaryField", 1)[1])["top"], "value", area)

    phi_lid, face_c, net_lid = map(top_value, (phi, tracer, flux))
    adv_lid = phi_lid * face_c
    diff_lid = net_lid - adv_lid
    inbound = phi_lid < 0
    profiles.append(
        {
            "interface": NZ,
            "net_total": float(net_lid.sum()),
            "net_advection": float(adv_lid.sum()),
            "net_diffusion": float(diff_lid.sum()),
            "net_diffusion_where_carrier_enters": float(diff_lid[inbound].sum()),
            "net_diffusion_where_carrier_leaves": float(diff_lid[~inbound].sum()),
            "advected_inward": float(adv_lid[inbound].sum()),
        }
    )
    return profiles, phi_lid


def run(project, work, data, output, solve):
    modules(project)
    from diagnostics import field, inspect, patches
    from reader_fields import coastal_fractions, receptor_cells

    if solve:
        for day, sites in VARIANTS.items():
            for site, fractions in sites.items():
                for fraction in fractions:
                    make_variant(work, day, site, fraction)
    native = work / "wind-5/constant/polyMesh"
    owner = labels(native / "owner")
    neighbour = labels(native / "neighbour")
    boundary = patches((native / "boundary").read_text())
    start = int(re.search(r"startFace\s+(\d+);", boundary["top"])[1])
    area = NX * NY
    top_owner = owner[start : start + area]
    centres, order = grid(work / "wind-5")
    layer = np.empty(N, dtype=int)
    layer[order] = np.arange(NZ)
    xy = np.empty(N, dtype=int)
    xy[order] = np.arange(area).reshape(NY, NX, 1)
    inside = owner[: len(neighbour)]
    idx = np.where(layer[neighbour] != layer[inside])[0]
    if not (
        len(idx) == area * (NZ - 1)
        and np.all(abs(layer[neighbour[idx]] - layer[inside[idx]]) == 1)
        and np.all(xy[neighbour[idx]] == xy[inside[idx]])
        and np.all(layer[top_owner] == NZ - 1)
    ):
        raise ValueError("Invalid terrain-following face order")
    with np.load(data / "mesh.npz") as mesh:
        x = mesh["x_m"]
        y = mesh["y_m"]
        g = mesh["ground_m"].astype(float)
        ground = (g[:-1, :-1] + g[1:, :-1] + g[1:, 1:] + g[:-1, 1:]) * 0.25
    with np.load(work / "wind-5/mesh_input.npz") as m:
        levels = m["levels_m"]
        interfaces = [quantiles(l) for l in levels[1:]]
    record = {
        "quantile_order_percent": [0, 5, 50, 95, 100],
        "interface_elevation_msl_m": interfaces,
        "wind": {},
        "upward_net_tracer_per_unit_release": {},
        "sensitivity": {},
    }
    sea, coast = coastal_fractions(
        project / "Transport/Coastal_December/data/marine-mask.png"
    )
    for day in ("5", "8"):
        for site in ("ferrania", "cengio"):
            name = f"{day}-{site}-wrf"
            base = work / ("tracer-" + name)
            report = read(data / (name + ".json"))
            profile, pf = layer_flux(base, boundary, owner, neighbour, idx, layer, area)
            np.testing.assert_allclose(
                profile[-1]["net_total"],
                report["snapshots"][-1]["net_tracer_flux_per_patch"]["top"],
                atol=1e-10,
            )
            record["upward_net_tracer_per_unit_release"][name] = profile
            if day not in record["wind"]:
                record["wind"][day] = vertical_wind(
                    project, work, day, order, centres, top_owner, pf, ground, x, y
                )
            base_col = np.asarray(report["columns"]).reshape(NY, NX)
            for fraction in VARIANTS[day].get(site, ()):
                case = work / f"lid-{fraction}-{name}"
                altered = inspect(case, 1, N)
                snap = altered["snapshots"][-1]
                for key in ("phi", "nut", "U", "source", "T", "V", "C"):
                    if (
                        hashlib.sha256((case / "0" / key).read_bytes()).digest()
                        != hashlib.sha256((base / "0" / key).read_bytes()).digest()
                    ):
                        raise ValueError(f"Physical input {key} has changed")
                other_col = np.asarray(altered["columns"]).reshape(NY, NX)
                other_field = field((case / "120/T").read_text(), "internalField", N)[
                    order
                ]
                profile, _ = layer_flux(
                    case, boundary, owner, neighbour, idx, layer, area
                )
                if fraction == 0 and abs(profile[-1]["net_diffusion"]) > 1e-9:
                    raise ValueError("Lid diffusion was not eliminated")
                if fraction == 1 and not np.allclose(
                    other_col, base_col, rtol=3e-11, atol=1e-20
                ):
                    raise ValueError("Unit face coefficient changed the control")
                geography = {}
                for region, mask in (
                    ("sea", sea),
                    ("coastal_land", coast),
                    ("inland", 1 - sea - coast),
                ):
                    geography[region] = {
                        "reference_share": float(
                            (base_col * mask).sum() / base_col.sum()
                        ),
                        "variant_share": float(
                            (other_col * mask).sum() / other_col.sum()
                        ),
                        "reference_inventory_s": float((base_col * mask).sum() * 1e6),
                        "variant_inventory_s": float((other_col * mask).sum() * 1e6),
                    }
                reference_native = field(
                    (base / "120/T").read_text(), "internalField", N
                )[order]
                baseline = receptor_cells(
                    project / "Transport/December_Valley/data",
                    day,
                    site,
                    reference_native,
                )
                paired = receptor_cells(
                    project / "Transport/December_Valley/data", day, site, other_field
                )
                for b, row in zip(baseline, paired):
                    row.update(
                        reference_value=b["value"],
                        change_s_m3=row["value"] - b["value"],
                        change_over_reference=(row["value"] - b["value"]) / b["value"],
                    )
                small = read(
                    project
                    / f"Transport/December_Valley/data/{day}-{site}-thermal.json"
                )
                west, south, east, north = small["bounds_m"]
                inside_old_grid = ((y >= south) & (y < north))[:, None] & (
                    (x >= west) & (x < east)
                )[None, :]
                if inside_old_grid.sum() != 900:
                    raise ValueError(
                        "The matched 30 km comparison grid must have 900 one-kilometre cells"
                    )
                record["sensitivity"][case.name] = {
                    "reference_field_sha256": report["snapshots"][-1]["field_sha256"],
                    "field_sha256": snap["field_sha256"],
                    "lid_diffusivity_fraction": fraction,
                    "release_integral": altered["integrated_native_source"],
                    "net_tracer_flux_per_patch": snap["net_tracer_flux_per_patch"],
                    "relative_imbalance": snap["steady_relative_global_imbalance"],
                    "negative_cells": snap["negative_cells"],
                    "iteration_drift": snap["relative_L1_change_since_previous_write"],
                    "column_L1_over_reference_inventory": float(
                        np.abs(other_col - base_col).sum() / base_col.sum()
                    ),
                    "inventory_over_reference": float(other_col.sum() / base_col.sum()),
                    "geography": geography,
                    "share_in_original_30km_window": {
                        "reference": float(
                            base_col[inside_old_grid].sum() / base_col.sum()
                        ),
                        "variant": float(
                            other_col[inside_old_grid].sum() / other_col.sum()
                        ),
                    },
                    "receptors": paired,
                }
                record["upward_net_tracer_per_unit_release"][case.name] = profile
    output.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("project", "work", "data", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--solve", action="store_true")
    args = cli.parse_args()
    run(
        args.project.resolve(),
        args.work.resolve(),
        args.data.resolve(),
        args.output,
        args.solve,
    )
