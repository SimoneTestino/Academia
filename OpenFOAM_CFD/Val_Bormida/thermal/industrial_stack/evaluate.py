"""Audit native temperature, velocity and mass flux, then export a radial field."""

import argparse
import json
from math import degrees, pi, sin
from pathlib import Path
import re
import numpy as np
from case import (
    HEIGHT,
    RADIUS,
    HALF_ANGLE,
    P_LIP,
    R_AIR,
    SPEED,
    T_AMBIENT,
    T_OUT,
    Q_ACTUAL,
)


def values(text, key, components=1):
    tail = text.split(key, 1)[1]
    match = re.match(
        r"\s*(nonuniform List<\w+>\s+(\d+)\s*\((.*?)\)\s*;|uniform\s+([^;]+);)",
        tail,
        re.S,
    )
    if not match:
        raise ValueError(f"Unsupported field after {key}")
    raw = match[3] if match[2] else match[4]
    data = np.fromstring(raw.replace("(", " ").replace(")", " "), sep=" ").reshape(
        -1, components
    )
    if match[2] and len(data) != int(match[2]):
        raise ValueError(f"Wrong number of entries for {key}")
    if not np.isfinite(data).all():
        raise ValueError(f"Non-finite {key}")
    return data[:, 0] if components == 1 else data


def mesh_edges(case):
    points_text = (case / "constant/polyMesh/points").read_text().split("}", 1)[1]
    vertex_rows = re.findall(
        r"\(([-+.0-9eE]+) ([-+.0-9eE]+) ([-+.0-9eE]+)\)", points_text
    )
    nodes = np.array(vertex_rows, dtype=float)
    r_edges = np.unique(np.hypot(nodes[:, 0], nodes[:, 1]).round(5))
    z_edges = np.unique(nodes[:, 2].round(5))
    return r_edges, z_edges


def solutions(case):
    return sorted(
        (
            d
            for d in case.iterdir()
            if d.is_dir()
            and re.fullmatch(r"[0-9]+(?:\.[0-9]+)?", d.name)
            and float(d.name) > 0
        ),
        key=lambda d: float(d.name),
    )


def field(case, time):
    centres = values((case / "0/C").read_text(), "internalField", 3)
    radius = np.hypot(centres[:, 0], centres[:, 1]).round(5)
    z = centres[:, 2].round(5)
    r_levels, ri = np.unique(radius, return_inverse=True)
    z_levels, zi = np.unique(z, return_inverse=True)
    if len(set(zip(zi, ri))) != len(zi):
        raise ValueError("Multiple cells have identical cylindrical indices")

    def grid(name, components, component):
        raw = values((case / time / name).read_text(), "internalField", components)
        if components > 1:
            raw = raw[:, component]
        if len(raw) != len(zi):
            raise ValueError("Unexpected cell count")
        matrix = np.full((len(z_levels), len(r_levels)), np.nan)
        matrix[zi, ri] = raw
        return matrix

    temp = grid("T", 1, 0) - 273.15
    velocity = grid("U", 3, 2)
    assert np.array_equal(
        np.isnan(temp), (z_levels[:, None] < HEIGHT) & (r_levels[None, :] < RADIUS)
    )
    return r_levels, z_levels, temp, velocity


def audit(case):
    times = [d.name for d in solutions(case)]
    if len(times) != 2 or "Mesh OK." not in (case / "log.checkMesh").read_text():
        raise ValueError(case)
    # Inspect the final 25% of integration using two independent native writes.
    summaries = []
    for t in times:
        r, z, temp, speed = field(case, t)
        flux = (case / t / "phi").read_text()
        assert "dimensions      [1 0 -1 0 0 0 0]" in flux
        flows = {}
        for patch in ("exit", "solid", "openSides", "upper"):
            chunk = re.search(r"\b" + patch + r"\s*\{(.*?)\}", flux, re.S)[1]
            flows[patch] = float(sum(values(chunk, "value")))
        zs = [HEIGHT + d for d in (5, 10, 20, 40)]
        gas = temp[:, 0]
        moving = speed[:, 0]
        ok = np.isfinite(gas)
        assert (
            np.all(np.diff(z) > 0)
            and np.all(np.diff(r) > 0)
            and z[ok][0] < min(zs) < max(zs) < z[-1]
        )
        r_edges, z_edges = mesh_edges(case)
        cell_c = values((case / "0/C").read_text(), "internalField", 3)
        ir = np.searchsorted(r_edges, np.hypot(cell_c[:, 0], cell_c[:, 1])) - 1
        iz = np.searchsorted(z_edges, cell_c[:, 2]) - 1
        assert np.all(
            (ir >= 0) & (ir < len(r_edges) - 1) & (iz >= 0) & (iz < len(z_edges) - 1)
        )
        v = (
            0.5
            * np.sin(2 * HALF_ANGLE)
            * (r_edges[ir + 1] ** 2 - r_edges[ir] ** 2)
            * (z_edges[iz + 1] - z_edges[iz])
        )
        p = values((case / t / "p").read_text(), "internalField")
        kelvin = values((case / t / "T").read_text(), "internalField")
        assert np.all(kelvin > 0) and np.all(p > 0)
        mass = float(np.sum(p * v / ((8314.46261815324 / 28.965) * kelvin)))
        summaries.append(
            dict(
                time_s=float(t),
                wedge_mass_kg=mass,
                sample_z_agl_m=zs,
                near_axis_temperature_C=np.interp(zs, z[ok], gas[ok]).tolist(),
                near_axis_vertical_speed_m_s=np.interp(zs, z[ok], moving[ok]).tolist(),
                radial_sampling_m=float(r[0]),
                cells=int(np.isfinite(temp).sum()),
                patch_mass_flow_kg_s_wedge=flows,
                relative_net_mass_flow=sum(flows.values()) / abs(flows["exit"]),
                gas_temperature_range_C=[
                    float(np.nanmin(temp)),
                    float(np.nanmax(temp)),
                ],
            )
        )
    return summaries


def export_field(case, output):
    t = solutions(case)[-1]
    r, z, temp, speed = field(case, t.name)

    def nullable(g):
        return [[None if np.isnan(v) else round(float(v), 3) for v in row] for row in g]

    r_edges, z_edges = mesh_edges(case)
    assert len(r_edges) == len(r) + 1 and len(z_edges) == len(z) + 1
    # Report the actual outlet boundary for each run, including the cold control.
    boundary = re.search(r"\bexit\s*\{([^}]+)\}", (case / "0/T").read_text())
    if not boundary:
        raise ValueError(f"Missing temperature boundary at the outlet of {case}")
    exit_kelvin = values(boundary[1], "value")
    if len(exit_kelvin) != 1:
        raise ValueError("Expected a uniform outlet temperature")
    data = dict(
        radius_m=RADIUS,
        stack_height_m=HEIGHT,
        r_m=r.tolist(),
        r_edges_m=r_edges.tolist(),
        z_edges_m=z_edges.tolist(),
        z_m=z.tolist(),
        temperature_C=nullable(temp),
        vertical_speed_m_s=nullable(speed),
        coordinate_location="finite-volume cell centres",
        height_datum="metres above ground",
        radial_origin="vertical stack axis",
        integration_s=float(t.name),
        ambient_C=T_AMBIENT - 273.15,
        exit_C=float(exit_kelvin[0]) - 273.15,
    )
    output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":")) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coarse", type=Path)
    parser.add_argument("fine", type=Path)
    parser.add_argument("isothermal", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    coarse, fine, control = [
        audit(d) for d in (args.coarse, args.fine, args.isothermal)
    ]
    score = dict(coarse=coarse, fine=fine, isothermal=control)
    for name in ("coarse", "fine", "isothermal"):
        first, last = score[name]
        storage = (last["wedge_mass_kg"] - first["wedge_mass_kg"]) / (
            last["time_s"] - first["time_s"]
        )
        net = (
            sum(first["patch_mass_flow_kg_s_wedge"].values())
            + sum(last["patch_mass_flow_kg_s_wedge"].values())
        ) / 2
        score[name + "_late_mass_check"] = {
            "storage_kg_s": storage,
            "endpoint_mean_net_out_kg_s": net,
            "relative_closure_vs_inlet": (storage + net)
            / abs(last["patch_mass_flow_kg_s_wedge"]["exit"]),
        }
    for key in ("near_axis_temperature_C", "near_axis_vertical_speed_m_s"):
        score["coarse_minus_fine_" + key] = (
            np.array(coarse[-1][key]) - fine[-1][key]
        ).tolist()
        score["late_change_" + key] = (np.array(fine[-1][key]) - fine[0][key]).tolist()
    sector_fraction = 2 * HALF_ANGLE / (2 * pi)
    area_factor = sin(2 * HALF_ANGLE) / (
        2 * HALF_ANGLE
    )  # straight chord across the numerical wedge
    outlet = -fine[-1]["patch_mass_flow_kg_s_wedge"]["exit"] / sector_fraction
    expected = Q_ACTUAL * P_LIP / (R_AIR * T_OUT) * area_factor
    score.update(
        stack_height_m=HEIGHT,
        diameter_equivalent_m=2 * RADIUS,
        discharge_at_outlet_m3_s=Q_ACTUAL,
        angular_extent_deg=2 * degrees(HALF_ANGLE),
        outlet_full_circle_kg_s=outlet,
        expected_full_circle_kg_s_with_chord=expected,
        outlet_relative_error=outlet / expected - 1,
        exit_speed_m_s=SPEED,
        exit_C=T_OUT - 273.15,
        ambient_C=T_AMBIENT - 273.15,
    )
    if abs(outlet / expected - 1) > 0.01:
        raise ValueError("Exit mass flow inconsistent with reference")
    (args.output / "verification.json").write_text(
        json.dumps(score, allow_nan=False, indent=2) + "\n"
    )
    for case, filename in [
        (args.fine, "field.json"),
        (args.coarse, "field-coarse.json"),
        (args.isothermal, "field-isothermal.json"),
    ]:
        export_field(case, args.output / filename)


if __name__ == "__main__":
    main()
