"""Compare the two episode-specific profiles with the same-grid industrial control."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import wasserstein_distance


def read(path):
    return json.loads(path.read_bytes())


def describe(p):
    r = p["records"][-1]
    h = np.asarray(r["height_m"])
    f = np.asarray(r["flux_fraction"])
    if not np.all(np.diff(h) > 0) or not np.isclose(f.sum(), 1) or np.any(f < 0):
        raise ValueError("Invalid native flux distribution")
    return dict(
        inlet_m_s=p["reference_wind_m_s"],
        early_negative_band_fraction=p["early_negative_band_fraction"],
        profile_mean_change_400_to_800_m=p["carrier_profile_mean_change_400_to_800_m"],
        flux_mean_height_agl_m=r["mean_agl_m"],
        central_80pct_flux_band_centres_agl_m=h[
            np.searchsorted(np.cumsum(f), [0.1, 0.9])
        ].tolist(),
        solver_plane_relative_closure_error=r["plane_relative_error"],
        outer_boundary_relative_closure_error=r["boundary_relative_error"],
        carrier_relative_imbalance=p["carrier_relative_imbalance"],
        carrier_change_400_to_800=p["carrier_change_400_to_800"],
        carrier_max_initial_residual=max(p["carrier_residuals_at_800"].values()),
    )


def compare(results, baseline):
    reference = read(results / "profile-reference.json")
    fine = read(baseline / "stack-transfer.json")
    control = reference["records"][-1]
    if reference["reference_wind_m_s"] != 3.0:
        raise ValueError("Unexpected coarse control speed")
    comparisons = []
    for day in ("5", "8"):
        matched = read(results / f"profile-{day}.json")
        if matched["mesh_points_sha256"] != reference["mesh_points_sha256"]:
            raise ValueError("Different carrier meshes")
        target = matched["records"][-1]
        q0 = read(results / f"{day}-reference.json")
        q1 = read(results / f"{day}-matched.json")
        central = read(baseline / f"{day}-ferrania-thermal.json")
        for q, p in [(q0, reference), (q1, matched)]:
            if (
                q["site"] != "ferrania"
                or q["bounds_m"] != central["bounds_m"]
                or q["native_wind_sha256"] != central["native_wind_sha256"]
                or q["schmidt"] != central["schmidt"]
                or q["injection_xy_m"] != central["injection_xy_m"]
                or q["heat_transfer"]["reference_wind_m_s"] != p["reference_wind_m_s"]
            ):
                raise ValueError(
                    "Wind, source orientation, grid, Schmidt or profile input mismatch"
                )
        if not np.isclose(
            matched["reference_wind_m_s"],
            central["heat_transfer"]["valley_wind_at_mouth_speed_m_s"],
        ):
            raise ValueError(
                "Local inlet does not match the recorded valley simulation"
            )

        def column_difference(base, changed):
            a, b = (np.asarray(q["columns"]) for q in (base, changed))
            if a.size != 3600 or b.size != 3600 or min(a.sum(), b.sum()) <= 0:
                raise ValueError("Invalid column raster")
            return float(np.abs(b - a).sum() / a.sum())

        comparisons.append(
            dict(
                interval_utc=central["interval_utc"],
                interpretation=(
                    "Unresolved at low wind: the heat-flow residual and 400-to-800 profile drift preclude a steady physical interpretation."
                    if day == "5"
                    else "Small 400-to-800 numerical drift on this coarse mesh. Conditional sensitivity; independent observations of the plume remain unavailable."
                ),
                matched_profile=describe(matched),
                mean_height_change_vs_same_grid_control_m=target["mean_agl_m"]
                - control["mean_agl_m"],
                vertical_flux_Wasserstein1_m=float(
                    wasserstein_distance(
                        target["height_m"],
                        control["height_m"],
                        target["flux_fraction"],
                        control["flux_fraction"],
                    )
                ),
                footprint_column_L1_over_coarse_control_inventory=column_difference(
                    q0, q1
                ),
                footprint_column_L1_coarse_vs_fine_at_3m_s_over_fine_inventory=column_difference(
                    central, q0
                ),
                footprint_column_L1_matched_coarse_vs_fine_at_3m_s_over_fine_inventory=column_difference(
                    central, q1
                ),
                delta_fraction_inventory_beyond_10_km=q1["radial_inventory"][-1][
                    "fraction_of_domain_inventory"
                ]
                - q0["radial_inventory"][-1]["fraction_of_domain_inventory"],
                valley_max_relative_imbalance=max(
                    abs(q["snapshots"][-1]["steady_relative_global_imbalance"])
                    for q in (q0, q1)
                ),
            )
        )
    return dict(
        control=describe(reference),
        control_coarse_minus_fine_height_at_3m_s_m=control["mean_agl_m"]
        - fine["records"][-1]["mean_agl_m"],
        comparisons=comparisons,
        scope="Two retrospective hours at Ferrania, inlet uniform in the same orientation relative to the industrial halls, with fixed jet and neutral valley winds. An episode-specific projected plant layout, observed release measurements and independent plume validation are unavailable.",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("results", type=Path)
    cli.add_argument("baseline_results", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    args.output.write_text(
        json.dumps(
            compare(args.results, args.baseline_results), indent=2, allow_nan=False
        )
        + "\n"
    )
