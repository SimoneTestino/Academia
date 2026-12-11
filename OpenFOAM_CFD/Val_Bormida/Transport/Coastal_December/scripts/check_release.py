"""Recompute the release checks from the stored native diagnostics and float32 volumes."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def verify(data):
    mesh_record = json.loads((data / "mesh-check.json").read_bytes())
    if (
        hashlib.sha256((data / "mesh.npz").read_bytes()).hexdigest()
        != mesh_record["ordered_mesh_npz_sha256"]
    ):
        raise ValueError("Ordered mesh does not match the native mesh receipt")
    with np.load(data / "mesh.npz") as mesh:
        thickness = mesh["thickness_m"]
        if thickness.shape != (130, 121, 13) or np.any(thickness <= 0):
            raise ValueError("Invalid native thicknesses")
        for key in ("x_m", "y_m"):
            if not np.all(np.diff(mesh[key]) == 1000):
                raise ValueError("Invalid horizontal coordinate array")
    results = []
    for day in ("5", "8"):
        for method in ("rans", "wrf"):
            station_check = json.loads(
                (data / f"{day}-{method}-stations.json").read_bytes()
            )
            expected = {"Dego", "Cadibona", "Mazzucca", "Savona Istituto Nautico"}
            if station_check["stations"].keys() != expected:
                raise ValueError(f"{day}-{method}: station coverage mismatch")
            for name, station in station_check["stations"].items():
                model, obs = station["U"], station["observed"]
                if min(model["speed_m_s"], obs["speed"]) >= 0.5:
                    ang = abs((model["source_deg"] - obs["from_deg"] + 180) % 360 - 180)
                    if not np.isclose(
                        ang, model["absolute_bearing_error_deg"], atol=1e-8, rtol=0
                    ):
                        raise ValueError(
                            f"{day}-{method}-{name}: incorrect angular error"
                        )
        for site in ("ferrania", "cengio"):
            for method in ("rans", "wrf"):
                name = f"{day}-{site}-{method}"
                report = json.loads((data / (name + ".json")).read_bytes())
                last = report["snapshots"][-1]
                scalar_file = data / (name + ".npz")
                if (
                    hashlib.sha256(scalar_file.read_bytes()).hexdigest()
                    != report["volume_export"]["scalar_npz_sha256"]
                ):
                    raise ValueError(f"{name}: scalar archive digest mismatch")
                with np.load(scalar_file) as fields:
                    c = fields["scalar"]
                    if (
                        c.dtype != np.float32
                        or c.shape != thickness.shape
                        or not np.isfinite(c).all()
                    ):
                        raise ValueError(f"{name}: invalid exported field")
                    exported_columns = (c.astype(np.float64) * thickness).sum(axis=2)
                columns = np.asarray(report["columns"]).reshape(thickness.shape[:2])
                relative_difference = (
                    abs(exported_columns - columns).sum() / abs(columns).sum()
                )
                if relative_difference > 1e-7:
                    raise ValueError(
                        f"{name}: float32 field does not reproduce column integral"
                    )
                if not np.isclose(
                    columns.sum() * 1e6, last["inventory_source_time_units"], rtol=1e-8
                ):
                    raise ValueError(
                        f"{name}: column totals disagree with native inventory"
                    )
                radial_total = sum(
                    x["fraction_of_domain_inventory"]
                    for x in report["radial_inventory"]
                )
                if abs(radial_total - 1) > 1e-10:
                    raise ValueError(f"{name}: incomplete radial support")
                flux_error = abs(
                    sum(last["net_tracer_flux_per_patch"].values())
                    - report["integrated_native_source"]
                )
                drift = last["relative_L1_change_since_previous_write"]
                negative_fraction = (
                    last["absolute_negative_inventory_source_time_units"]
                    / last["inventory_source_time_units"]
                )
                if flux_error > 1e-3 or drift > 1e-3 or negative_fraction > 1e-10:
                    raise ValueError(
                        f"{name}: numerical closure, drift or positivity check failed"
                    )
                results.append(
                    {
                        "case": name,
                        "interval_utc": report["interval_utc"],
                        "source_xy_m": report["source_xy_m"],
                        "field_sha256": last["field_sha256"],
                        "integrated_native_source": report["integrated_native_source"],
                        "net_tracer_flux_per_patch": last["net_tracer_flux_per_patch"],
                        "fraction_inventory_at_or_beyond_50_km": report[
                            "radial_inventory"
                        ][-1]["fraction_of_domain_inventory"],
                        "comparison_30km": report["comparison_30km"],
                        "relative_source_imbalance": flux_error,
                        "relative_L1_drift": drift,
                        "negative_cells": last["negative_cells"],
                        "absolute_negative_inventory_fraction": negative_fraction,
                        "exported_L1_error": float(relative_difference),
                    }
                )
            wrf = json.loads((data / f"{day}-{site}-wrf.json").read_bytes())
            rans = json.loads((data / f"{day}-{site}-rans.json").read_bytes())
            if (
                wrf["native_input_sha256"]["nut"] != rans["native_input_sha256"]["nut"]
                or wrf["native_input_sha256"]["phi"]
                == rans["native_input_sha256"]["phi"]
            ):
                raise ValueError(
                    f"{day}-{site}: the two carriers must share eddy viscosity and differ in air flux"
                )
    return results


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("data", type=Path)
    cli.add_argument(
        "--summary",
        type=Path,
        help="Write the same verified eight-case summary to JSON",
    )
    args = cli.parse_args()
    result = json.dumps(verify(args.data), indent=2, allow_nan=False)
    if args.summary:
        args.summary.write_text(result + "\n")
    else:
        print(result)
