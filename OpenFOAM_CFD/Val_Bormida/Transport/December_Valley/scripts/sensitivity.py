"""Measure sensitivity of the column-integrated passive tracer over the common domain."""

import argparse
import json
from pathlib import Path
import numpy as np


def residual_flags(q):
    last = q["snapshots"][-1]
    return {
        "final_relative_flux_imbalance": last["steady_relative_global_imbalance"],
        "relative_L1_iteration_change": last["relative_L1_change_since_previous_write"],
        "negative_inventory_fraction": last[
            "absolute_negative_inventory_source_time_units"
        ]
        / last["inventory_source_time_units"],
    }


def compare(base, other):
    for key in [
        "site",
        "interval_utc",
        "native_wind_sha256",
        "bounds_m",
        "columns_info",
        "source_normalisation",
    ]:
        if base[key] != other[key]:
            raise ValueError(f"Different {key} prevents direct comparison")
    x = np.asarray(base["columns"])
    y = np.asarray(other["columns"])
    if x.shape != y.shape or x.size != 3600:
        raise ValueError("Incompatible horizontal grids")
    ax = x.sum()
    ay = y.sum()
    if min(ax, ay) <= 0:
        raise ValueError("Nonpositive domain inventory")
    # Distributional differences are conditional on scalar remaining inside the common domain.
    return {
        "baseline": base["case_id"],
        "variant": other["case_id"],
        "baseline_height_agl_m": base["release_height_agl_m"],
        "variant_height_agl_m": other["release_height_agl_m"],
        "thermal_transfer": other["heat_transfer"] is not None,
        "change_in_total_outflow_per_patch": {
            k: other["snapshots"][-1]["net_tracer_flux_per_patch"][k] - v
            for k, v in base["snapshots"][-1]["net_tracer_flux_per_patch"].items()
        },
        "baseline_schmidt": base["schmidt"],
        "variant_schmidt": other["schmidt"],
        "relative_change_domain_inventory": float((ay - ax) / ax),
        "L1_column_difference_over_baseline_inventory": float(np.abs(y - x).sum() / ax),
        "half_L1_difference_of_unit_inventory_distributions": float(
            np.abs(y / ay - x / ax).sum() / 2
        ),
        "inventory_fraction_beyond_10_km_change": other["radial_inventory"][-1][
            "fraction_of_domain_inventory"
        ]
        - base["radial_inventory"][-1]["fraction_of_domain_inventory"],
        "variant_QA": residual_flags(other),
    }


def build(results):
    files = {}
    for p in sorted(results.glob("*.json")):
        item = json.loads(p.read_bytes())
        if "columns" in item:
            files[p.stem] = item
    base = [v for k, v in files.items() if k.count("-") == 1]
    if len(base) != 4:
        raise ValueError("Four reference episodes/sites required")
    comparisons = []
    suffixes = ["h100", "sc1"]
    if any(k.endswith("-thermal") for k in files):
        if not all(b["case_id"] + "-thermal" in files for b in base):
            raise ValueError("Incomplete thermal set")
        suffixes.append("thermal")
    for b in sorted(base, key=lambda q: q["case_id"]):
        for suffix in suffixes:
            v = files[b["case_id"] + "-" + suffix]
            if (
                suffix == "h100"
                and (v["release_height_agl_m"] != 100 or v["schmidt"] != b["schmidt"])
            ) or (
                suffix == "sc1"
                and (
                    v["release_height_agl_m"] != b["release_height_agl_m"]
                    or v["schmidt"] != 1
                )
            ):
                raise ValueError(f"Unexpected sensitivity setup: {v['case_id']}")
            comparisons.append(compare(b, v))
    return {
        "scope": "Same grid, site and frozen winds; variations compare 100 m versus 60 m, Schmidt number 1.0 versus 0.7, or the thermal flux profile versus a point source. Differences concern steady column-integrated residence inside the computational boundary.",
        "baseline_QA": {b["case_id"]: residual_flags(b) for b in base},
        "comparisons": comparisons,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("results", type=Path)
    cli.add_argument("output", type=Path)
    opt = cli.parse_args()
    opt.output.write_text(
        json.dumps(build(opt.results), indent=2, allow_nan=False) + "\n"
    )
