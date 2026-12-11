"""Measure terrain support and compare station bearings before and after projection."""

import argparse
import json
from pathlib import Path
import numpy as np
from hourly import geometry


def support(wrf, solver):
    receipt = wrf / "source-5.json"
    west, _, south, _ = json.loads(receipt.read_text())["crop_native_ij_exclusive"]
    geo = geometry(wrf / "native-5.npz", receipt)
    rows = {}
    with np.load(wrf / "native-5.npz") as grid:
        for name, (j, i, weights, _) in geo.items():
            samples = grid["hgt"][j - south, i - west]
            rows[name] = {
                "native_5km_ground_m": float(weights @ samples),
                "vertex_ground_m": samples.tolist(),
                "weights": weights.tolist(),
            }
    for day in (5, 8):
        checks = json.loads((solver / f"{day}-wrf-stations.json").read_text())[
            "stations"
        ]
        for name, row in rows.items():
            loc = checks["Savona Istituto Nautico" if name == "Savona" else name]
            row["regional_1km_ground_m"] = loc["terrain_msl_m"]
            row[str(day)] = {
                label: loc[source]["absolute_bearing_error_deg"]
                for label, source in (
                    ("direction_error_before_deg", "Uwrf"),
                    ("direction_error_after_deg", "U"),
                )
            }
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("wrf", type=Path)
    p.add_argument("solver", type=Path)
    a = p.parse_args()
    (a.wrf / "support-check.json").write_text(
        json.dumps(support(a.wrf, a.solver), indent=2) + "\n"
    )
