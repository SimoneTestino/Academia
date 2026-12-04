"""Interpolate section diagnostics to common downstream distances for cross-grid comparison."""

import argparse
import json
from pathlib import Path

import numpy as np


MEASURES = ("centroid_z_m", "sigma_y_m", "central_90pc_tracer_width_m", "marker_peak")


def compare(flat, ferrania):
    output = {
        "distance_m": [20, 100, 150, 200],
        "metric_interpolation": "Linear interpolation between native slab diagnostics at common x.",
    }
    for measure in MEASURES:
        interpolated = {}
        for case, results in (("flat", flat), ("ferrania", ferrania)):
            for grid in ("coarse", "base"):
                sections = results[grid]["transverse_sections"].values()
                x = [s["actual_x_m"] for s in sections]
                v = [s[measure] for s in sections]
                at = output["distance_m"]
                if min(at) < min(x) or max(at) > max(x):
                    raise ValueError("Request outside solved sampling domain")
                interpolated[case + "_" + grid] = np.interp(at, x, v)
        output[measure] = {k: v.tolist() for k, v in interpolated.items()}
        for name, reference, alternative in [
            ("mesh_change_ferrania", "ferrania_coarse", "ferrania_base"),
            ("terrain_minus_flat_base", "flat_base", "ferrania_base"),
        ]:
            delta = interpolated[alternative] - interpolated[reference]
            output[measure][name] = delta.tolist()
    return output


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("flat", type=Path)
    p.add_argument("ferrania", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    evidence = compare(
        json.loads(args.flat.read_text()), json.loads(args.ferrania.read_text())
    )
    args.output.write_text(json.dumps(evidence, indent=2, allow_nan=False) + "\n")
