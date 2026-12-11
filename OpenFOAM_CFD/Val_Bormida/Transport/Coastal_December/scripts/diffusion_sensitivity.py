"""Isolate diffusion correction and linear tolerance on the 5 December Ferrania WRF carrier."""

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

VARIANTS = {
    "unlimited": ("corrected", "1e-12"),
    "tight": ("corrected", "1e-14"),
    "uncorrected": ("uncorrected", "1e-12"),
    "adopted": ("limited 0.5", "1e-12"),
}


def create_case(base, target, scheme, tolerance):
    target.mkdir()
    for name in ("0", "constant"):
        (target / name).symlink_to(base / name, target_is_directory=True)
    shutil.copyfile(base / "input.json", target / "input.json")
    shutil.copytree(base / "system", target / "system")
    schemes = target / "system/fvSchemes"
    schemes.write_text(schemes.read_text().replace("limited 0.5", scheme))
    solution = target / "system/fvSolution"
    solution.write_text(
        solution.read_text().replace("tolerance 1e-12;", f"tolerance {tolerance};")
    )
    env = os.environ.copy()
    if "WIND_FOAM_LIBRARY_PATH" in env:
        env["DYLD_LIBRARY_PATH"] = env["WIND_FOAM_LIBRARY_PATH"]
    with (target / "log.transport").open("w") as log:
        subprocess.run(
            ["valleyTransport", "-case", str(target)],
            env=env,
            stdout=log,
            stderr=subprocess.STDOUT,
            check=True,
        )


def compare(project, work, output, solve):
    sys.path.insert(0, str(project / "Transport/December_Valley/scripts"))
    from diagnostics import field, inspect

    base = work / "tracer-5-ferrania-wrf"

    def values(p):
        return field(p.read_text(), "internalField", 204490)

    volume = values(base / "0/V")
    if solve:
        for label, (scheme, tol) in VARIANTS.items():
            if label != "adopted":
                create_case(base, work / ("qa-" + label), scheme, tol)
    reference = values(work / "qa-unlimited/120/T")
    results = []
    for label, (scheme, tolerance) in VARIANTS.items():
        case = base if label == "adopted" else work / ("qa-" + label)
        if (
            f"Gauss linear {scheme};" not in (case / "system/fvSchemes").read_text()
            or f"tolerance {tolerance};" not in (case / "system/fvSolution").read_text()
        ):
            raise ValueError(f"{label}: case dictionaries do not match the test design")
        for key in ("source", "phi", "nut", "U", "V"):
            if (
                hashlib.sha256((case / "0" / key).read_bytes()).digest()
                != hashlib.sha256((base / "0" / key).read_bytes()).digest()
            ):
                raise ValueError(
                    f"{label}: the numerical sensitivity changed physical input {key}"
                )
        report = inspect(case, 1, 204490)["snapshots"][-1]
        c = values(case / "120/T")
        results.append(
            {
                "scheme": scheme,
                "linear_tolerance": tolerance,
                "variant": label,
                "field_sha256": report["field_sha256"],
                "negative_cells": report["negative_cells"],
                "min_field": report["min_field"],
                "negative_inventory_fraction": report[
                    "absolute_negative_inventory_source_time_units"
                ]
                / report["inventory_source_time_units"],
                "volumetric_field_L1_over_unlimited_inventory": float(
                    abs(c - reference) @ volume / (reference @ volume)
                ),
                "relative_global_imbalance": report["steady_relative_global_imbalance"],
            }
        )
    output.write_text(
        json.dumps(
            {"case": "5-ferrania-wrf", "variants": results}, indent=2, allow_nan=False
        )
        + "\n"
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("project", type=Path)
    cli.add_argument("work", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument(
        "--solve",
        action="store_true",
        help="Create and execute three additional numerical variants",
    )
    args = cli.parse_args()
    compare(args.project.resolve(), args.work.resolve(), args.output, args.solve)
