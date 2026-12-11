"""Re-solve one archived neutral case with one preselected terrain-filter change."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

CASES = ("M03-R3", "M06-R3", "M08-R2", "M09-R1", "M10-R1")
SIGMA_M = 100


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("solver_scripts", type=Path)
    cli.add_argument("reference_runs", type=Path)
    cli.add_argument("output_root", type=Path)
    cli.add_argument("case", choices=CASES)
    args = cli.parse_args()
    scripts = args.solver_scripts.resolve()
    sys.path.insert(0, str(scripts))
    from solve import setup

    ref = args.reference_runs / args.case
    settings = json.loads((ref / "input.json").read_bytes())
    if (settings["ground"]["gaussian_sigma_m"] != 250 or settings["grid"] != [60, 60, 13]
            or settings["forcing"]["station"] != "ME00200" or settings["roughness_m"] != .3
            or not settings["forcing"]["utc"].startswith("2024-")):
        raise ValueError(f"Unexpected reference case {ref}")
    output = args.output_root.resolve() / args.case
    output.mkdir(parents=True, exist_ok=True)
    if any(output.iterdir()):
        raise FileExistsError(f"Choose an empty case directory: {output}")
    result = setup(output, 60, args.case, .3, False, 1100, forcing=settings["forcing"], terrain_sigma_m=SIGMA_M)
    if result["ground"]["sha256"] != settings["ground"]["sha256"]:
        raise ValueError("Reference and experiment need the same elevation raster")
    subprocess.run([sys.executable, str(scripts / "continue_case.py"), str(output)], check=True)
