"""Reproduce the two Ferrania crosswind sensitivity cases on the reference coarse grid."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import re

INTENSITY = 0.07
LENGTH_M = 5.0
DAYS = ("5", "8")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def turbulence(speed):
    k = 1.5 * (speed * INTENSITY) ** 2
    return k, 0.09**0.75 * k**1.5 / LENGTH_M


def setup(reference, valley_qa, target):
    ref = json.loads((reference / "geometry.json").read_bytes())
    qa = json.loads(valley_qa.read_bytes())
    if qa["site"] != "ferrania" or qa["case_id"] not in [
        f"{d}-ferrania-thermal" for d in DAYS
    ]:
        raise ValueError("Expected the archived Ferrania December 5 or 8 case")
    speed = qa["heat_transfer"]["valley_wind_at_mouth_speed_m_s"]
    if ref["wind_m_s"] != 3 or not math.isfinite(speed) or speed <= 0:
        raise ValueError("Invalid reference or episode inlet wind")
    mesh_log = (reference / "log.checkMesh").read_text()
    if not re.search(r"cells:\s+68840\b", mesh_log) or "Mesh OK." not in mesh_log:
        raise ValueError("Expected the verified 68840-cell coarse mesh")
    target.mkdir(parents=True, exist_ok=False)
    initial = target / "0"
    initial.mkdir()
    # Read-only inputs, solver writes to new numeric directories in the target.
    for name in ("constant", "system"):
        (target / name).symlink_to(
            (reference / name).resolve(), target_is_directory=True
        )
    kbase, epsbase = turbulence(3.0)
    knew, epsnew = turbulence(speed)
    replacements = {
        "U": ("(3 0 0)", f"({speed:.15g} 0 0)", 3),
        "k": (str(kbase), str(knew), 4),
        "epsilon": (str(epsbase), str(epsnew), 4),
    }
    for path in (reference / "0").iterdir():
        if path.name not in replacements:
            (initial / path.name).symlink_to(path.resolve())
            continue
        before, after, count = replacements[path.name]
        field = path.read_text()
        if field.count(before) != count:
            raise ValueError(
                f"Unexpected reference initial and inlet field for {path.name}"
            )
        (initial / path.name).write_text(field.replace(before, after))
    ref["wind_m_s"] = speed
    (target / "geometry.json").write_text(json.dumps(ref, indent=2) + "\n")
    receipt = dict(
        case_id=qa["case_id"],
        interval_utc=qa["interval_utc"],
        inlet_m_s=speed,
        inlet_intensity=INTENSITY,
        inlet_length_m=LENGTH_M,
        inlet_k_m2_s2=knew,
        inlet_epsilon_m2_s3=epsnew,
        valley_case_qa_sha256=digest(valley_qa),
        mesh_points_sha256=digest(reference / "constant/polyMesh/points"),
        initial_fields_sha256={
            f.name: digest(f) for f in sorted(initial.iterdir()) if f.is_file()
        },
    )
    (target / "sensitivity-input.json").write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("reference", type=Path)
    cli.add_argument("valley_qa", type=Path)
    cli.add_argument("target", type=Path)
    args = cli.parse_args()
    setup(args.reference, args.valley_qa, args.target)
