"""Read the published coordinates back into the native velocity interpolator and ground mesh."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
# Reuse the solver-specific reader in the parent directory when called as a script.
sys.path.insert(0, str(HERE.parent))
from view import native_field  # noqa: E402


def verify():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--case", type=Path, default=HERE.parent / "native")
    cli.add_argument("--output", type=Path, default=HERE / "generated")
    args = cli.parse_args()
    exported = args.output / "view.json"
    data = json.loads(exported.read_text())
    receipt = json.loads((args.output / "verification.json").read_text())
    terrain, sample, native = native_field(args.case)
    assert sha256(exported.read_bytes()).hexdigest() == receipt["output_sha256"]
    assert sha256(native).hexdigest() == receipt["velocity_sha256"]
    points = np.concatenate(data["paths"])
    local_origin = np.array([445000.0, 4910000.0, 0.0])
    positions = 1000 * points[:, :3] + local_origin
    velocities = sample(positions)
    assert np.isfinite(velocities).all(), (
        "An exported point lies outside native interpolation bounds"
    )
    speed_error = np.abs(np.linalg.norm(velocities, axis=1) - points[:, 3]).max()
    assert speed_error < 0.00015, speed_error
    terrain_points = 1000 * np.array(data["vertices"]) + local_origin
    expected = terrain(terrain_points[:, [1, 0]])
    height_error = np.abs(expected - terrain_points[:, 2]).max()
    assert np.isfinite(expected).all() and height_error <= 0.00501, height_error
    faces = np.array(data["faces"])
    assert faces.min() == 0 and faces.max() == len(terrain_points) - 1
    check = {
        "output_sha256": receipt["output_sha256"],
        "velocity_sha256": receipt["velocity_sha256"],
        "native_finite_exported_points": len(positions),
        "terrain_vertices": len(expected),
        "maximum_rounded_coordinate_speed_error_m_s": float(speed_error),
        "maximum_ground_vertex_difference_m": float(height_error),
    }
    reference = json.loads((HERE / "reference_result.json").read_text())
    assert reference["velocity_sha256"] == check["velocity_sha256"]
    for key, expected in reference["content_sha256"].items():
        canonical = json.dumps(
            data[key], separators=(",", ":"), allow_nan=False
        ).encode()
        if sha256(canonical).hexdigest() != expected:
            raise ValueError(f"Exported {key} differs from the reference edition")
    check["reference_fields_checked"] = list(reference["content_sha256"])
    (args.output / "readback.json").write_text(json.dumps(check, indent=2) + "\n")
    print(check)


if __name__ == "__main__":
    verify()
