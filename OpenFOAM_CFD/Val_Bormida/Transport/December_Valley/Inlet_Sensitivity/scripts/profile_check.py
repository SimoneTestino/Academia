"""Measure the 150 m tracer transfer and report convergence of its carrier flow."""

import argparse
import hashlib
import json
from pathlib import Path
import re
import sys
import tempfile

import numpy as np


def add_transport_modules():
    """Find the shared modules in both the working tree and the published package."""
    for folder in (
        Path(__file__).resolve().parents[1],
        Path(__file__).resolve().parents[2] / "scripts",
    ):
        if (folder / "stack_transfer.py").is_file():
            sys.path.insert(0, str(folder))
            return
    raise ImportError("Cannot locate stack_transfer.py")


add_transport_modules()
from diagnostics import field, native_centres, patches
from stack_transfer import measure


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def profile(carrier, tracer, early_tracer):
    geometry = json.loads((carrier / "geometry.json").read_bytes())
    with tempfile.TemporaryDirectory() as temporary:
        path = Path(temporary) / "transfer.json"
        measure(tracer, path)
        result = json.loads(path.read_bytes())
        measure(early_tracer, path, signed_diagnostic=True)
        prior = json.loads(path.read_bytes())
    for name, fingerprint in prior["source_sha256"].items():
        if digest(carrier / "400" / name) != fingerprint:
            raise ValueError(
                f"Early tracer did not use the reported 400 iteration field {name}"
            )
    result["early_carrier_signed_flux_diagnostic"] = prior
    result["early_negative_band_fraction"] = -sum(
        min(0, fraction) for fraction in prior["records"][-1]["flux_fraction"]
    )
    result["carrier_profile_mean_change_400_to_800_m"] = (
        result["records"][-1]["mean_agl_m"] - prior["records"][-1]["mean_agl_m"]
    )
    for name, fingerprint in result["source_sha256"].items():
        if digest(carrier / "800" / name) != fingerprint:
            raise ValueError(f"Tracer input does not match carrier {name}")
    result["reference_wind_m_s"] = geometry["wind_m_s"]
    result["mesh_points_sha256"] = digest(carrier / "constant/polyMesh/points")
    log = (carrier / "log.buoyantSimpleFoam").read_text()
    if not log.rstrip().endswith("End") or "Time = 800\n" not in log:
        raise ValueError("Missing complete carrier run")
    last = log.rsplit("Time = 800\n", 1)[1]
    residuals = {}
    for key, raw in re.findall(
        r"Solving for (\w+), Initial residual = ([\d.eE+-]+)", last
    ):
        residuals[key] = max(residuals.get(key, 0), float(raw))
    result["carrier_residuals_at_800"] = residuals
    n = 68840
    speeds = [native_centres(carrier / str(k) / "U", n) for k in (400, 800)]
    temps = [
        field((carrier / str(k) / "T").read_text(), "internalField", n)
        for k in (400, 800)
    ]
    result["carrier_change_400_to_800"] = {
        "cell_unweighted_wind_vector_RMS_m_s": float(
            np.sqrt(np.mean(np.sum((speeds[1] - speeds[0]) ** 2, axis=1)))
        ),
        "cell_unweighted_temperature_RMS_K": float(
            np.sqrt(np.mean((temps[1] - temps[0]) ** 2))
        ),
    }
    boundary = (carrier / "constant/polyMesh/boundary").read_text()
    sides = {
        p: int(nf) for p, nf in re.findall(r"(\w+)\s*\{[^}]*?nFaces\s+(\d+);", boundary)
    }
    faces = patches((carrier / "800/phi").read_text().split("boundaryField", 1)[1])
    flux = {p: float(field(faces[p], "value", nf).sum()) for p, nf in sides.items()}
    result["carrier_boundary_flux_kg_s"] = flux
    incoming = -sum(min(0, q) for q in flux.values())
    result["carrier_relative_imbalance"] = sum(flux.values()) / incoming
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("carrier", type=Path)
    cli.add_argument("tracer", type=Path)
    cli.add_argument("early_tracer", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    args.output.write_text(
        json.dumps(
            profile(args.carrier, args.tracer, args.early_tracer),
            indent=2,
            allow_nan=False,
        )
        + "\n"
    )
