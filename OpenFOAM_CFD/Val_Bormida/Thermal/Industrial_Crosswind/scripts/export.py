"""Export OpenFOAM isoSurfaceCell meshes from OBJ and check the two saved iterations."""

import argparse
import collections
import json
import re
from pathlib import Path

import numpy as np


def patch_flux(path):
    text = path.read_text().split("boundaryField", 1)[1]
    result = {}
    for patch in ("inlet", "outlet", "mouth", "top", "walls", "symmetrySides"):
        block = re.search(r"\b" + patch + r"\s*\{([^}]+)\}", text, re.S)[1]
        values = re.search(
            r"value\s+nonuniform List<scalar>\s+(\d+)\s*\(([^)]*)\)", block, re.S
        )
        if values:
            data = np.fromstring(values[2], sep=" ")
            assert len(data) == int(values[1]) and np.isfinite(data).all()
            result[patch] = float(data.sum())
        else:
            assert re.search(r"value\s+uniform\s+0\s*;", block), (patch, block[:120])
            result[patch] = 0.0
    return result


def surface(path):
    vertices, faces = [], []
    for line in path.read_text().splitlines():
        bits = line.split()
        if not bits:
            continue
        if bits[0] == "v":
            vertices.append([float(a) for a in bits[1:4]])
        if bits[0] == "f":
            indices = [int(a.split("/")[0]) - 1 for a in bits[1:]]
            for j in range(1, len(indices) - 1):
                faces.append([indices[0], indices[j], indices[j + 1]])
    vertices, faces = np.array(vertices), np.array(faces)
    assert vertices.shape[1] == faces.shape[1] == 3 and np.isfinite(vertices).all()
    assert faces.min() >= 0 and faces.max() < len(vertices)
    # Choose the connected plume adjoining the stack for the downstream extent metric.
    # All triangles, including any disconnected isotherm components, remain in the viewer.
    connected = collections.defaultdict(set)
    for i, j, k in faces:
        connected[i].update((j, k))
        connected[j].update((i, k))
        connected[k].update((i, j))
    seed = int(np.argmin(np.sum((vertices - [0, 0, 60]) ** 2, axis=1)))
    seen, pending = {seed}, [seed]
    while pending:
        for i in connected[pending.pop()]:
            if i not in seen:
                pending.append(i)
                seen.add(i)
    plume = vertices[list(seen)]
    assert np.min(np.linalg.norm(plume - [0, 0, 60], axis=1)) < 5
    bounds = {"x_max_m": float(plume[:, 0].max()), "z_max_m": float(plume[:, 2].max())}
    return {
        "vertices_dm": np.round(vertices * 10).astype(int).ravel().tolist(),
        "triangles": faces.ravel().tolist(),
    }, bounds


def export(case, output):
    geometry = json.loads((case / "geometry.json").read_text())
    times = sorted(
        int(p.name) for p in case.iterdir() if p.name.isdigit() and int(p.name) > 0
    )
    assert len(times) == 2, times
    result, checks = [], {}
    for time in times:
        now = {}
        for label, deg in (("outer", 16), ("middle", 30), ("core", 70)):
            paths = [
                p
                for p in (case / "postProcessing" / "thermalShells" / str(time)).rglob(
                    "*.obj"
                )
                if label
                in str(
                    p.relative_to(case / "postProcessing" / "thermalShells" / str(time))
                )
            ]
            assert len(paths) == 1, (label, paths)
            field, bounds = surface(paths[0])
            now[label] = bounds
            if time == times[-1]:
                result.append({"temperature_C": deg, **field})
        flux = patch_flux(case / str(time) / "phi")
        assert flux["mouth"] < 0 and flux["inlet"] < 0 and flux["outlet"] > 0
        now["boundary_mass_kg_s"] = flux
        now["mass_imbalance_pct_inflow"] = (
            100 * abs(sum(flux.values())) / abs(flux["mouth"] + flux["inlet"])
        )
        checks[str(time)] = now
    log = (case / "log.checkMesh").read_text()
    assert "Mesh OK." in log
    solver = (case / "log.buoyantSimpleFoam").read_text()
    assert solver.rstrip().endswith("End")
    last_step = solver.rsplit("Time = " + str(times[-1]) + "\n", 1)[-1]
    residual_pairs = re.findall(
        r"Solving for (\w+), Initial residual = ([\d.eE+-]+)", last_step
    )
    residuals = {}
    for key, value in residual_pairs:
        residuals.setdefault(key, value)
    assert {"Ux", "Uy", "Uz", "h", "k", "epsilon", "p_rgh"} <= residuals.keys()
    checks["last_initial_residual"] = {k: float(v) for k, v in residuals.items()}
    checks["cells"] = int(re.search(r"\bcells:\s+(\d+)", log)[1])
    checks["iterations"] = times
    output.mkdir(parents=True, exist_ok=True)
    (output / "field.json").write_text(
        json.dumps(
            {"geometry": geometry, "shells": result},
            separators=(",", ":"),
            allow_nan=False,
        )
        + "\n"
    )
    (output / "checks.json").write_text(
        json.dumps(checks, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("case", type=Path)
    cli.add_argument("output", type=Path)
    opt = cli.parse_args()
    export(opt.case, opt.output)
