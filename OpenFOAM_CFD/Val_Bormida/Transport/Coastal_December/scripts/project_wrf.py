"""Interpolate a true east/north WRF snapshot to native cell centres before projecting face flux."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from pyproj import Proj, Transformer


def imported_wind(project, work, npz, day):
    sys.path.insert(0, str(project / "scripts"))
    sys.path.insert(0, str(project / "Transport/December_Valley/scripts"))
    from diagnostics import native_centres
    from solve import float_list, write

    carrier = work / ("wind-" + day)
    shared = work / "wind-5"
    cfg = json.loads((carrier / "input.json").read_bytes())
    vertices = np.load(shared / "mesh_input.npz")["ground_m"]
    g = (
        vertices[:-1, :-1] + vertices[1:, :-1] + vertices[:-1, 1:] + vertices[1:, 1:]
    ) / 4
    cell = cfg["cell_m"]
    nx, ny, nz = cfg["grid"]
    c = native_centres(shared / "0/C", nx * ny * nz)
    i, j = np.floor(c[:, :2] / cell).astype(int).T
    agl = c[:, 2] - g[j, i]
    met = np.load(npz)
    x, y, z = met["x_m"], met["y_m"], met["z_agl_m"]
    if str(met["utc"])[:16] != cfg["forcing"]["utc"][:16] or not (
        np.allclose(x, cfg["bounds_m"][0] + (np.arange(nx) + 0.5) * cell)
        and np.allclose(y, cfg["bounds_m"][1] + (np.arange(ny) + 0.5) * cell)
    ):
        raise ValueError("Forcing geometry or instant differs from finite-volume mesh")
    if np.min(np.diff(z)) <= 0 or agl.min() < z[0] - 1.0 or agl.max() > z[-1] + 0.01:
        raise ValueError(
            f"AGL support {agl.min()}..{agl.max()} lies outside supplied WRF levels"
        )
    nearest = np.clip(np.searchsorted(z, agl), 1, len(z) - 1)
    lower = nearest - 1
    f = np.clip((agl - z[lower]) / (z[nearest] - z[lower]), 0, 1)

    def interpolate(k):
        a = met[k]
        if a.shape != (len(z), ny, nx) or not np.isfinite(a).all():
            raise ValueError(f"Invalid WRF values for {k}")
        return a[lower, j, i] * (1 - f) + a[nearest, j, i] * f

    u, v, w = [interpolate(k) for k in ("u_east_m_s", "v_north_m_s", "w_m_s")]
    xx, yy = np.meshgrid(x, y)
    ll = Transformer.from_crs(32632, 4326, always_xy=True).transform(xx, yy)
    gamma = np.radians(Proj("EPSG:32632").get_factors(*ll).meridian_convergence)[j, i]
    values = np.column_stack(
        [
            u * np.cos(gamma) - v * np.sin(gamma),
            u * np.sin(gamma) + v * np.cos(gamma),
            w,
        ]
    )
    case = work / ("wrf-" + day)
    case.mkdir(parents=True, exist_ok=False)
    for name in ("0", "constant", "system"):
        (case / name).mkdir()
    (case / "constant/polyMesh").symlink_to(
        (shared / "constant/polyMesh").resolve(), target_is_directory=True
    )
    (case / "mesh_input.npz").symlink_to((shared / "mesh_input.npz").resolve())
    sides = ("west", "east", "south", "north", "ground", "top")
    ubc = " ".join(
        p + " {type " + ("slip" if p == "ground" else "zeroGradient") + ";}"
        for p in sides
    )
    pbc = " ".join(
        p
        + (
            " {type zeroGradient;}"
            if p == "ground"
            else " {type fixedValue; value uniform 0;}"
        )
        for p in sides
    )
    write(
        case,
        "0/Uwrf",
        "dimensions [0 1 -1 0 0 0 0]; internalField "
        + float_list(values, 3)
        + "; boundaryField {"
        + ubc
        + "}",
        "volVectorField",
    )
    write(
        case,
        "0/correctionPotential",
        "dimensions [0 2 -1 0 0 0 0]; internalField uniform 0; boundaryField {"
        + pbc
        + "}",
        "volScalarField",
    )
    write(
        case,
        "system/controlDict",
        "application terrainProject;startFrom startTime;startTime 0;stopAt endTime;endTime 1;deltaT 1;writeControl timeStep;writeInterval 1;writeFormat ascii;writePrecision 12;",
    )
    write(
        case,
        "system/fvSchemes",
        "ddtSchemes {default steadyState;} gradSchemes {default Gauss linear;} divSchemes {default Gauss linear;} laplacianSchemes {default Gauss linear corrected;} interpolationSchemes {default linear;} snGradSchemes {default corrected;} fluxRequired { default no; correctionPotential; }",
    )
    write(
        case,
        "system/fvSolution",
        "solvers { correctionPotential {solver GAMG; smoother GaussSeidel; tolerance 1e-12; relTol 0.;} }",
    )
    source_hash = hashlib.sha256(npz.read_bytes()).hexdigest()
    cfg.update(
        model="WRF d02 snapshot interpolated at same terrain-relative height and projected to conservative air-volume fluxes; neutral RANS eddy viscosity taken from the same UTC hour",
        forcing={"utc": cfg["forcing"]["utc"], "wrf_npz_sha256": source_hash},
        height_remap="terrain-relative AGL on horizontally remapped WRF data; centres up to 1 m below the lowest WRF level use its wind",
        minimum_centre_agl_m=float(agl.min()),
        centres_below_lowest_wrf_level=int(np.sum(agl < z[0])),
    )
    (case / "input.json").write_text(json.dumps(cfg, indent=2) + "\n")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("project", type=Path)
    cli.add_argument("work", type=Path)
    cli.add_argument("npz", type=Path)
    cli.add_argument("day", choices=("5", "8"))
    a = cli.parse_args()
    imported_wind(a.project.resolve(), a.work.resolve(), a.npz, a.day)
