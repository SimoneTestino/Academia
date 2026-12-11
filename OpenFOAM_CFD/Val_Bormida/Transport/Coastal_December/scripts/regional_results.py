"""Conservation, common-area comparisons and station sampling on the coastal mesh."""

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np
from pyproj import Proj, Transformer
from scipy.interpolate import RegularGridInterpolator

BOUNDS = [380000, 4855000, 501000, 4985000]
NX, NY, NZ = 121, 130, 13
CELL = 1000
N = NX * NY * NZ


def modules(project):
    backend = project / "Transport/December_Valley/scripts"
    sys.path.insert(0, str(backend))


def read(p):
    return json.loads(p.read_bytes())


def save(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(data, ensure_ascii=False, separators=(",", ":"), allow_nan=False)
        + "\n"
    )


def grid(shared):
    from diagnostics import native_centres

    c = native_centres(shared / "0/C", N)
    i, j = np.floor(c[:, :2] / CELL).astype(int).T
    ids = np.lexsort((c[:, 2], i, j)).reshape(NY, NX, NZ)
    if not (
        np.all(i[ids] == np.arange(NX)[None, :, None])
        and np.all(j[ids] == np.arange(NY)[:, None, None])
    ):
        raise ValueError("Invalid native cell addressing")
    return c[ids], ids


def write_mesh(shared, out):
    from diagnostics import field

    centres, ids = grid(shared)
    thickness = field((shared / "0/V").read_text(), "internalField", N)[ids] / CELL**2
    terrain = np.load(shared / "mesh_input.npz")
    z = terrain["ground_m"]
    if not np.all(np.diff(centres[:, :, :, 2], axis=2) > 0):
        raise ValueError("Inverted cell-centre column")
    out.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        out / "mesh.npz",
        z_msl_m=centres[:, :, :, 2].astype("f4"),
        ground_m=z.astype("f4"),
        thickness_m=thickness.astype("f8"),
        x_m=BOUNDS[0] + (np.arange(NX) + 0.5) * CELL,
        y_m=BOUNDS[1] + (np.arange(NY) + 0.5) * CELL,
    )
    log = (shared / "log.checkMesh").read_text()
    if "Mesh OK." not in log:
        raise ValueError("The complete shared mesh did not pass native checkMesh")
    orth = re.search(
        r"Mesh non-orthogonality Max: ([\d.eE+-]+) average: ([\d.eE+-]+)", log
    )
    skew = re.search(r"Max skewness = ([\d.eE+-]+)", log)
    if not orth or not skew:
        raise ValueError("Missing native mesh quality metrics")
    counts = {
        key: int(re.search(rf"^\s*{key}:\s+(\d+)", log, re.MULTILINE)[1])
        for key in ("points", "faces", "internal faces", "cells")
    }
    if counts["cells"] != N:
        raise ValueError("Native cell count differs from ordered export")
    save(
        out / "mesh-check.json",
        {
            "native_check": "Mesh OK.",
            "counts": counts,
            "bounds_m": BOUNDS,
            "ground": read(shared / "input.json")["ground"],
            "maximum_nonorthogonality_deg": float(orth[1]),
            "mean_nonorthogonality_deg": float(orth[2]),
            "maximum_skewness": float(skew[1]),
            "native_sha256": {
                key: hashlib.sha256((shared / key).read_bytes()).hexdigest()
                for key in (
                    "constant/polyMesh/points",
                    "constant/polyMesh/faces",
                    "constant/polyMesh/owner",
                    "constant/polyMesh/neighbour",
                    "0/C",
                    "0/V",
                )
            },
            "ordered_mesh_npz_sha256": hashlib.sha256(
                (out / "mesh.npz").read_bytes()
            ).hexdigest(),
        },
    )


def make(project, work, out, day, site, method):
    from prepare import prepare_on_grid

    carrier = work / (("wind-" if method == "rans" else "wrf-") + day)
    companion = work / ("wind-" + day)
    target = work / ("tracer-" + day + "-" + site + "-" + method)
    snapshot = companion / "1300"
    if not (snapshot / "nut").is_file():
        raise ValueError(
            "The complete RANS endpoint with native turbulent viscosity is required"
        )
    if method == "wrf":
        step = carrier / "0"
        if not (step / "nut").exists():
            (step / "nut").symlink_to((snapshot / "nut").resolve())
    else:
        step = snapshot
    prepare_on_grid(
        carrier,
        step,
        target,
        site,
        60,
        0.7,
        project / "Transport/December_Valley/data/stack-transfer.json",
        coordinates=work / "wind-5/0/C",
        volumes_file=work / "wind-5/0/V",
    )
    schemes = target / "system/fvSchemes"
    text = schemes.read_text()
    if "Gauss linear corrected;" not in text or "default corrected;" not in text:
        raise ValueError("Unexpected baseline non-orthogonal discretisation")
    schemes.write_text(
        text.replace("Gauss linear corrected;", "Gauss linear limited 0.5;").replace(
            "default corrected;", "default limited 0.5;"
        )
    )
    meta = read(target / "input.json")
    meta.update(
        case_id=f"{day}-{site}-{method}",
        radial_edges_m=[0, 1000, 5000, 10000, 20000, 30000, 50000],
        method=method,
        diffusion_nonorthogonal_scheme="limited 0.5",
    )
    save(target / "input.json", meta)


def summarise(project, work, out, day, site, method):
    from diagnostics import field, inspect

    name = f"{day}-{site}-{method}"
    target = work / ("tracer-" + name)
    qa = inspect(target, 1, N)
    _cc, order = grid(work / "wind-5")
    tfile = target / str(int(qa["snapshots"][-1]["time_label"])) / "T"
    scalar = field(tfile.read_text(), "internalField", N)[order]
    np.savez_compressed(out / (name + ".npz"), scalar=scalar.astype("f4"))
    with np.load(out / (name + ".npz")) as exported, np.load(out / "mesh.npz") as mesh:
        exported_columns = (
            exported["scalar"].astype(np.float64) * mesh["thickness_m"]
        ).sum(axis=2)
    old = read(
        project / "Transport/December_Valley/data" / f"{day}-{site}-thermal.json"
    )
    newcol = np.asarray(qa["columns"]).reshape(NY, NX)
    column_l1 = float(abs(exported_columns - newcol).sum() / abs(newcol).sum())
    if column_l1 > 1e-7:
        raise ValueError(
            f"Float32 volume fails to recover native column inventory: {column_l1}"
        )
    meta = read(target / "input.json")
    carrier = work / (("wind-" if method == "rans" else "wrf-") + day)
    receipt = read(carrier / "input.json")
    qa.update(
        native_input_sha256=meta["field_sha256"],
        diffusion_nonorthogonal_scheme=meta["diffusion_nonorthogonal_scheme"],
        meteorological_forcing=receipt["forcing"],
        volume_export={
            "shape": [NY, NX, NZ],
            "dtype": "float32",
            "units": "s/m³",
            "order": "south to north, west to east, ground to lid",
            "column_L1_relative_roundtrip_error": column_l1,
            "scalar_npz_sha256": hashlib.sha256(
                (out / (name + ".npz")).read_bytes()
            ).hexdigest(),
        },
    )
    oldcol = np.asarray(old["columns"]).reshape(30, 2, 30, 2).mean(axis=(1, 3))
    x0, y0, x1, y1 = old["bounds_m"]
    newcut = newcol[
        (y0 - BOUNDS[1]) // CELL : (y1 - BOUNDS[1]) // CELL,
        (x0 - BOUNDS[0]) // CELL : (x1 - BOUNDS[0]) // CELL,
    ]
    if newcut.shape != oldcol.shape:
        raise ValueError("Invalid common footprint")
    qa.update(
        grid=[NX, NY, NZ],
        method=method,
        comparison_30km={
            "archived_field_sha256": old["snapshots"][-1]["field_sha256"],
            "aggregate_2x2_area_mean": True,
            "common_column_L1_over_small_domain_inventory": float(
                abs(oldcol - newcut).sum() / oldcol.sum()
            ),
            "common_inventory_over_small_domain_inventory": float(
                newcut.sum() / oldcol.sum()
            ),
            "fraction_of_large_domain_inventory_in_original_domain": float(
                newcut.sum() / newcol.sum()
            ),
        },
    )
    save(out / (name + ".json"), qa)


def station_check(project, work, out, day, method):
    from diagnostics import native_centres

    parent = (
        project
        / "Climatology/Monthly_Regimes/Neutral_Wind/Station_Check/Low_Wind_Audit/data"
    )
    old = next(
        r
        for r in read(parent / "december-native-comparison.json")["rows"]
        if r["day"] == day
    )
    cc, ids = grid(work / "wind-5")
    ground = np.load(work / "wind-5/mesh_input.npz")["ground_m"]
    centres_ground = (
        ground[1:, 1:] + ground[1:, :-1] + ground[:-1, 1:] + ground[:-1, :-1]
    ) / 4
    case = work / (("wind-" if method == "rans" else "wrf-") + day)
    step = case / ("1300" if method == "rans" else "0")
    props = read(case / "input.json")

    def sample(field, lon, lat):
        x, y = Transformer.from_crs(4326, 32632, always_xy=True).transform(lon, lat)
        interpolator = RegularGridInterpolator(
            (
                BOUNDS[1] + (np.arange(NY) + 0.5) * CELL,
                BOUNDS[0] + (np.arange(NX) + 0.5) * CELL,
            ),
            field,
        )
        return interpolator([[y, x]])[0]

    stations = [
        ("Dego", 8.33939, 44.45176, old["observed"]),
        ("Cadibona", 8.38289, 44.33297, old["cadibona_raw"]),
        ("Mazzucca", 8.28381, 44.38325, old["mazzucca_raw"]),
        (
            "Savona Istituto Nautico",
            8.48305,
            44.30620,
            {
                "speed": 2.6 if day == "5" else 2.2,
                "from_deg": 315.0 if day == "5" else 90.0,
            },
        ),
    ]
    report = {
        "interval_utc": props["forcing"]["utc"],
        "method": method,
        "station_observations": "One-hour interval mean, WRF snapshots instantaneous; mast heights unconfirmed",
        "station_calculation": "Bilinear interpolation in the lowest native cell-centre layer; x/y in EPSG:32632 and reporting meteorological bearing from true north",
        "stations": {},
    }
    if method == "wrf":
        log = (case / "log.projection").read_text()
        report["volume_projection"] = {
            k: float(v)
            for k, v in re.findall(
                r"^(meanAbsDivergenceBefore|meanAbsDivergenceAfter|maxAbsDivergenceAfter|volumeWeightedRmsWindCorrection) ([^\s]+)",
                log,
                re.MULTILINE,
            )
        }
        report["boundary_volume_flux_before_after_m3_s"] = {
            p: [float(a), float(b)]
            for p, a, b in re.findall(
                r"^boundaryFlux (\w+) (\S+) (\S+)", log, re.MULTILINE
            )
        }
    else:
        log = (case / "log.simpleFoam").read_text()
        if not log.rstrip().endswith("End") or "Time = 1300\n" not in log:
            raise ValueError("Incomplete RANS log")
        last = log.rsplit("Time = 1300\n", 1)[1]
        report["final_initial_residuals"] = {}
        for k, r in re.findall(
            r"Solving for (\w+), Initial residual = ([\d.eE+-]+)", last
        ):
            report["final_initial_residuals"][k] = max(
                float(r), report["final_initial_residuals"].get(k, 0)
            )
        a = native_centres(case / "1200/U", N)
        b = native_centres(case / "1300/U", N)
        report["cell_unweighted_wind_vector_RMS_change_1200_to_1300_m_s"] = float(
            np.sqrt(np.mean(np.sum((a - b) ** 2, axis=1)))
        )
    field_names = ["Uwrf", "U"] if method == "wrf" else ["U"]
    for field_name in field_names:
        values = native_centres(step / field_name, N)[ids[:, :, 0]]
        for name, lon, lat, obs in stations:
            gamma = Proj("EPSG:32632").get_factors(lon, lat).meridian_convergence
            u, v, _ = sample(values, lon, lat)
            speed = float(np.hypot(u, v))
            bearing = float((np.degrees(np.arctan2(-u, -v)) + gamma) % 360)
            entry = report["stations"].setdefault(
                name,
                {
                    "observed": obs,
                    "longitude": lon,
                    "latitude": lat,
                    "centre_height_agl_m": float(
                        sample(cc[:, :, 0, 2] - centres_ground, lon, lat)
                    ),
                    "terrain_msl_m": float(sample(centres_ground, lon, lat)),
                    "input_to_rans": (name == "Mazzucca"),
                },
            )
            entry[field_name] = {
                "speed_m_s": speed,
                "source_deg": bearing,
                "speed_bias_m_s": speed - obs["speed"],
                "absolute_bearing_error_deg": abs(
                    (bearing - obs["from_deg"] + 180) % 360 - 180
                )
                if min(speed, obs["speed"]) >= 0.5
                else None,
            }
    save(out / f"{day}-{method}-stations.json", report)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("project", type=Path)
    cli.add_argument("work", type=Path)
    cli.add_argument("output", type=Path)
    sub = cli.add_subparsers(dest="action", required=True)
    sub.add_parser("mesh")
    for action in ("prepare", "summarise", "wind"):
        child = sub.add_parser(action)
        child.add_argument("day", choices=("5", "8"))
        child.add_argument("method", choices=("rans", "wrf"))
        if action != "wind":
            child.add_argument("site", choices=("ferrania", "cengio"))
    a = cli.parse_args()
    project = a.project.resolve()
    work = a.work.resolve()
    out = a.output.resolve()
    modules(project)
    if a.action == "mesh":
        write_mesh(work / "wind-5", out)
    elif a.action == "wind":
        station_check(project, work, out, a.day, a.method)
    else:
        (make if a.action == "prepare" else summarise)(
            project, work, out, a.day, a.site, a.method
        )
