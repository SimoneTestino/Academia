"""Score the fixed 250 m and 100 m terrain filters on the five common 2024 cases."""
import argparse
from datetime import datetime
from hashlib import sha256
import json
import math
from pathlib import Path
import sys

import numpy as np
from pyproj import Proj, Transformer
from bergalli_2024 import load_product
from bergalli_native_fields import interpolate_first_layer
from bergalli_terrain import mesh_ground
from terrain_filter_run import CASES, SIGMA_M
from wind_skill import evaluate


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def score(rows, name, clock):
    pairs = [(r[name], r[clock]) for r in rows if r[clock]["speed"] is not None]
    return evaluate([(o["speed"], p["speed"], o["from_deg"], p["from_deg"]) for p, o in pairs])


def run(args):
    sys.path.insert(0, str(args.solver_scripts.resolve()))
    from analyse import field, directions

    reference = json.loads(args.bergalli.read_bytes())
    network, meta, _ = load_product(args.arpapiemonte)
    archive = {r["id"]: r for r in json.loads(args.index.read_bytes())["cases"]}
    if {r["case"] for r in reference["rows"]} != set(CASES):
        raise ValueError("The published and experimental case selections differ")
    projection = Proj("EPSG:32632")
    tf = Transformer.from_crs(4326, 32632, always_xy=True)
    coords = {"Bergalli": reference["station_location"]["primary_wgs84_utm32n_m"],
              "Dego": tf.transform(8.33939, 44.45176)}
    out = {station: [] for station in coords}
    checks = []
    for r in reference["rows"]:
        case = r["case"]
        row = archive[case]
        if row["utc_start"] != r["interval_start_utc"]:
            raise ValueError(f"{case}: the archived fields and observations differ in time")
        observed = {"Bergalli": {}, "Dego": {"end": {"speed": row["dego"]["observed_speed_m_s"],
                                                     "from_deg": row["dego"]["observed_from_deg"]}}}
        for side, stamp in (("start", r["interval_start_utc"]), ("end", r["sample_end_utc"])):
            when = datetime.strptime(stamp, "%Y-%m-%dT%H:%MZ")
            observed["Bergalli"][side] = {"speed": network["speed"].get(when), "from_deg": network["direction"].get(when)}
        if r["bergalli_end_m_s"] != observed["Bergalli"]["end"]["speed"]:
            raise ValueError(f"{case}: Bergalli series not reproducible")
        group = {k: {"case": case, "interval_start_utc": row["utc_start"], **v} for k, v in observed.items()}
        cfg0 = json.loads((args.reference_runs / case / "input.json").read_bytes())
        case_checks = {}
        for name, folder, sigma in (("reference", args.reference_runs, 250), ("candidate", args.experiment_runs, SIGMA_M)):
            run_dir = folder / case
            cfg, cc, uu, zz, qa = field(run_dir)
            for key in ("forcing", "grid", "cell_m", "roughness_m", "bounds_m", "solver", "model", "reference_height_m"):
                if cfg[key] != cfg0[key]:
                    raise ValueError(f"{case}: mismatched physics or forcing: {key}")
            if cfg["ground"]["gaussian_sigma_m"] != sigma or cfg["ground"]["sha256"] != cfg0["ground"]["sha256"]:
                raise ValueError(f"{case}: unexpected filter or elevation source")
            if qa["end_iteration"] != 1300 or qa["step_comparison"]["previous"] != 1200:
                raise ValueError(f"{case}: incomplete solve")
            if name == "reference" and qa["U_sha256"] != r["field_sha256"]:
                raise ValueError(f"{case}: unrecognised archived field")
            if name == "candidate":
                for filename in ("system/controlDict", "system/fvSchemes", "system/fvSolution",
                                 "constant/transportProperties", "constant/turbulenceProperties"):
                    if digest(run_dir / filename) != digest(args.reference_runs / case / filename):
                        raise ValueError(f"{case}: numerical settings changed in {filename}")
            case_checks[name] = {key: qa[key] for key in ("U_sha256", "net_flux_relative", "checkMesh",
                               "final_initial_residual", "end_iteration", "simple_termination", "step_comparison")}
            case_checks[name]["terrain_raster_sha256"] = cfg["ground"]["sha256"]
            centres, velocity = cc[0].reshape(-1, 3), uu[0].reshape(-1, 3)
            grid = dict(n=61, extent_m=30000, ground_m=zz, horizontal_crs="EPSG:32632", origin_utm_m=cfg["bounds_m"][:2])
            for station, xy in coords.items():
                target = np.asarray(xy) - cfg["bounds_m"][:2]
                dist = np.linalg.norm(centres[:, :2] - target, axis=1)
                nearest = int(dist.argmin())
                u, v = velocity[nearest][:2]
                speed = math.hypot(u, v)
                lon, lat = projection(*xy, inverse=True)
                direction = directions(u, v, projection.get_factors(lon, lat).meridian_convergence)
                bilinear_speed, layer_elevation = interpolate_first_layer(centres, velocity, target, cfg["grid"], cfg["cell_m"])
                group[station][name] = dict(speed=round(speed, 6), from_deg=round(direction, 3),
                    bilinear_speed_m_s=round(bilinear_speed, 6), ground_at_instrument_xy_m=mesh_ground(grid, xy)["ground_bilinear_m"],
                    interpolated_layer_absolute_m=round(layer_elevation, 3), cell_horizontal_offset_m=round(dist[nearest], 3))
                group[station]["pass"] = dict(speed=cfg["forcing"]["speed_m_s"], from_deg=cfg["forcing"]["from_deg"])
                if name == "reference":
                    expected = r["native_model_m_s"] if station == "Bergalli" else row["dego"]["model_speed_m_s"]
                    if abs(speed - expected) > .000051:
                        raise ValueError(f"{case}: {station} native sampling mismatch")
        for station in coords:
            out[station].append(group[station])
        checks.append({"case": case, **case_checks})
    scores = {station: {clock: {name: score(rows, name, clock) for name in ("pass", "reference", "candidate")}
                        for clock in (("end", "start") if station == "Bergalli" else ("end",))}
              for station, rows in out.items()}
    return dict(method="Original five 2024 catalogue intervals. Only Gaussian terrain-filter sigma varied, 250 to 100 m. Identical 500 m × 13-layer grid layout, DTM, measured inlet, roughness, solver and stop settings. Values in m/s except meteorological wind-from direction clockwise from true north in degrees. Primary nearest cell; horizontal bilinear speed provided for sensitivity. Dego is an hourly mean; Bergalli is an instantaneous right endpoint with an alternate left endpoint. Calms strictly below 0.5 m/s; angle error on overlapping resolved directions. NMAE ratio = sum of absolute errors / sum observed speeds; multiply by 100 for percent. Cases were already seen in the terrain diagnosis and selected using Dego classes. Descriptive paired sensitivity, not annual predictive skill.",
                sigma_m={"reference": 250, "candidate": SIGMA_M},
                attribution=reference["attribution"], input_sha256={"neutral_catalogue": digest(args.index),
                    "bergalli_reference": digest(args.bergalli), "bergalli_channels": {k:v["source_sha256"] for k,v in meta.items()}},
                station_rows=out, scores=scores, numerical_checks=checks)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("solver_scripts", "reference_runs", "experiment_runs", "index", "bergalli", "arpapiemonte", "output"):
        cli.add_argument(name, type=Path)
    args = cli.parse_args()
    result = run(args)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False, ensure_ascii=False) + "\n")
