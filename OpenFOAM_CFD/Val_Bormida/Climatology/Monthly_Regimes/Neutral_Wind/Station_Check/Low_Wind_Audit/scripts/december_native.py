"""Re-solve four station-forced neutral winds on two December 2026 intervals."""
import argparse
from datetime import datetime, timedelta
from hashlib import sha256
import json
import math
from pathlib import Path
import subprocess
import sys

import numpy as np
from pyproj import Proj, Transformer
from raw_audit import read_export
from terrain_filter_check import score
from terrain_filter_run import SIGMA_M

HOUR = timedelta(hours=1)
DATES = (datetime(2026, 12, 5), datetime(2026, 12, 8))
SITES = {"cadibona": ("ME00200", 8.38289, 44.33297), "mazzucca": ("1043", 8.28381, 44.38325)}


def save(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n")


def select(cadibona, snapshot):
    """Uses the two possible forcing stations, with no Dego target records."""
    data, meta = read_export(cadibona, "ME00200")
    opas = json.loads(snapshot.read_bytes())
    if opas["source"] != "https://opas.isprambiente.it/ws/val/SV-MAZZUCCA-MONTENOTTE.json":
        raise ValueError("Expected the Mazzucca station wind extract")
    maz = opas["provider_clock_samples_m_s_from_deg"]
    if any(not (math.isfinite(v) and v >= 0 and 0 < deg <= 360) for v, deg in maz.values()):
        raise ValueError("Invalid speed or bearing in the OPAS snapshot")
    cases = {}
    for day in DATES:
        for i in range(24):
            hour = day + i * HOUR
            speed = data["speed"].get(hour)
            angle = data["bearing"].get(hour)
            record = maz.get((hour + HOUR).isoformat())  # Assumed CET interval start.
            if (speed is None or speed < 5 or angle is None or not 0 < angle <= 360 or not record or record[0] < .5):
                continue
            cases[str(day.day)] = dict(interval_start_utc=hour.strftime("%Y-%m-%dT%H:%MZ"),
                cadibona=[speed/10, angle], mazzucca=record,
                mazzucca_same_utc_if_CET_end=maz.get((hour + 2 * HOUR).isoformat()))
            break
        else:
            raise ValueError(f"No supported simultaneous forcing on {day.date()}")
    return {"rule":"First UTC hour on each of 5 and 8 December 2026 with speed ≥0.5 m/s and a valid bearing at both independent input sites. The primary mapping treats the reported OPAS hour as a CET interval start. Selection opens no Dego observations.",
            "inputs":{"cadibona":meta["source_sha256"],"mazzucca_snapshot":sha256(snapshot.read_bytes()).hexdigest(),
                      "mazzucca_original":opas["original_sha256"]}, "dates":cases}


def solve_case(args):
    sys.path.insert(0,str(args.solver_scripts.resolve()))
    from solve import setup
    r = json.loads(args.selection.read_bytes())["dates"][args.day]
    speed, bearing = r[args.site]
    code, lon, lat = SITES[args.site]
    forcing = dict(station=code, name=args.site, utc=r["interval_start_utc"], from_deg=bearing,
                   speed_m_s=speed, longitude=lon, latitude=lat,
                   grid_convergence_deg=Proj("EPSG:32632").get_factors(lon,lat).meridian_convergence,
                   reference_height="10 m assumed, mast height unconfirmed")
    directory = (args.runs / (args.day + "-" + args.site)).resolve()
    directory.mkdir(parents=True, exist_ok=True)
    if any(directory.iterdir()):
        raise FileExistsError(directory)
    setup(directory, 60, directory.name, .3, False, 1100, forcing=forcing, terrain_sigma_m=SIGMA_M)
    subprocess.run([sys.executable,str(args.solver_scripts.resolve()/"continue_case.py"),str(directory)],check=True)


def compare(args):
    sys.path.insert(0,str(args.solver_scripts.resolve()))
    from analyse import field, directions
    src, meta = read_export(args.dego, "ME00338")
    selection = json.loads(args.selection.read_bytes())
    tf = Transformer.from_crs(4326,32632,always_xy=True)
    point = tf.transform(8.33939,44.45176)
    conv = Proj("EPSG:32632").get_factors(8.33939,44.45176).meridian_convergence
    rows = []
    for day, expected in selection["dates"].items():
        hour = datetime.strptime(expected["interval_start_utc"],"%Y-%m-%dT%H:%MZ")
        observed_speed = src["speed"].get(hour)
        if observed_speed is None:
            raise ValueError(f"Dego has no observation at {hour}")
        row = dict(day=day,interval_start_utc=expected["interval_start_utc"],
                   observed={"speed":observed_speed/10, "from_deg":src["bearing"].get(hour)},
                   mazzucca_same_utc_if_CET_end=expected["mazzucca_same_utc_if_CET_end"])
        ref_settings = None
        for site in SITES:
            case = args.runs / (day + "-" + site)
            cfg, cc, uu, _, qa = field(case)
            settings = (cfg["grid"],cfg["cell_m"],cfg["ground"],cfg["reference_height_m"],cfg["roughness_m"])
            if ref_settings is not None and settings != ref_settings:
                raise ValueError("Comparison requires matched grids and roughness")
            ref_settings = settings
            speed, bearing = expected[site]
            f = cfg["forcing"]
            if ([f["speed_m_s"],f["from_deg"]] != [speed,bearing] or f["utc"] != expected["interval_start_utc"]
                    or f["station"] != SITES[site][0] or qa["end_iteration"] != 1300
                    or cfg["ground"]["gaussian_sigma_m"] != SIGMA_M):
                raise ValueError(f"{case}: unexpected forcing, filter or solver endpoint")
            centres = cc[0].reshape(-1,3)
            target = np.asarray(point) - cfg["bounds_m"][:2]
            dist = np.linalg.norm(centres[:,:2] - target,axis=1)
            cell = int(dist.argmin())
            u,v = uu[0].reshape(-1,3)[cell,:2]
            row[site + "_raw"] = {"speed":speed, "from_deg":bearing}
            row[site + "_CFD"] = {"speed":round(math.hypot(u,v),6),"from_deg":round(directions(u,v,conv),3)}
            row[site + "_diagnostics"] = {k:qa[k] for k in ("checkMesh","U_sha256","end_iteration",
                      "simple_termination","net_flux_relative","final_initial_residual","step_comparison")}
            row[site + "_diagnostics"]["nearest_cell_distance_m"] = round(dist[cell],3)
            row[site + "_diagnostics"]["terrain_sha256"] = cfg["ground"]["sha256"]
        rows.append(row)
    scores = {name:score(rows,name,"observed") for name in ("cadibona_raw","cadibona_CFD","mazzucca_raw","mazzucca_CFD")}
    alternate = []
    for row in rows:
        reading = row["mazzucca_same_utc_if_CET_end"]
        if reading is not None:
            alternate.append({"observed":row["observed"], "CET_end":{"speed":reading[0], "from_deg":reading[1]},
                              "CET_start":row["mazzucca_raw"]})
    clock_sensitivity = {name:score(alternate,name,"observed") for name in ("CET_end","CET_start")} if alternate else {}
    return {"selection":selection,"target":"Dego–Girini ME00338, observed mean for each UTC interval",
            "target_source_sha256":meta["source_sha256"],"interpretation":"These are four direct native solves on two previously unseen times. Dego was excluded from case selection and inflow. This diagnostic is conditional on simultaneous observations. Alternate OPAS convention changes the reference reading at the same target hour; it has no separate CFD solve. Two hours cannot certify a percentage score across an episode, season or valley.",
            "delta_treatment":"Observed speed below 0.5 m/s is calm. Compare bearings only when both speeds are at least 0.5 m/s and the observed bearing is present.",
            "rows":rows,"scores":scores,"raw_Mazzucca_clock_sensitivity_same_target_hours":clock_sensitivity}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    commands = cli.add_subparsers(dest="command", required=True)
    for name, paths in (("select",("cadibona","snapshot","output")),("run",("solver_scripts","selection","runs")),
                        ("score",("solver_scripts","selection","runs","dego","output"))):
        cmd = commands.add_parser(name)
        for param in paths:
            cmd.add_argument(param,type=Path)
        if name == "run":
            cmd.add_argument("day",choices=("5","8"))
            cmd.add_argument("site",choices=SITES)
    args = cli.parse_args()
    if args.command == "select":
        save(args.output,select(args.cadibona,args.snapshot))
    elif args.command == "run":
        solve_case(args)
    else:
        save(args.output,compare(args))
