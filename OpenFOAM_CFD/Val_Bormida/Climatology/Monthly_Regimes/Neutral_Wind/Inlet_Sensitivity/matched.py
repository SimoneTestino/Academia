"""Generate two independent neutral terrain solves for one reference-only selected hour."""
from pathlib import Path
import argparse
from collections import Counter
from datetime import datetime, timedelta
from hashlib import sha256
import json
from statistics import median
import subprocess
import sys
from pyproj import Proj

HERE = Path(__file__).resolve().parent
WIND = HERE.parents[3]
sys.path.insert(0, str(HERE.parent / "Station_Check/November_Vectors"))
from compare import omirl, moving, sector
sys.path.insert(0, str(WIND / "scripts"))
from solve import setup

SITES = {"cadibona": ("ME00200", 8.38289, 44.33297), "mazzucca": ("1043", 8.28381, 44.38325)}
DEGO = (8.33939, 44.45176)
START = datetime(2026, 11, 1)
SPLIT = datetime(2026, 11, 16)
END = datetime(2026, 12, 1)


def measurements(archive, opas, offset):
    col, col_hash = omirl(archive / "ME00200_2026_11.csv")
    maz = {}
    for row in json.loads(opas.read_bytes()):
        if row["VALIDAZIONE"] != "OPERATORE_PRIMO_LIVELLO": continue
        if row["VEL. VENTO"] is None or row["DIR. VENTO"] is None: continue
        reported = datetime.strptime(row["STR_DATA_OSSERVAZIONE"], "%d-%m-%Y %H")
        utc = reported - timedelta(hours=offset)
        if utc in maz: raise ValueError(f"Duplicate OPAS hour {utc}")
        speed, bearing = float(row["VEL. VENTO"]), float(row["DIR. VENTO"])
        if speed < 0 or not 0 <= bearing <= 360: raise ValueError(row)
        maz[utc] = (speed, bearing or 360)
    return col, maz, {"cadibona": col_hash, "mazzucca": sha256(opas.read_bytes()).hexdigest()}


def choose(col, maz):
    # No Dego data are opened. Give both sources equal weight in the medoid of their joint sector.
    usable = [t for t in sorted(col.keys() & maz.keys()) if START <= t < SPLIT and moving(*col[t]) and moving(*maz[t])]
    counts = Counter((sector(col[t][1]), sector(maz[t][1])) for t in usable)
    sectors = sorted(counts, key=lambda x: (-counts[x], x))[0]
    group = [t for t in usable if (sector(col[t][1]), sector(maz[t][1])) == sectors]
    centre = [median(series[t][0] for t in group) for series in (col, maz)]
    hour = min(group, key=lambda t: (sum(abs(series[t][0] / m - 1) for series,m in zip((col,maz),centre)), t))
    return dict(training_hours=len(usable), joint_sector=list(sectors), joint_support=len(group),
                observed_hour_utc=hour.isoformat()+'Z', cadibona=list(col[hour]), mazzucca=list(maz[hour]),
                group_median_speed_m_s=centre,
                joint_sector_speed_range_m_s={key:[min(series[t][0] for t in group),max(series[t][0] for t in group)]
                                              for key,series in (("cadibona",col),("mazzucca",maz))})


def make(case, site, record):
    case.mkdir(parents=True, exist_ok=True)
    if any(case.iterdir()): raise FileExistsError(case)
    speed, bearing = record[site]
    code, lon, lat = SITES[site]
    forcing = dict(station=code, name=site, utc=record["observed_hour_utc"], from_deg=bearing,
                   speed_m_s=speed, longitude=lon, latitude=lat,
                   grid_convergence_deg=Proj("EPSG:32632").get_factors(lon,lat).meridian_convergence,
                   reference_height="10 m assumed, mast height unconfirmed")
    setup(case, 60, site, 0.3, False, 1100, forcing=forcing)
    subprocess.run([sys.executable,str(WIND/"scripts/continue_case.py"),str(case.resolve())],check=True)


if __name__ == "__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive", type=Path)
    cli.add_argument("opas", type=Path)
    cli.add_argument("case", type=Path)
    cli.add_argument("site", choices=SITES)
    args=cli.parse_args()
    col,maz,_=measurements(args.archive,args.opas,1)
    record=choose(col,maz)
    print(json.dumps(record), flush=True)
    make(args.case,args.site,record)
