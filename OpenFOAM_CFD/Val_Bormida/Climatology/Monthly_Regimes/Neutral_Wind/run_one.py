"""One mechanically driven, source-free valley wind sensitivity for a measured hour."""
import argparse
import json
from pathlib import Path
import sys
from pyproj import Proj
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2] / "scripts"))
from solve import setup

if __name__ == "__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("case",type=Path)
    cli.add_argument("month",type=int,choices=range(1,13))
    cli.add_argument("rank",type=int,choices=range(1,4))
    args=cli.parse_args()
    table=json.loads((HERE.parent/"monthly-regimes.json").read_text())
    row=table["months"][args.month-1]["regimes"][args.rank-1]
    obs=row.get("forcing_alternative",row["representative"])
    speed, direction = obs["cadibona_speed_m_s"], obs["cadibona_from_deg"]
    if direction is None or speed is None or speed < .5:
        raise ValueError(f"No measured non-calm pass forcing at {obs['utc_start']}")
    params=dict(station="ME00200",name="Colle di Cadibona",utc=obs["utc_start"],
        from_deg=direction,speed_m_s=speed,latitude=44.33297,longitude=8.38289,
        grid_convergence_deg=Proj("EPSG:32632").get_factors(8.38289,44.33297).meridian_convergence,
        reference_height="10 m assumed; mast height not verified",
        scope="Measured pass wind applied to domain inflow under neutral stratification; air temperature and solar irradiance were observed, thermodynamic forcing excluded.")
    args.case.mkdir(exist_ok=True,parents=True)
    if any(args.case.iterdir()):raise FileExistsError(args.case)
    setup(args.case,60,f"M{args.month:02}-R{args.rank}",.3,False,1100,forcing=params)
