"""Re-read native fields and pair the calculated wind with the representative hourly observations."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
from pyproj import Proj, Transformer
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2] / "scripts"))
from analyse import field, directions
from solve import WEST, SOUTH
from streamlines import integrate

STATIONS={"dego":(8.33939,44.45176,450),"cadibona":(8.38289,44.33297,385)}
TRANSFORM=Transformer.from_crs(4326,32632,always_xy=True)

def write(path,doc):
    data=(json.dumps(doc,separators=(",",":"),allow_nan=False)+"\n").encode()
    tmp=path.with_suffix(".tmp")
    tmp.write_bytes(data)
    tmp.replace(path)
    return hashlib.sha256(data).hexdigest()

def sample(c,u,ground,measurement,speed_key,bearing_key,name):
    lon,lat,site_z=STATIONS[name]
    E,N=TRANSFORM.transform(lon,lat)
    j,i=int((N-SOUTH)/500),int((E-WEST)/500)
    velocity=u[0,j,i]
    base=float(ground[j:j+2,i:i+2].mean())
    model_speed=float(np.hypot(*velocity[:2]))
    bearing=directions(*velocity[:2],Proj("EPSG:32632").get_factors(lon,lat).meridian_convergence)
    obs_speed=measurement[speed_key]
    obs_bearing=measurement[bearing_key]
    return dict(observed_speed_m_s=obs_speed,model_speed_m_s=round(model_speed,4),
        model_minus_observed_m_s=round(model_speed-obs_speed,4),observed_from_deg=obs_bearing,
        model_from_deg=round(bearing,2) if model_speed>=.5 else None,
        bearing_difference_deg=round((bearing-obs_bearing+180)%360-180,2) if model_speed>=.5 and obs_bearing is not None else None,
        cell_distance_m=round(float(np.hypot(E-WEST-c[0,j,i,0],N-SOUTH-c[0,j,i,1])),1),ground_model_m=round(base,2),
        station_elevation_m=site_z,model_agl_m=round(float(c[0,j,i,2]-base),3))

def run(root,output):
    table=json.loads((HERE.parent/"monthly-regimes.json").read_text())
    output.mkdir(exist_ok=True,parents=True)
    records=[]
    ground_reference=None
    for m in table["months"]:
        for r in m["regimes"]:
            month,rank=m["month"],r["rank"]
            key=f"M{month:02d}-R{rank}"
            row=dict(id=key,month=month,rank=rank,wind_class=r["wind_class"],field_file=None)
            records.append(row)
            ob=r.get("forcing_alternative",r["representative"])
            row["forcing_alternative"]="forcing_alternative" in r
            row["selected_utc_start"]=r["representative"]["utc_start"]
            if ob["cadibona_from_deg"] is None:
                row["status"]="missing_pass_forcing"
                continue
            folder=root/key
            if not (folder/"continuation.txt").is_file():
                row["status"]="pending"
                continue
            config,c,u,g,qa=field(folder)
            assert config["forcing"]["utc"]==ob["utc_start"] and config["forcing"]["speed_m_s"]==ob["cadibona_speed_m_s"]
            assert config["grid"]==[60,60,13] and qa["end_iteration"]==1300
            if ground_reference is None:
                ground_reference=g.copy()
                write(output/"terrain.json",dict(extent_m=30000,n=61,ground_m=g.round(3).tolist(),
                    origin_utm_m=[WEST,SOUTH],horizontal_crs="EPSG:32632",elevation_unit="m"))
            assert np.array_equal(ground_reference,g)
            target=output/(key+".json")
            old = json.loads(target.read_text()) if target.is_file() else {}
            if old.get("velocity_sha256")!=qa["U_sha256"]:
                paths=integrate(c,u,g)
                assert len(paths)>12
                write(target,dict(id=key,paths=paths,velocity_sha256=qa["U_sha256"],
                    point_order="local easting m, local northing m, elevation m, 3D speed m/s",
                    representation="Streamlines integrated in the steady solution; spacing along a line is 40 s at the solved velocity. No release or plume."))
            row.update(status="solved_neutral_wind",field_file=target.name,velocity_sha256=qa["U_sha256"],
                utc_start=ob["utc_start"],net_flux_relative=qa["net_flux_relative"],final_initial_residual=qa["final_initial_residual"],
                termination=qa["simple_termination"],velocity_drift=qa.get("step_comparison"),
                dego=sample(c,u,g,ob,"speed_m_s","from_deg","dego"),
                cadibona=sample(c,u,g,ob,"cadibona_speed_m_s","cadibona_from_deg","cadibona"))
    index=dict(schema=1,cases=records,monthly_dispersion_runs=0,terrain_file="terrain.json",
        assumption="Neutral dry steady RANS. Cadibona hourly speed and bearing prescribed to the inflow at assumed 10 m AGL, roughness 0.3 m. Dego contributes to the selection of representative hours but its wind is not imposed on the solution. Source-free. Actual hourly stability is unknown.")
    write(output/"index.json",index)
    print({k:sum(r["status"]==k for r in records) for k in ("solved_neutral_wind","missing_pass_forcing","pending")},flush=True)
if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("runs", type=Path)
    cli.add_argument("output", type=Path)
    args=cli.parse_args()
    run(args.runs,args.output)
