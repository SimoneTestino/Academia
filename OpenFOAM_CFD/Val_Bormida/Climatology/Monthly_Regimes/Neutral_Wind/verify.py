"""Independently verify the 36-row manifest, its visual products, coordinate frames and native-field receipts."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import numpy as np
from scipy.interpolate import RegularGridInterpolator
HERE=Path(__file__).resolve().parent

def verify(web,runs):
    dataset=json.loads((web/"index.json").read_text())
    ground=json.loads((web/"terrain.json").read_text())
    terrain=np.asarray(ground["ground_m"])
    assert terrain.shape==(61,61) and ground["origin_utm_m"]==[425000,4906000]
    axis=np.linspace(0,30000,61)
    interpolate=RegularGridInterpolator((axis,axis),terrain)
    weather=json.loads((HERE.parent/"monthly-regimes.json").read_text())
    rows=dataset["cases"]
    assert len(rows)==36 and len({r["id"] for r in rows})==36
    counts={"solved":0,"missing":0}
    total_curves=0
    speeds=[]
    obs=[]
    model=[]
    for row in rows:
        key=row["id"]
        regime=weather["months"][row["month"]-1]["regimes"][row["rank"]-1]
        record=regime.get("forcing_alternative",regime["representative"])
        assert row["selected_utc_start"]==regime["representative"]["utc_start"]
        assert row["forcing_alternative"]==("forcing_alternative" in regime)
        assert key==f'M{row["month"]:02d}-R{row["rank"]}'
        if record["cadibona_from_deg"] is None:
            assert row["status"]=="missing_pass_forcing" and not row["field_file"]
            counts["missing"]+=1
            continue
        assert row["status"]=="solved_neutral_wind" and row["utc_start"]==record["utc_start"]
        assert row["net_flux_relative"]<1.e-5 and set(row["final_initial_residual"]) >= {"p","Ux","Uy","Uz"}
        assert row["velocity_drift"]["latest"]==1300
        assert row["dego"]["observed_speed_m_s"]==record["speed_m_s"]
        model.append(row["dego"]["model_speed_m_s"]);obs.append(record["speed_m_s"])
        assert abs(row["dego"]["model_minus_observed_m_s"]-(model[-1]-obs[-1]))<1.01e-4
        if runs:
            u=runs/key/"1300/U"
            assert hashlib.sha256(u.read_bytes()).hexdigest()==row["velocity_sha256"]
            grid=np.load(runs/key/"mesh_input.npz")["ground_m"]
            assert np.max(np.abs(grid-terrain))<=.00051
        doc=json.loads((web/row["field_file"]).read_text())
        assert doc["id"]==key and doc["velocity_sha256"]==row["velocity_sha256"]
        for path in doc["paths"]:
            p=np.asarray(path["points"])
            assert p.ndim==2 and p.shape[1]==4 and len(p)>=4 and np.isfinite(p).all()
            assert np.all((0<=p[:,:2])&(p[:,:2]<=30000)) and np.all(p[:,3]>=0)
            assert np.min(p[:,2]-interpolate(p[:,[1,0]]))>9.7
            speeds.append(float(p[:,3].max()))
        total_curves+=len(doc["paths"])
        counts["solved"]+=1
    assert counts=={"solved":36,"missing":0} and sum(row["forcing_alternative"] for row in rows)==3
    err=np.asarray(model)-obs
    return dict(**counts,total_regime_rows=len(rows),native_terrain_vertices=int(terrain.size),
        total_streamlines=total_curves,max_path_speed_m_s=max(speeds),
        dego_mean_signed_difference_m_s=float(err.mean()),dego_mean_absolute_difference_m_s=float(np.mean(abs(err))),
        dego_rmse_m_s=float(np.sqrt(np.mean(err**2))),
        dego_median_absolute_difference_m_s=float(np.median(abs(err))),
        weighting="One selected regime-hour per eligible monthly class, equally weighted. This is not a continuous-period validation statistic.",
        pressure_target_met=sum(r["final_initial_residual"]["p"]<1.e-4 for r in rows if r["status"]=="solved_neutral_wind"),
        maximum_net_flux_relative=max(r["net_flux_relative"] for r in rows if r["status"]=="solved_neutral_wind"))
if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__);cli.add_argument("web",type=Path);cli.add_argument("--runs",type=Path)
    cli.add_argument("--report",type=Path);a=cli.parse_args()
    result=verify(a.web,a.runs)
    data=json.dumps(result,indent=2,allow_nan=False)+"\n"
    if a.report:a.report.write_text(data)
    print(data)
