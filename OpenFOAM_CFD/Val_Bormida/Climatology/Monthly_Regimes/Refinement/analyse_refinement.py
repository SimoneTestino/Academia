"""Audit both native solutions and compare coincident volumes and horizontal sampling planes."""
import hashlib
import json
from pathlib import Path
import re
import sys
import numpy as np
from pyproj import Proj,Transformer
from scipy.interpolate import RegularGridInterpolator
HERE=Path(__file__).resolve().parent
WIND=next(p for p in HERE.parents if (p/"scripts/solve.py").is_file() and (p/"Climatology").is_dir())
sys.path.insert(0,str(WIND / "scripts"))
from analyse import numeric,directions
from cell_conservation import audit as cell_flux

def summaries(delta):
    return dict(mean=float(delta.mean()),rms=float(np.mean(delta**2)**.5),
                p50_absolute=float(np.percentile(abs(delta),50)),p95_absolute=float(np.percentile(abs(delta),95)),
                max_absolute=float(abs(delta).max()))

def read(case,logname):
    meta=json.loads((case/"input.json").read_text())
    n,_,nz=meta["grid"];ground_file=np.load(case/"mesh_input.npz")
    z=ground_file["levels_m"]
    g=ground_file["ground_m"]
    ground=(g[:-1,:-1]+g[1:,:-1]+g[:-1,1:]+g[1:,1:])/4
    planes=(z[:,:-1,:-1]+z[:,1:,:-1]+z[:,:-1,1:]+z[:,1:,1:])/4
    volume=np.diff(planes,axis=0)*meta["cell_m"]**2
    times=sorted(int(p.name) for p in case.iterdir() if p.name.isdigit())
    newest=case/str(times[-1])
    ids=[str(x) for x in times[-2:]]
    uv=[numeric(case/t/"U",vector=True).reshape(nz,n,n,3) for t in ids]
    centres=numeric(newest/"C",vector=True).reshape(nz,n,n,3)
    assert np.isfinite(uv).all()
    # Read physical horizontal cell centres from the native field.
    x=(np.arange(n)+.5)*meta["cell_m"];y=x.copy()
    # OpenFOAM centroid x/y can differ slightly from the nominal cell centre over warped faces.
    # Station interpolation uses nominal horizontal column centres; distances use native centres.
    assert abs(centres[0,:,:,0]-x[None,:]).max()<meta["cell_m"]/20
    assert abs(centres[0,:,:,1]-y[:,None]).max()<meta["cell_m"]/20
    u=uv[1]; d=np.linalg.norm(u-uv[0],axis=3)
    log=(case/logname).read_text()
    residuals=dict((k,float(r)) for k,r in re.findall(r"Solving for (Ux|Uy|Uz|p|k|epsilon), Initial residual = ([\d.eE+-]+)",log))
    scalar=(newest/"phi").read_text().split("boundaryField",1)[1]
    flux=[];un=[]
    for patch,txt in re.findall(r"(west|east|south|north|ground|top)\s*\{([^}]+)\}",scalar):
        if m:=re.search(r"value\s+nonuniform List<scalar>\s+\d+\s*\(([^()]*)\)",txt):
            v=np.fromstring(m[1],sep=" ")
        else:
            assert float(re.search(r"value\s+uniform\s+(\S+);",txt)[1])==0;v=np.array([0.])
        flux.append(float(v.sum()));un.append(float(abs(v).sum()))
    assert len(flux)==6
    drift=summaries(d);drift.update(from_iteration=int(ids[0]),to_iteration=int(ids[1]))
    report={"grid":meta["grid"],"cells":u.size//3,"iterations":int(ids[1]),"converged_by_residuals":"SIMPLE solution converged" in log,
        "final_initial_residual":residuals,"net_boundary_flux_relative":abs(sum(flux))/(sum(un)/2),
        "cell_flux":cell_flux(case),"successive_saved_velocity_vector_change_m_s":drift,
        "solver_log_wall_s":int(re.findall(r"ClockTime = (\d+) s",log)[-1]),
        "source_sha256":{f:hashlib.sha256((newest/f).read_bytes()).hexdigest() for f in ["U","C","phi"]},
        "checkMesh":"Mesh OK." in (case/"log.checkMesh").read_text()}
    assert report["checkMesh"] and report["net_boundary_flux_relative"]<1e-5
    return dict(u=u,c=centres,z=centres[:,:,:,2]-ground,ground=ground,vol=volume,x=x,y=y,meta=meta,report=report)

def plane(run,agl):
    z,u=run["z"],run["u"]
    lo=np.clip((z<=agl).sum(axis=0)-1,0,len(z)-2)
    j,i=np.indices(lo.shape)
    alpha=np.clip((agl-z[lo,j,i])/(z[lo+1,j,i]-z[lo,j,i]),0,1)
    return u[lo,j,i]*(1-alpha[:,:,None])+u[lo+1,j,i]*alpha[:,:,None]

def station(run,v,location):
    lon,lat,obs_speed,obs_deg=location
    e,n=Transformer.from_crs(4326,32632,always_xy=True).transform(lon,lat)
    e-=425000;n-=4906000
    x,y=run["x"],run["y"]
    def entry(vec):
        speed=float(np.linalg.norm(vec[:2]))
        return dict(horizontal_m_s=speed,model_minus_observed_m_s=speed-obs_speed,
                    from_true_deg=directions(*vec[:2],Proj("EPSG:32632").get_factors(lon,lat).meridian_convergence))
    i=int(abs(x-e).argmin());j=int(abs(y-n).argmin())
    return dict(observed_m_s=obs_speed,observed_from_deg=obs_deg,
                nearest_cell_centre_distance_m=float(np.hypot(run["c"][0,j,i,0]-e,run["c"][0,j,i,1]-n)),nearest=entry(v[j,i]),
                bilinear_at_station=entry(RegularGridInterpolator((y,x),v)([[n,e]])[0]))

def run():
    base=WIND/"Climatology/Monthly_Regimes/Neutral_Wind/runs/M01-R1";fine=HERE/"fine250"
    coarse=read(base,"log.simpleFoam");ref=read(fine,"log.mpirun.-np.4.simpleFoam.-parallel")
    report={"regime":"M01-R1","utc":"2022-01-10T16:00Z","coarse":coarse["report"],"fine":ref["report"],
        "physical_domain_km":[30,30],"top_m":2400,"terrain":"Coarse bilinear surface reproduced on all refined vertices",
        "horizontal_support":"Fine vectors area-averaged in each matched 500 m cell at equal heights above the mesh terrain",
        "wind_forcing":ref["meta"]["forcing"],"planes":{},"stations":{}}
    assert coarse["meta"]["forcing"]==ref["meta"]["forcing"] and coarse["meta"]["roughness_m"]==ref["meta"]["roughness_m"]
    report["fine"]["measured_mpi_wall_s"]=float((fine/"mpi-wall-seconds.txt").read_text())
    report["fine"]["mpi_ranks"]=4
    assert "nProcs : 4" in (fine/"log.mpirun.-np.4.simpleFoam.-parallel").read_text()
    report["coarse"]["solver_log_wall_s_initial"]=int(re.findall(r"ClockTime = (\d+) s",(base/"log.simpleFoam.initial").read_text())[-1])
    w=ref["vol"];um=ref["u"];agg=lambda a:a.reshape(13,2,60,2,60,2,*a.shape[3:]).sum(axis=(1,3,5))
    vol=agg(w);np.testing.assert_allclose(vol,coarse["vol"],rtol=1.e-12)
    restricted=agg(um*w[:,:,:,None])/vol[:,:,:,None];d=np.linalg.norm(restricted-coarse["u"],axis=-1)
    report["common_3d_volumes"]={"count":d.size,"fine_to_coarse_volume_weighted_velocity_difference_m_s":summaries(d),
        "volume_weighted_vector_rms_m_s":float(np.sqrt(np.sum(vol*d**2)/vol.sum()))}
    plots={}
    for height in (10,100,300):
        c=plane(coarse,height);f=plane(ref,height)
        restricted=f.reshape(60,2,60,2,3).mean(axis=(1,3))
        cs=np.linalg.norm(c[:,:,:2],axis=2);fs=np.linalg.norm(restricted[:,:,:2],axis=2)
        report["planes"][str(height)]={"horizontal_speed_fine_minus_coarse_m_s":summaries(fs-cs),
            "vector_difference_m_s":summaries(np.linalg.norm(restricted-c,axis=-1)),"samples":cs.size,
            "horizontal_speed_correlation":float(np.corrcoef(cs.ravel(),fs.ravel())[0,1])}
        if height==10:
            for name,location in {"Dego":(8.33939,44.45176,2.,360.),"Colle di Cadibona":(8.38289,44.33297,4.3,315.)}.items():
                report["stations"][name]={"coarse":station(coarse,c,location),"fine":station(ref,f,location)}
            plots.update(coarse=cs,fine=fs,delta=fs-cs)
    (HERE/"verification.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    np.savez_compressed(HERE/"comparison-10m.npz",**plots)
    print(json.dumps({k:report[k] for k in ("stations","planes")},indent=2))
if __name__=="__main__":
    run()
