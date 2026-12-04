"""Audit fluxes and cell fields; sample declared levels/stations for display."""
import hashlib,json,re
from pathlib import Path
import numpy as np
from pyproj import Transformer,Proj
from scipy.interpolate import RegularGridInterpolator
from solve import ROOT,WEST,SOUTH,EAST,NORTH,VEC
from weather import weather

def numeric(path,vector=False):
    s=path.read_text().split("boundaryField",1)[0].split("internalField",1)[1]
    if vector:
        return np.array(VEC.findall(s),dtype=float)
    return np.fromstring(s[s.index("(")+1:s.index(")")],sep=" ")

def save(path,data):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(data,ensure_ascii=False,allow_nan=False,separators=(",",":"))+"\n")

def directions(u,v,conv):
    return float((np.degrees(np.arctan2(-u,-v))+conv)%360)

def registry():
    return json.loads((ROOT/"data/processed_data/stations.json").read_text())

def field(case):
    cfg=json.loads((case/"input.json").read_text())
    times=sorted(int(p.name) for p in case.iterdir() if p.name.isdigit())
    result=case/str(times[-1])
    n,_,nz=cfg["grid"]
    z=np.load(case/"mesh_input.npz")["ground_m"]
    c=numeric(result/"C",True).reshape(nz,n,n,3)
    u=numeric(result/"U",True).reshape(nz,n,n,3)
    phi=(result/"phi").read_text().split("boundaryField",1)[1]
    flux={}
    absflux={}
    for side,contents in re.findall(r"(west|east|south|north|ground|top)\s*\{([^}]+)\}",phi):
        m=re.search(r"value\s+nonuniform List<scalar>\s+\d+\s*\(([^()]*)\)",contents)
        vals=np.fromstring(m[1],sep=" ") if m else np.array([float(re.search(r"value\s+uniform\s+(\S+);",contents)[1])])
        flux[side]=float(vals.sum()); absflux[side]=float(np.abs(vals).sum())
    assert len(flux)==6 and np.isfinite(u).all()
    log=(case/"log.simpleFoam").read_text()
    matches=re.findall(r"Solving for (Ux|Uy|Uz|p|k|epsilon), Initial residual = ([\d.eE+-]+)",log)
    residuals=dict((k,float(r)) for k,r in matches)
    match=re.findall(r"continuity errors : sum local = ([\d.eE+-]+), global = ([\d.eE+-]+)",log)[-1]
    ratio=abs(sum(flux.values()))/(sum(absflux.values())/2)
    if ratio>1e-5 or "Mesh OK." not in (case/"log.checkMesh").read_text():raise ValueError(case)
    speed=np.linalg.norm(u,axis=-1)
    diag=dict(checkMesh=True,grid=cfg["grid"],flux_m3_s=flux,net_flux_relative=ratio,
              final_reported_continuity_local=float(match[0]),final_initial_residual=residuals,
              u_speed_range_m_s=[float(speed.min()),float(speed.max())],end_iteration=times[-1],
              simple_termination="residual-control" if "SIMPLE solution converged" in log else "iteration limit",
              U_sha256=hashlib.sha256((result/"U").read_bytes()).hexdigest())
    if len(times)>=3:
        prev=numeric(case/str(times[-2])/"U",True).reshape(u.shape)
        du=np.linalg.norm(u-prev,axis=-1)
        diag["step_comparison"]={"previous":times[-2],"latest":times[-1],"vector_rms_change_m_s":float(np.sqrt(np.mean(du**2))),
                                 "vector_p95_change_m_s":float(np.percentile(du,95)),"max_change_m_s":float(du.max())}
    return cfg,c,u,z,diag

def station_info(cfg,c,u,z):
    n=len(z)-1
    trs=Transformer.from_crs(4326,32632,always_xy=True)
    records=[]
    for name,lo,la,sid,network in registry():
        x,y=trs.transform(lo,la)
        dist=min(x-WEST,EAST-x,y-SOUTH,NORTH-y)
        r={"name":name,"id":sid,"network":network,"longitude":lo,"latitude":la,"inside_domain":bool(dist>=0),
           "edge_distance_m":round(dist,2) if dist>=0 else None}
        if dist>=0:
            row,col=int((y-SOUTH)/cfg["cell_m"]),int((x-WEST)/cfg["cell_m"])
            vector=u[0,row,col]
            nearest=c[0,row,col]
            g=float(z[row:row+2,col:col+2].mean())
            conv=Proj("EPSG:32632").get_factors(lo,la).meridian_convergence
            r.update(sample_xy_utm_m=[float(nearest[0]+WEST),float(nearest[1]+SOUTH)],ground_m=g,sampled_agl_m=float(nearest[2]-g),
                     model_point_offset_m=float(np.hypot(nearest[0]-(x-WEST),nearest[1]-(y-SOUTH))),
                     u_m_s=vector[0],v_m_s=vector[1],w_m_s=vector[2],
                     horizontal_speed_m_s=float(np.hypot(*vector[:2])),from_true_deg=directions(*vector[:2],conv))
        records.append(r)
    return records

def levels(cfg,c,u,z):
    samples=[]
    ground=(z[:-1,:-1]+z[1:,:-1]+z[:-1,1:]+z[1:,1:])/4
    for k in (0,3,7):
        a,b=c[k,2::4,2::4].copy(),u[k,2::4,2::4].copy()
        g=ground[2::4,2::4]
        values=np.concatenate(((a[...,0]+WEST)[...,None],(a[...,1]+SOUTH)[...,None],g[...,None],
                               (a[...,2]-g)[...,None],b),axis=-1)
        samples.append({"level_index":k,"representative_agl_m":round(float(np.median(values[...,3])),1),
                        "vectors":np.round(values.reshape(-1,7),3).tolist()})
    return samples

def main(partial=False):
    obs=weather()
    name_list=["NW_60","SE_60","NW_40_common","SE_40","flat_NW_40","NW_z0_01"]
    if partial:name_list=[k for k in name_list if (ROOT/"runs"/k/"input.json").exists() and list((ROOT/"runs"/k).glob("[1-9]*/C"))]
    fields={}
    qa={}
    samples={}
    channels=[]
    for name in name_list:
        cfg,c,u,z,diag=field(ROOT/"runs"/name)
        fields[name]=(cfg,c,u,z)
        qa[name]=diag
        samples[name]=station_info(cfg,c,u,z)
        if name in ("NW_60","SE_60"):
            channels.append({"id":name,"wind_from_deg":cfg["wind_from_deg"],"sector":cfg["sector"],
                "reference_speed_m_s":cfg["speed_m_s"],"reference_height_m":10,"z0_m":cfg["roughness_m"],
                "levels":levels(cfg,c,u,z),"station_samples":samples[name],"qa":diag})
    if len(channels)<2 and not partial:raise ValueError("two physical cases required")
    if "NW_60" in fields:
        _,c,_,z=fields["NW_60"]
        data={"schema":"skee.wind3d.v1","crs":"EPSG:32632","bounds_m":[WEST,SOUTH,EAST,NORTH],"origin_xy_m":[445000,4910000],
              "units":"coordinates and terrain m, U/V/W in m/s (grid east, grid north, up)","vectors_order":["E","N","ground","AGL","U","V","W"],
              "model":"Source-free steady neutral RANS k-epsilon. Inflow regimes from November observations. Scenario wind, not an hourly forecast.",
              "terrain":{"rows":len(z),"cols":len(z),"bounds_m":[WEST,SOUTH,EAST,NORTH],
                         "order":"south_to_north_west_to_east","height_m":np.round(z.ravel(),2).tolist()},"scenarios":channels}
        save(ROOT/"derived/wind-vectors.json",data)
    report={"cases":qa,"station_samples":samples}
    sensitivity={}
    for a,b,key in [("NW_40_common","NW_60","grid_NW"),("SE_40","SE_60","grid_SE"),("NW_60","NW_z0_01","roughness_NW")]:
        if a not in fields or b not in fields: continue
        def speeds(k):
            return {r["name"]:r["horizontal_speed_m_s"] for r in samples[k] if r["inside_domain"]}
        sa,sb=speeds(a),speeds(b)
        sensitivity[key]={"a":a,"b":b,"station_delta_horizontal_speed_m_s":{name:sb[name]-s for name,s in sa.items()}}
    if "flat_NW_40" in fields:
        cfg,c,u,z=fields["flat_NW_40"]
        zcell=c[:,20,20,2]-z[20,20]
        analytical=cfg["ustar"]/.41*np.log((zcell+cfg["roughness_m"])/cfg["roughness_m"])
        speed=np.linalg.norm(u[:,20,20,:2],axis=1)
        report["flat_centre"]={"height_m":zcell.tolist(),"analytic_log_profile_m_s":analytical.tolist(),
                               "simulated_horizontal_m_s":speed.tolist(),"abs_percent_deviation":(100*abs(speed-analytical)/analytical).tolist()}
    report["sensitivity"]=sensitivity
    save(ROOT/"derived/wind-checks.json",report)

if __name__=="__main__":
    import sys
    main("--partial" in sys.argv)
