"""Integrate the same seeds and the same RK2 step through each of the two native vector grids."""
import json
from pathlib import Path
import numpy as np
from scipy.stats import qmc
from analyse_refinement import HERE, WIND, read

class Flow:
    def __init__(self,data):
        self.u=np.moveaxis(data["u"],0,2)
        self.centres=np.moveaxis(data["c"][:,:,:,2],0,2)
        self.ground=np.load(data["case"]/"mesh_input.npz")["ground_m"]
        self.dx=data["meta"]["cell_m"]
    def bilinear(self,grid,xy,offset):
        pos=np.clip(xy/self.dx-offset,0,grid.shape[0]-1-1.e-9)
        ij=np.floor(pos).astype(int); i,j=ij.T; a,b=(pos-ij).T
        shape=(len(i),)+(1,)*(grid.ndim-2)
        return sum(grid[j+dj,i+di]*w.reshape(shape) for dj,di,w in
                   [(0,0,(1-a)*(1-b)),(0,1,a*(1-b)),(1,0,(1-a)*b),(1,1,a*b)])
    def velocity(self,p):
        c=self.bilinear(self.centres,p[:,:2],.5);v=self.bilinear(self.u,p[:,:2],.5)
        i=np.arange(len(p));k=np.clip((c<=p[:,2,None]).sum(axis=1)-1,0,c.shape[1]-2)
        a=np.clip((p[:,2]-c[i,k])/(c[i,k+1]-c[i,k]),0,1)[:,None]
        return v[i,k]*(1-a)+v[i,k+1]*a

def trace(flow,seeds):
    series=[]
    for sign in (-1,1):
        p=seeds.copy();alive=np.ones(len(p),dtype=bool);half=[p.copy()]
        dt=sign*10
        for step in range(240):
            p=p+dt*flow.velocity(p+.5*dt*flow.velocity(p))
            alive&=(p[:,:2]>=10).all(axis=1)&(p[:,:2]<=29990).all(axis=1)
            alive&=(p[:,2]>flow.bilinear(flow.ground,p[:,:2],0)+10)&(p[:,2]<2390)
            if (step+1)%4==0: half.append(np.where(alive[:,None],p,np.nan))
        series.append(np.asarray(half))
    result=[];both=np.concatenate((series[0][:0:-1],series[1]),axis=0)
    for i,seed in enumerate(seeds):
        p=both[:,i];p=p[np.isfinite(p).all(axis=1)]
        if len(p)<2:continue
        speed=np.linalg.norm(flow.velocity(p),axis=1)
        result.append(dict(seed_id=i,points=np.column_stack((p.round(2),speed.round(4))).tolist()))
    return result

def main():
    report=json.loads((HERE/"verification.json").read_text())
    fields={}
    for name,case,log in [("500",WIND/"climatology/monthly_regimes/neutral_wind/runs/M01-R1","log.simpleFoam"),
                          ("250",HERE/"fine250","log.mpirun.-np.4.simpleFoam.-parallel")]:
        d=read(case,log);d["case"]=case;fields[name]=Flow(d)
    s=qmc.Halton(d=3,scramble=True,seed=182).random(44);xy=(s[:,:2]*.94+.03)*30000
    z=fields["500"].bilinear(fields["500"].ground,xy,0)+55+s[:,2]**1.5*450
    seeds=np.column_stack((xy,z))
    for f in fields.values():np.testing.assert_allclose(f.bilinear(f.ground,xy,0)+55+s[:,2]**1.5*450,z,atol=1.e-8)
    out={"utm_origin":[425000,4906000],"crs":"EPSG:32632","seeds_local_m":seeds.round(4).tolist(),
        "point_order":"local easting m, local northing m, absolute elevation m, 3D speed m/s",
        "scope":"Neutral wind, no source. RK2 ±10 s; retained path vertices 40 s apart.",
        "cases":{k:{"paths":trace(v,seeds),"native_U_sha256":report["coarse" if k=="500" else "fine"]["source_sha256"]["U"]} for k,v in fields.items()}}
    for field in out["cases"].values():assert len(field["paths"])==44
    (HERE/"paths.json").write_text(json.dumps(out,separators=(",",":"),allow_nan=False)+"\n")
if __name__=="__main__":main()
