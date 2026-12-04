"""Finite-volume sensible-heat sensitivity over broad terrain patches in a prescribed, native flux field."""
from pathlib import Path
import base64,hashlib,json,re,time
import numpy as np
from scipy import sparse
HERE=Path(__file__).resolve().parent
LAB=HERE.parents[1]
OUT=HERE/"assets"
FLOW=next(p for p in (LAB/"wind/basin_flow",LAB/"Geography/Basin_Flow") if (p/"terrain.npz").is_file())
NATIVE=FLOW/"native"
GEOM=HERE/"geometry/0"
RHO_CP=1.2*1005.
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def get_list(text,length=None):
    m=re.search(rb'\n(\d+)\s*\(([^()]*)\)',text,re.S)
    v=np.fromstring(m[2],sep=" ")
    assert len(v)==int(m[1]) and (length is None or len(v)==length)
    return v
def scalar(path):
    body=path.read_bytes().split(b'boundaryField',1)[0].split(b'internalField',1)[1]
    return get_list(body)
def native_geometry():
    result=json.loads((FLOW/"result.json").read_text())
    nx,ny,nz=result["grid"];n=nx*ny*nz;cellcount=nx*ny
    meta=json.loads((FLOW/"terrain.json").read_text());bounds=meta["bounds_utm32_m"];dx=meta["step_m"]
    c=np.stack([scalar(GEOM/f"C{k}") for k in ('x','y','z')],axis=-1).reshape(nz,ny,nx,3)
    volume=scalar(GEOM/"V")
    ground=np.load(FLOW/"terrain.npz")["ground_m"]
    ground_c=(ground[1:,1:]+ground[1:,:-1]+ground[:-1,1:]+ground[:-1,:-1])/4
    poly=NATIVE/"constant/polyMesh"
    owner=get_list((poly/"owner").read_bytes()).astype(np.int32)
    neighbour=get_list((poly/"neighbour").read_bytes()).astype(np.int32)
    phi_bytes=(NATIVE/"0/phi").read_bytes()
    internal,boundary=phi_bytes.split(b'boundaryField',1)
    phi=get_list(internal.split(b'internalField',1)[1],len(neighbour))
    patches={}
    for name,count,start in re.findall(rb'(west|east|south|north|bottom|top)\s*\{[^}]*?nFaces\s+(\d+);\s*startFace\s+(\d+);',(poly/"boundary").read_bytes(),re.S):
        part=re.search(rb'\b'+name+rb'\s*\{([^}]+)}',boundary)[1].split(b'value',1)[1]
        if b'nonuniform' in part:face=get_list(part,int(count))
        else:face=np.full(int(count),float(re.search(rb'uniform\s+([^;]+);',part)[1]))
        patches[name.decode()]=owner[int(start):int(start)+int(count)],face
    assert np.array_equal(np.sort(patches["bottom"][0]),np.arange(cellcount))
    # True area of each two-triangle bottom quadrilateral in this structured digital surface.
    de=ground[:-1,1:]-ground[:-1,:-1];dn=ground[1:,:-1]-ground[:-1,:-1]
    dn2=ground[1:,1:]-ground[:-1,1:];de2=ground[1:,1:]-ground[1:,:-1]
    area=.5*dx**2*(np.sqrt(1+(de/dx)**2+(dn/dx)**2)+np.sqrt(1+(de2/dx)**2+(dn2/dx)**2))
    nw0,sw0,_,_=bounds
    windows={}
    # Pre-registered centres of 4 km land surface patches, rounded to the native 500 m grid.
    for name,(e,north) in json.loads((HERE/"patches.json").read_text()).items():
        ix=round((e-nw0)/dx);iy=round((north-sw0)/dx)
        surf=np.zeros((ny,nx));surf[iy-4:iy+4,ix-4:ix+4]=2.
        assert (surf>0).sum()==64
        windows[name]=(ix,iy,surf)
    return locals()
def solve(g,h,kz,dt_factor,retain):
    n,nx,ny,nz,dx,volume,area,c,gc,windows=[g[k] for k in ("n","nx","ny","nz","dx","volume","area","c","ground_c","windows")]
    stride=nx*ny
    o=g["owner"][:len(g["neighbour"])];nbr=g["neighbour"];phi=g["phi"]
    src=np.where(phi>=0,o,nbr);dst=np.where(phi>=0,nbr,o);transfer=abs(phi)
    rows=[dst];cols=[src];weights=[transfer]
    diag=-np.bincount(src,weights=transfer,minlength=n)
    # Vertical mixing is relative to each terrain-following column. No prescribed horizontal eddy diffusivity.
    low=np.arange(n-stride,dtype=np.int32);high=low+stride
    conduct=(kz*(dx**2)/np.diff(c[:,:,:,2],axis=0)).ravel()
    rows.extend([low,high]);cols.extend([high,low]);weights.extend([conduct,conduct])
    diag[low]-=conduct;diag[high]-=conduct
    boundary_out=np.zeros(n)
    for indices,q in g["patches"].values():np.add.at(boundary_out,indices,np.maximum(q,0))
    diag-=boundary_out
    exch=np.zeros(n);exch[:stride]=(h/RHO_CP*area).ravel()
    diag-=exch
    ids=np.arange(n,dtype=np.int32)
    rows.append(ids);cols.append(ids);weights.append(diag)
    A=sparse.csr_matrix((np.concatenate(weights),(np.concatenate(rows),np.concatenate(cols))),shape=(n,n))
    # Each row evolves the control-volume mean temperature, all exchanges have opposite shared-face signs.
    A.data*=np.repeat(1/volume,np.diff(A.indptr))
    srcT=np.zeros((n,2))
    for j,key in enumerate(windows):srcT[:stride,j]=windows[key][2].ravel()
    S=(exch/volume)[:,None]*srcT
    X=np.zeros_like(S);terms=np.zeros((3,2));snapshots={k:[] for k in windows}
    checkpoints=(0,600,1200,1800)
    steps_per_gap=int(np.ceil(600/(dt_factor/np.max(-diag/volume))));dt=600/steps_per_gap
    check=[];elapsed=time.perf_counter()
    for step in range(3*steps_per_gap+1):
        if step%steps_per_gap==0:
            t=round(step*dt);storage=(volume@X)*RHO_CP
            error=storage-(terms[0]-terms[1]-terms[2])
            rel=error/np.maximum(terms[0],1)
            assert np.max(abs(rel))<2.e-8 and X.min()>-1.e-10 and X.max()<2.00001
            check.append(dict(t_s=t,peak_delta_degC=X.max(axis=0).tolist(),stored_J=storage.tolist(),supplied_surface_J=terms[0].tolist(),
                              returned_to_ground_J=terms[1].tolist(),outward_air_J=terms[2].tolist(),relative_energy_error=rel.tolist()))
            if retain:
                for j,(key,(ix,iy,mask)) in enumerate(windows.items()):
                    cut=X[:,j].reshape(nz,ny,nx)[:,iy-6:iy+6,ix-6:ix+6].astype("<f4")
                    snapshots[key].append(dict(seconds=t,shape_zyx=list(cut.shape),delta_degC_f32_base64=base64.b64encode(cut.tobytes()).decode(),
                                  cut_max_degC=float(cut.max()),full_domain_max_degC=float(X[:,j].max())))
            if t==1800:break
        # SSP-RK2. Each step uses the matching trapezoid for the FV boundary energy terms.
        predictor=X+dt*(A@X+S)
        average=.5*(X+predictor)
        X=.5*X+.5*(predictor+dt*(A@predictor+S))
        flux=exch[:stride,None]*(srcT[:stride]-average[:stride])*RHO_CP
        terms[0]+=dt*np.maximum(flux,0).sum(axis=0);terms[1]+=dt*np.maximum(-flux,0).sum(axis=0)
        terms[2]+=dt*(boundary_out@average)*RHO_CP
    return dict(h_W_m2_K=h,Kvertical_m2_s=kz,dt_s=dt,total_steps=3*steps_per_gap,seconds_wall=time.perf_counter()-elapsed,
                positivity_number=float(np.max(-diag/volume)*dt),checkpoints=check),snapshots
def save(p,v):p.write_text(json.dumps(v,allow_nan=False,separators=(",",":"))+"\n")
def main():
    OUT.mkdir(exist_ok=True)
    g=native_geometry();ref,snaps=solve(g,8.,3.,.72,True)
    cases={}
    for key,(ix,iy,mask) in g['windows'].items():
        sl=np.s_[:,iy-6:iy+6,ix-6:ix+6];cc=g['c'][sl].copy();cc[:,:,:,0]+=g['bounds'][0];cc[:,:,:,1]+=g['bounds'][1]
        ground=g['ground'][iy-6:iy+7,ix-6:ix+7]
        rect=[g['bounds'][0]+(ix-6)*g['dx'],g['bounds'][1]+(iy-6)*g['dx'],g['bounds'][0]+(ix+6)*g['dx'],g['bounds'][1]+(iy+6)*g['dx']]
        case=dict(id=key,bounds_epsg32632_m=rect,ground_vertex_m=ground.round(3).tolist(),terrain_vertices_shape_yx=list(ground.shape),
                  ground_cell_m=g['ground_c'][iy-6:iy+6,ix-6:ix+6].round(3).tolist(),horizontal_step_m=g['dx'],
                  z_centres_m=cc[:,:,:,2].round(3).tolist(),native_shape_zyx=list(cc.shape[:3]),
                  centre_xy_offset_m={'x':(cc[:,:,:,0]-rect[0]).round(3).tolist(),'y':(cc[:,:,:,1]-rect[1]).round(3).tolist()},
                  heated_ground_mask_yx=(mask[iy-6:iy+6,ix-6:ix+6]>0).astype(int).tolist(),
                  heated_surface_area_m2=float(g['area'][mask>0].sum()),frames=snaps[key])
        target=OUT/(key+'.json');save(target,case)
        cases[key]=dict(file=target.name,sha256=sha(target),native_shape_zyx=list(cc.shape[:3]),bounds_epsg32632_m=rect,
                         heated_plan_area_m2=16000000,heated_surface_area_m2=case['heated_surface_area_m2'])
    metadata=dict(schema=1,crs="EPSG:32632",elevation="Copernicus GLO-90 DSM, EGM2008 orthometric metres",
        quantity="Air temperature anomaly relative to initially uniform air and unheated ground, degree Celsius",
        solver="OpenCFD v2512 potentialFoam conservative face flux; explicit finite-volume sensible-heat equation, upwind advection, vertical exchange, SSP-RK2",
        physical_scope="Idealised broad 4 km x 4 km ground warming. No elevated outlet, airborne substance or emissions. Fixed-wind, one-way response.",
        common_colour_scale_degC=[0,float(np.ceil(max(ref['checkpoints'][-1]['peak_delta_degC'])*10)/10)],times_s=[0,600,1200,1800],initial_air_anomaly_degC=0,
        surface_anomaly_degC=2.,surface_exchange_W_m2_K=8.,air_volumetric_heat_capacity_J_m3_K=RHO_CP,vertical_eddy_diffusivity_m2_s=3.,
        wind_utc=g['result']['forcing']['utc'],wind_from_true_deg=g['result']['forcing']['from_deg'],wind_ref_m_s=g['result']['forcing']['speed_m_s'],
        native_face_flux_sha256=sha(NATIVE/"0/phi"),native_cells=g['n'],wind_domain_bounds_epsg32632_m=g['bounds'],
        geometry="Full domain 500 m × 12 terrain-following layers; each delivered local 3D subset spans 6 × 6 km and all 12 layers.",
        assumptions="Illustrative exchange coefficient and mixing, unmeasured surface temperatures, uniform neutral wind idealisation; horizontal momentum does not respond to surface heating.",
        cases=cases,primary=ref)
    save(OUT/'index.json',metadata)
    for h,kz,fac,name in [(4.,3.,.72,'half_exchange'),(8.,6.,.72,'double_vertical_mixing'),(8.,3.,.36,'half_time_step')]:
        sensitivity,_=solve(g,h,kz,fac,False)
        metadata.setdefault('sensitivity',{})[name]=sensitivity
        save(OUT/'index.json',metadata)
    print([(k,v['frames'][-1]['cut_max_degC']) for k,v in ((k,json.loads((OUT/v['file']).read_text())) for k,v in cases.items())],flush=True)
if __name__=="__main__":main()
