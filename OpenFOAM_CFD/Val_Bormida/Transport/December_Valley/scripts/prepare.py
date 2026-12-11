"""Generate a passive transport case on the unmodified December valley wind mesh."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import numpy as np

PILOTS = {"ferrania": [445893.014,4912191.419], "cengio": [436998.168,4915606.317]}
EDGES = [0,20,45,80,125,185,265,365,495,650]
SIDES = ("west","east","south","north","ground","top")

def write(path, name, body, kind="dictionary"):
    (path/name).write_text(f"FoamFile {{version 2.0; format ascii; class {kind}; object {name};}}\n"+body+"\n")

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def bracket(centres,coordinate):
    hi = int(np.searchsorted(centres,coordinate));lo=hi-1
    assert 0<=lo<hi<len(centres)
    a = (coordinate-centres[lo])/(centres[hi]-centres[lo])
    return ((lo,1-a),(hi,a))

def prepare(wind, verification, case, location, agl, sc, profile=None):
    cfg = json.loads((wind/'input.json').read_text())
    date = cfg['forcing']['utc']
    row = next(r for r in json.loads(verification.read_text())['rows'] if r['interval_start_utc']==date)
    accepted = row['mazzucca_diagnostics']['U_sha256']
    step=wind/'1300'
    assert digest(step/'U')==accepted and cfg['grid']==[60,60,13] and cfg['bounds_m']==[425000,4906000,455000,4936000]
    case.mkdir(parents=True,exist_ok=False)
    system=case/'system';constant=case/'constant';initial=case/'0'
    for folder in (system,constant,initial):folder.mkdir()
    (constant/'polyMesh').symlink_to((wind/'constant/polyMesh').resolve(),target_is_directory=True)
    for name in ('C','U','nut','phi'):
        (initial/name).symlink_to((step/name).resolve())
    write(system,'controlDict','application valleyTransport; libs (atmosphericModels); startFrom startTime; startTime 0; stopAt endTime; endTime 120; deltaT 1; writeControl timeStep; writeInterval 60; writeFormat ascii; writePrecision 12; writeCompression off; runTimeModifiable no;')
    write(system,'fvSchemes','ddtSchemes {default steadyState;} gradSchemes {default Gauss linear;} divSchemes {default none; div(phi,T) Gauss upwind;} laplacianSchemes {default Gauss linear corrected;} interpolationSchemes {default linear;} snGradSchemes {default corrected;} fluxRequired { default no; T; }')
    write(system,'fvSolution','solvers { T {solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0.01;}} SIMPLE {nNonOrthogonalCorrectors 2;}')
    write(constant,'transportProperties',f'Dm [0 2 -1 0 0 0 0] 1.5e-5; ScT {sc};')
    bc = [f"{p} {{ type inletOutlet; inletValue uniform 0; value uniform 0; }}" if p!='ground' else "ground {type zeroGradient;}" for p in SIDES]
    write(initial,'T','dimensions [0 -3 1 0 0 0 0]; internalField uniform 0; boundaryField {'+' '.join(bc)+'}', 'volScalarField')
    with (case/'log.volumes').open('w') as log:
        subprocess.run(['postProcess','-case',str(case),'-func','writeCellVolumes','-time','0'],stdout=log,stderr=subprocess.STDOUT,check=True)
    v=(initial/'V').read_text();m=re.search(r'internalField\s+nonuniform List<scalar>\s+46800\s*\(([^)]*)\)',v,re.S)
    volumes=np.fromstring(m[1],sep=' ')
    coords = np.fromstring(re.search(r'internalField\s+nonuniform List<vector>\s+46800\s*\((.*?)\n\)\s*;', (initial/'C').read_text(),re.S)[1].replace('(',' ').replace(')',' '),sep=' ').reshape(-1,3)
    ix,iy=np.floor(coords[:,:2]/500).astype(int).T
    order=np.lexsort((coords[:,2],ix,iy))
    grid=order.reshape(60,60,13).transpose(2,0,1)
    assert np.array_equal(ix[grid],np.broadcast_to(np.arange(60)[None,None,:],grid.shape))
    assert np.array_equal(iy[grid],np.broadcast_to(np.arange(60)[None,:,None],grid.shape))
    node=np.load(wind/'mesh_input.npz')['ground_m']
    ground=(node[:-1,:-1]+node[1:,:-1]+node[:-1,1:]+node[1:,1:])/4
    x,y=PILOTS[location]
    def horizontal(easting, northing):
        return [(i,j,wi*wj) for i,wi in bracket(425250+np.arange(60)*500,easting)
                for j,wj in bracket(4906250+np.arange(60)*500,northing)]

    injection = np.array([x,y],dtype=float)
    heights, fractions = [agl], [1.]
    handoff = {}
    if profile is not None:
        from diagnostics import native_centres
        velocity = native_centres(initial/'U',46800)
        crosswind=np.zeros(2)
        for i,j,wij in horizontal(x,y):
            ids=grid[:,j,i]
            for k,wk in bracket(coords[ids,2]-ground[j,i],agl):
                crosswind += wij*wk*velocity[ids[k],:2]
        speed=np.linalg.norm(crosswind)
        if speed < .5:
            raise ValueError('Wind at stack height too weak to orient this reference cross-section')
        profile_meta=json.loads(profile.read_text())
        ref=profile_meta['records'][-1]
        reference_speed=float(profile_meta.get('reference_wind_m_s', 3.0))
        if not np.isfinite(reference_speed) or reference_speed <= 0:
            raise ValueError('Invalid reference crosswind speed')
        heights, fractions = ref['height_m'],ref['flux_fraction']
        if not np.isclose(sum(fractions),1.) or min(fractions)<0:
            raise ValueError('Invalid reference flux profile')
        injection += ref['plane_m']*crosswind/speed
        handoff=dict(reference_sha256=digest(profile),reference_wind_m_s=reference_speed,
                     plane_m=ref['plane_m'],reference_flux_mean_height_agl_m=ref['mean_agl_m'],
                     valley_wind_at_mouth_xy_m_s=crosswind.tolist(),valley_wind_at_mouth_speed_m_s=float(speed))

    weights={}
    for i,j,wij in horizontal(*injection):
        ids=grid[:,j,i]
        z=coords[ids,2]-ground[j,i]
        for h,f in zip(heights,fractions):
            # Flux closer to the ground than the lowest centre enters the lowest cell.
            if h<=z[0]: vertical=[(0,1.)]
            elif h>=z[-1]: vertical=[(len(z)-1,1.)]
            else: vertical=bracket(z,h)
            for k,wk in vertical:
                idx=int(ids[k])
                weights[idx]=weights.get(idx,0.)+float(wij*wk*f)
    assert abs(sum(weights.values())-1)<1e-10
    src=np.zeros(46800)
    for idx,prop in weights.items(): src[idx]=prop/volumes[idx]
    assert abs(src@volumes-1)<1e-10
    body='dimensions [0 -3 0 0 0 0 0]; internalField nonuniform List<scalar> 46800(\n'+'\n'.join(f'{v:.13g}' for v in src)+'\n); boundaryField {'+' '.join(p+' {type zeroGradient;}' for p in SIDES)+'}'
    write(initial,'source',body,'volScalarField')
    meta=dict(site=location,source_xy_m=[x,y],release_agl_m=agl,injection_xy_m=injection.tolist(),heat_transfer=handoff,release_cells=weights,schmidt=sc,interval_utc=date,normalised_source=1,grid=cfg['grid'],bounds_m=cfg['bounds_m'],cell_m=500,iteration_indices=[60,120],field_sha256={k:digest(step/k) for k in ('U','phi','nut','C')},case_id=case.name)
    (case/'input.json').write_text(json.dumps(meta,indent=2)+'\n')

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('wind',type=Path);cli.add_argument('verification',type=Path);cli.add_argument('case',type=Path);cli.add_argument('site',choices=PILOTS)
    cli.add_argument('--height',type=float,default=60);cli.add_argument('--schmidt',type=float,default=.7)
    cli.add_argument("--profile",type=Path)
    a=cli.parse_args();prepare(a.wind,a.verification,a.case,a.site,a.height,a.schmidt,a.profile)
