"""Generate a passive transport case on the unmodified December valley wind mesh."""
import argparse
import hashlib
import json
from pathlib import Path
import os
import subprocess
import numpy as np

PILOTS = {"ferrania": [445893.014,4912191.419], "cengio": [436998.168,4915606.317]}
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
    return prepare_on_grid(wind,step,case,location,agl,sc,profile)


def prepare_on_grid(wind,step,case,location,agl,sc,profile=None,coordinates=None,volumes_file=None):
    """Prepare a separate transport run on a verified, square-horizontal-cell terrain mesh."""
    from diagnostics import field,native_centres
    cfg=json.loads((wind/'input.json').read_text())
    date=cfg['forcing']['utc']
    nx,ny,nz=cfg['grid']
    cell=cfg['cell_m']
    west,south,east,north=cfg['bounds_m']
    count=nx*ny*nz
    if not (cell>0 and east-west==cell*nx and north-south==cell*ny):
        raise ValueError('Grid dimensions disagree with the metric bounding box')
    case.mkdir(parents=True,exist_ok=False)
    system=case/'system';constant=case/'constant';initial=case/'0'
    for folder in (system,constant,initial):folder.mkdir()
    (constant/'polyMesh').symlink_to((wind/'constant/polyMesh').resolve(),target_is_directory=True)
    for name in ('C','U','nut','phi'):
        (initial/name).symlink_to((coordinates if name=='C' and coordinates is not None else step/name).resolve())
    write(system,'controlDict','application valleyTransport; libs (atmosphericModels); startFrom startTime; startTime 0; stopAt endTime; endTime 120; deltaT 1; writeControl timeStep; writeInterval 60; writeFormat ascii; writePrecision 12; writeCompression off; runTimeModifiable no;')
    write(system,'fvSchemes','ddtSchemes {default steadyState;} gradSchemes {default Gauss linear;} divSchemes {default none; div(phi,T) Gauss upwind;} laplacianSchemes {default Gauss linear corrected;} interpolationSchemes {default linear;} snGradSchemes {default corrected;} fluxRequired { default no; T; }')
    write(system,'fvSolution','solvers { T {solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0.01;}} SIMPLE {nNonOrthogonalCorrectors 2;}')
    write(constant,'transportProperties',f'Dm [0 2 -1 0 0 0 0] 1.5e-5; ScT {sc};')
    bc = [f"{p} {{ type inletOutlet; inletValue uniform 0; value uniform 0; }}" if p!='ground' else "ground {type zeroGradient;}" for p in SIDES]
    write(initial,'T','dimensions [0 -3 1 0 0 0 0]; internalField uniform 0; boundaryField {'+' '.join(bc)+'}', 'volScalarField')
    if volumes_file is None:
        with (case/'log.volumes').open('w') as log:
            env=os.environ.copy()
            if env.get('WIND_FOAM_LIBRARY_PATH'):
                env['DYLD_LIBRARY_PATH']=env['WIND_FOAM_LIBRARY_PATH']
            subprocess.run(['postProcess','-case',str(case),'-func','writeCellVolumes','-time','0'],stdout=log,stderr=subprocess.STDOUT,check=True,env=env)
    else:
        (initial/'V').symlink_to(volumes_file.resolve())
    volumes=field((initial/'V').read_text(),'internalField',count)
    coords=native_centres(initial/'C',count)
    ix,iy=np.floor(coords[:,:2]/cell).astype(int).T
    order=np.lexsort((coords[:,2],ix,iy))
    grid=order.reshape(ny,nx,nz).transpose(2,0,1)
    assert np.array_equal(ix[grid],np.broadcast_to(np.arange(nx)[None,None,:],grid.shape))
    assert np.array_equal(iy[grid],np.broadcast_to(np.arange(ny)[None,:,None],grid.shape))
    node=np.load(wind/'mesh_input.npz')['ground_m']
    ground=(node[:-1,:-1]+node[1:,:-1]+node[:-1,1:]+node[1:,1:])/4
    x,y=PILOTS[location]
    def horizontal(easting, northing):
        return [(i,j,wi*wj) for i,wi in bracket(west+(np.arange(nx)+.5)*cell,easting)
                for j,wj in bracket(south+(np.arange(ny)+.5)*cell,northing)]

    injection = np.array([x,y],dtype=float)
    heights, fractions = [agl], [1.]
    handoff = {}
    if profile is not None:
        velocity = native_centres(initial/'U',count)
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
    src=np.zeros(count)
    for idx,prop in weights.items(): src[idx]=prop/volumes[idx]
    assert abs(src@volumes-1)<1e-10
    body=f'dimensions [0 -3 0 0 0 0 0]; internalField nonuniform List<scalar> {count}(\n'+'\n'.join(f'{v:.13g}' for v in src)+'\n); boundaryField {'+' '.join(p+' {type zeroGradient;}' for p in SIDES)+'}'
    write(initial,'source',body,'volScalarField')
    meta=dict(site=location,source_xy_m=[x,y],release_agl_m=agl,injection_xy_m=injection.tolist(),heat_transfer=handoff,release_cells=weights,schmidt=sc,interval_utc=date,normalised_source=1,grid=cfg['grid'],bounds_m=cfg['bounds_m'],cell_m=cell,iteration_indices=[60,120],field_sha256={k:digest(initial/k) for k in ('U','phi','nut','C')},case_id=case.name)
    (case/'input.json').write_text(json.dumps(meta,indent=2)+'\n')

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('wind',type=Path);cli.add_argument('verification',type=Path);cli.add_argument('case',type=Path);cli.add_argument('site',choices=PILOTS)
    cli.add_argument('--height',type=float,default=60);cli.add_argument('--schmidt',type=float,default=.7)
    cli.add_argument("--profile",type=Path)
    a=cli.parse_args();prepare(a.wind,a.verification,a.case,a.site,a.height,a.schmidt,a.profile)
