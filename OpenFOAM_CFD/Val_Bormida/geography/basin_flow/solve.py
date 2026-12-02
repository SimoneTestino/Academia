"""Source-free, three-dimensional potential-flow diagnostic over the extended Bormida domain."""
from pathlib import Path
import gzip
import json
import re
import argparse
import os
import subprocess
import numpy as np
from pyproj import Proj
from terrain import HERE, WEST, SOUTH, EAST, NORTH, STEP
FRACTIONS=np.array([0,.007,.018,.036,.065,.105,.165,.245,.35,.48,.64,.82,1])
TOP=4500
FACES={"west":"0 4 7 3","east":"1 2 6 5","south":"0 1 5 4","north":"3 7 6 2","bottom":"0 3 2 1","top":"4 5 6 7"}
def number(path,body,kind='dictionary'):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(f'FoamFile\n{{version 2.0; format ascii; class {kind}; object {path.name};}}\n'+body+'\n')
def run(case,*cmd):
    env=os.environ.copy()
    if env.get('WIND_FOAM_LIBRARY_PATH'):env['DYLD_LIBRARY_PATH']=env['WIND_FOAM_LIBRARY_PATH']
    with (case/('log.'+cmd[0])).open('w') as log:
        subprocess.run(cmd,cwd=case,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
def build(case,record,result_path=None,reference_mesh=None):
    case.mkdir(exist_ok=True,parents=True)
    if any(case.iterdir()):raise FileExistsError(case)
    x,y=EAST-WEST,NORTH-SOUTH
    ground=np.load(HERE/'terrain.npz')['ground_m']
    ny,nx=np.array(ground.shape)-1
    nz=len(FRACTIONS)-1
    verts=" ".join(f'({a} {b} {c})' for c in (0,1) for a,b in [(0,0),(x,0),(x,y),(0,y)])
    patches=" ".join(f'{name} {{type patch; faces (({face}));}}' for name,face in FACES.items())
    number(case/'system/blockMeshDict',f'scale 1; vertices ({verts}); blocks (hex (0 1 2 3 4 5 6 7) ({nx} {ny} {nz}) simpleGrading (1 1 1)); boundary ({patches});')
    number(case/'system/controlDict','application potentialFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1; writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 9; runTimeModifiable false;')
    number(case/'system/fvSchemes','ddtSchemes {default steadyState;} gradSchemes {default Gauss linear;} divSchemes {default none;} laplacianSchemes {default Gauss linear corrected;} interpolationSchemes {default linear;} snGradSchemes {default corrected;} fluxRequired {default no; Phi;}')
    number(case/'system/fvSolution','solvers { Phi {solver GAMG; smoother GaussSeidel; tolerance 1e-10; relTol 0; nCellsInCoarsestLevel 30;} } potentialFlow {nNonOrthogonalCorrectors 15;}')
    f=record['forcing']; bearing=np.radians(f['from_deg']-Proj('EPSG:32632').get_factors(f['longitude'],f['latitude']).meridian_convergence)
    vx,vy=-f['speed_m_s']*np.sin(bearing),-f['speed_m_s']*np.cos(bearing)
    vector=f'({vx:.10g} {vy:.10g} 0)'
    inflow={'west' if vx>0 else 'east','south' if vy>0 else 'north'}
    ub={a:('type slip;' if a in ('top','bottom') else f'type fixedValue; value uniform {vector};' if a in inflow else 'type zeroGradient;') for a in FACES}
    pb={a:('type zeroGradient;' if a in inflow or a in ('top','bottom') else 'type fixedValue; value uniform 0;') for a in FACES}
    for name,value,dim,bc,kind in [('U',vector,'0 1 -1',ub,'volVectorField'),('p','0','0 2 -2',pb,'volScalarField')]:
        number(case/'0'/name, f'dimensions [{dim} 0 0 0 0]; internalField uniform {value}; boundaryField {{'+' '.join(f'{a} {{{b}}}' for a,b in bc.items())+'}',kind)
    if reference_mesh is not None:
        (case/'constant').mkdir()
        (case/'constant/polyMesh').symlink_to(reference_mesh.resolve(), target_is_directory=True)
    else:
        run(case,'blockMesh')
        path=case/'constant/polyMesh/points'; subset=re.compile(r'^\(([-.\de+]+) ([-.\de+]+) ([-.\de+]+)\)$',re.I|re.M)
        def altitude(m):
            a,b,c=map(float,m.groups()); z=ground[round(b/STEP),round(a/STEP)]; k=round(c*nz)
            return f'({a:g} {b:g} {z+(TOP-z)*FRACTIONS[k]:.7f})'
        s,count=subset.subn(altitude,path.read_text());assert count==(nx+1)*(ny+1)*(nz+1),count
        path.write_text(s)
    run(case,'checkMesh')
    qa=(case/'log.checkMesh').read_text()
    if 'Mesh OK.' not in qa: raise ValueError(qa[-2200:])
    run(case,'potentialFoam','-initialiseUBCs','-writephi')
    log=(case/'log.potentialFoam').read_text()
    metrics={k:float(re.search(k+r' = ([\d.eE+-]+)',log)[1]) for k in ('Continuity error','Interpolated velocity error')}
    info=dict(grid=[int(nx),int(ny),nz],cell_count=int(nx*ny*nz),forcing=f,velocity_vector_m_s=[vx,vy,0],solver='OpenCFD v2512 potentialFoam',
              scope='Source-free inviscid irrotational terrain response; no surface drag, buoyancy, turbulence or chemical transport.',metrics=metrics,
              terrain='Copernicus GLO-90 averaged to 500 m, EGM2008.',lid_m=TOP,vertical_fractions=FRACTIONS.tolist())
    (result_path or HERE/'result.json').write_text(json.dumps(info,indent=2)+'\n');print(info['cell_count'],metrics,flush=True)
if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__);cli.add_argument('case',type=Path);cli.add_argument('forcing',type=Path)
    cli.add_argument('--result',type=Path);cli.add_argument('--mesh',type=Path)
    a=cli.parse_args();build(a.case.resolve(),json.loads(a.forcing.read_bytes()),a.result,a.mesh)
