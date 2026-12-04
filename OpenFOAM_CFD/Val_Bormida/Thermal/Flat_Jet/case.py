"""Generate an idealised warm-air wind-tunnel experiment in OpenFOAM v2512."""
import argparse
import itertools
from pathlib import Path
import shutil

def header(name,cl='dictionary'):
    return f'FoamFile {{ version 2.0; format ascii; class {cl}; object {name}; }}\n'
def write(directory,name,text,cl='dictionary'):
    (directory/name).write_text(header(name,cl)+text)
def make(root,h,active,foam,lid_m=6.,wind=.7,source_K=312.,tracer=False,ambient_K=300.,end_time=30,write_interval=3):
    if end_time <= 0 or write_interval <= 0 or end_time % write_interval:
        raise ValueError("Write interval must divide the positive run duration")
    if not (280 <= ambient_K <= 320 and abs(source_K-ambient_K)/ambient_K <= 0.075):
        raise ValueError("Outside the declared small-temperature-difference experiment")
    if root.exists():raise FileExistsError(root)
    for sub in ('0','system','constant'):(root/sub).mkdir(parents=True,exist_ok=True)
    t=foam/'tutorials/heatTransfer/buoyantBoussinesqPimpleFoam/hotRoom'
    for f in ('fvSchemes','fvSolution'):shutil.copy(t/'system'/f,root/'system'/f)
    # T is solved before the first pressure correction. The initial velocity field
    # crosses the virtual duct walls. Subtract the initial continuity defect in
    # scalar convection to preserve constant ambient temperature at startup.
    schemes=root/'system/fvSchemes'
    content=schemes.read_text()
    assert 'div(phi,T)      Gauss upwind;' in content
    schemes.write_text(content.replace('div(phi,T)      Gauss upwind;', 'div(phi,T)      bounded Gauss upwind;'))
    sol=root/'system/fvSolution'
    content=sol.read_text().replace('solver          PCG;', 'solver          GAMG;\n        smoother        GaussSeidel;')
    sol.write_text(content.replace('preconditioner  DIC;', 'cacheAgglomeration true;'))
    axes=[[0,4.8,5.4,18],[-3,-.3,.3,3],[0,1.8,lid_m]];idx={}
    vertices=[]
    for ijk in itertools.product(*[range(len(a)) for a in axes]):
        idx[ijk]=len(vertices);vertices.append('('+' '.join(str(axes[n][s]) for n,s in enumerate(ijk))+')')
    cell_offsets=[(0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1)]
    faces=[[0,4,7,3],[1,2,6,5],[0,1,5,4],[3,7,6,2],[0,3,2,1],[4,5,6,7]]
    dirs=[(-1,0,0),(1,0,0),(0,-1,0),(0,1,0),(0,0,-1),(0,0,1)]
    patches={n:[] for n in ('inlet','outlet','sides','lid','floor','stack','mouth')};blocks=[]
    solid=(1,1,0)
    for ijk in itertools.product(range(3),range(3),range(2)):
        if ijk==solid:continue
        vs=[idx[tuple(a+b for a,b in zip(ijk,v))] for v in cell_offsets]
        counts=[round((axis[i+1]-axis[i])/h) for i,axis in zip(ijk,axes)]
        assert all(abs(n*h-(a[i+1]-a[i]))<1e-8 for n,a,i in zip(counts,axes,ijk))
        blocks.append('hex ('+' '.join(map(str,vs))+') ('+' '.join(map(str,counts))+') simpleGrading (1 1 1)')
        for k,d in enumerate(dirs):
            other=tuple(a+b for a,b in zip(ijk,d))
            if other==solid:name='mouth' if k==4 else 'stack'
            elif any(s<0 or s>=n for s,n in zip(other,(3,3,2))):name=('inlet','outlet','sides','sides','floor','lid')[k]
            else:continue
            patches[name].append('('+' '.join(str(vs[n]) for n in faces[k])+')')
    patchdict='\n'.join(n+' { type '+('wall' if n in ('floor','stack') else 'patch')+'; faces ('+' '.join(f)+'); }' for n,f in patches.items())
    write(root/'system','blockMeshDict','scale 1;\nvertices ('+'\n'.join(vertices)+');\nblocks ('+'\n'.join(blocks)+');\nedges ();\nboundary ('+patchdict+');\nmergePatchPairs ();\n')
    write(root/'system','controlDict',f'application buoyantBoussinesqPimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime {end_time}; deltaT 0.05; writeControl adjustableRunTime; writeInterval {write_interval}; writeFormat ascii; writePrecision 10; timeFormat general; timePrecision 8; runTimeModifiable false; adjustTimeStep yes; maxCo 0.45; maxDeltaT 0.2;')
    write(root/'constant','g','dimensions [0 1 -2 0 0 0 0]; value (0 0 -9.81);','uniformDimensionedVectorField')
    write(root/'constant','turbulenceProperties','simulationType RAS; RAS { RASModel kEpsilon; turbulence on; printCoeffs on; }')
    write(root/'constant','transportProperties',f'transportModel Newtonian; nu 1.5e-5; beta {1/ambient_K if active else 0}; TRef {ambient_K:g}; Pr 0.71; Prt 0.85;')
    fixed=lambda v:f'type fixedValue; value uniform {v};'
    gradient='type zeroGradient;'
    pgrad='type fixedFluxPressure; rho rhok; value uniform 0;'
    # Specify turbulence at a declared 5% inlet and 5% jet intensity; synthetic test conditions.
    def k_eps(speed,length):
        k=1.5*(0.05*speed)**2
        return k,0.09**0.75*k**1.5/length
    ki,ei=k_eps(wind,.3);kj,ej=k_eps(1.5,.042)
    fields={'U':('[0 1 -1 0 0 0 0]',f'({wind:g} 0 0)',[fixed(f'({wind:g} 0 0)'),f'type inletOutlet; inletValue uniform ({wind:g} 0 0); value uniform ({wind:g} 0 0);','type slip;','type slip;','type noSlip;','type noSlip;',fixed('(0 0 1.5)')]),
            'T':('[0 0 0 1 0 0 0]',f'{ambient_K:g}',[fixed(f'{ambient_K:g}'),f'type inletOutlet; inletValue uniform {ambient_K:g}; value uniform {ambient_K:g};',gradient,gradient,gradient,gradient,fixed(source_K)]),
            'p_rgh':('[0 2 -2 0 0 0 0]','0',[pgrad,fixed(0),gradient,gradient,pgrad,pgrad,pgrad]),
            'p':('[0 2 -2 0 0 0 0]','0',['type calculated; value uniform 0;']*7),
            'k':('[0 2 -2 0 0 0 0]',str(ki),[fixed(ki),gradient,gradient,gradient,'type kqRWallFunction; value uniform 0.001;','type kqRWallFunction; value uniform 0.001;',fixed(kj)]),
            'epsilon':('[0 2 -3 0 0 0 0]',str(ei),[fixed(ei),gradient,gradient,gradient,'type epsilonWallFunction; value uniform 0.001;','type epsilonWallFunction; value uniform 0.001;',fixed(ej)]),
            'nut':('[0 2 -1 0 0 0 0]','0',['type calculated; value uniform 0;']*4+['type nutkWallFunction; value uniform 0;']*2+['type calculated; value uniform 0;']),
            'alphat':('[0 2 -1 0 0 0 0]','0',[gradient]*4+['type alphatJayatillekeWallFunction; Prt 0.85; value uniform 0;']*2+[gradient])}
    if tracer:
        # Independent dilute-gas scalar C/C0. Effective D = nu / Sc + nut / Sct.
        # T uses Pr=.71 and Prt=.85; the scalar is advected by the corrected air flux.
        fields['marker']=('[0 0 0 0 0 0 0]','0',[fixed(0),'type inletOutlet; inletValue uniform 0; value uniform 0;',gradient,gradient,gradient,gradient,fixed(1)])
        with (root/'system/controlDict').open('a') as f:
            f.write('\nfunctions { sampleGas { type scalarTransport; libs (solverFunctionObjects); field marker; schemesField T; alphaD 1.0; alphaDt 1.428571428571; resetOnStartUp false; executeControl timeStep; executeInterval 1; writeControl writeTime; } }\n')
    for n,(units,v,bcs) in fields.items():
        s='\n'.join(p+' { '+bc+' }' for p,bc in zip(patches,bcs,strict=True))
        write(root/'0',n,f'dimensions {units}; internalField uniform {v}; boundaryField {{ {s} }}','volVectorField' if n=='U' else 'volScalarField')

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("step", type=float, choices=(.3, .15, .1))
    parser.add_argument("coupling", choices=("active", "passive"))
    parser.add_argument("foam", type=Path)
    parser.add_argument("--lid-m", type=float, choices=(6., 12.), default=6.)
    parser.add_argument("--wind", type=float, choices=(.4, .7, 1.2), default=.7)
    parser.add_argument("--source-k", type=float, choices=(300., 312.), default=312.)
    parser.add_argument("--ambient-k", type=float, default=300.)
    parser.add_argument("--end-time", type=int, default=30)
    parser.add_argument("--write-interval", type=int, default=3)
    parser.add_argument("--tracer", action="store_true")
    args = parser.parse_args()
    make(args.case, args.step, args.coupling == "active", args.foam, args.lid_m,
         args.wind, args.source_k, args.tracer, args.ambient_k, args.end_time, args.write_interval)
