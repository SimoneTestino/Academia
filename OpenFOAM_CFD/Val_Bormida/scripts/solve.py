"""Steady neutral RANS over the 30 km terrain window. Wind only, with no emission field."""
import argparse,hashlib,json,math,re,subprocess,os
from pathlib import Path
import numpy as np
import rasterio
from rasterio.enums import Resampling
from rasterio.windows import from_bounds
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import gaussian_filter, distance_transform_edt
from weather import ROOT,weather

WEST,SOUTH,EAST,NORTH=425000,4906000,455000,4936000
WIDTH=EAST-WEST
TOP=2400.
# First ten faces are at fixed AGL, four further layers flatten towards the model lid.
LOWER=np.array([0,20,45,80,125,185,265,365,495,650],float)
UPPER_FRACTION=np.array([.18,.40,.68,1.0])
LAYERS=len(LOWER)+len(UPPER_FRACTION)-1
KAPPA=.41
CMU=.09
VEC=re.compile(r"^\(([-+\.\deE]+) ([-+\.\deE]+) ([-+\.\deE]+)\)$",re.M)
def native(case,cmd):
    with (case/("log."+".".join(cmd).replace("/","_"))).open("w") as out:
        env=os.environ.copy()
        if lib:=env.get("WIND_FOAM_LIBRARY_PATH"):
            env["DYLD_LIBRARY_PATH"]=lib
        p=subprocess.run(cmd,cwd=case,env=env,stdout=out,stderr=subprocess.STDOUT)
    if p.returncode:raise RuntimeError(f"{case.name}: {cmd}")

def write(case,path,body,cls="dictionary"):
    p=case/path;p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(f"FoamFile\n{{version 2.0; format ascii; class {cls}; object {p.name};}}\n"+body+"\n")

def heights(n,flat,terrain_sigma_m=None):
    data=ROOT/"data/processed_data/overview_100m.tif"
    step=WIDTH/n
    sigma = step / 2 if terrain_sigma_m is None else float(terrain_sigma_m)
    if not math.isfinite(sigma) or sigma < 0:
        raise ValueError("Terrain smoothing sigma must be a nonnegative distance in metres")
    # Extract a halo, smooth in physical metres, sample at the actual vertices.
    with rasterio.open(data) as d:
        box=(WEST-1000,SOUTH-1000,EAST+1000,NORTH+1000)
        w=from_bounds(*box,d.transform)
        raw=d.read(1,window=w,masked=True)
        valid=~raw.mask
        # Only 65 voids in the 32 km halo; record support distances and avoid extrapolation over long gaps.
        distances,nearest=distance_transform_edt(~valid,return_indices=True)
        max_gap=float(distances.max()*100)
        assert max_gap <= 650,max_gap
        filled=np.where(valid,raw.data,raw.data[tuple(nearest)])
        val=gaussian_filter(filled.astype(float),sigma/100,mode="nearest")
        weight=gaussian_filter(valid.astype(float),sigma/100,mode="nearest")
        h=val
        ys=np.arange(h.shape[0])*100+box[1]+50
        xs=np.arange(h.shape[1])*100+box[0]+50
        yf,xf=np.mgrid[SOUTH:NORTH:complex(n+1),WEST:EAST:complex(n+1)]
        coords=np.stack((yf,xf),axis=-1)
        z=RegularGridInterpolator((ys,xs),h[::-1])(coords)
        weights=RegularGridInterpolator((ys,xs),weight[::-1])(coords)
        assert np.isfinite(z).all()
    if flat:z.fill(350)
    return z,{"source":data.name,"sha256":hashlib.sha256(data.read_bytes()).hexdigest(),
              "missing_100m_cells_in_halo":int((~valid).sum()),"max_gap_to_nearest_source_m":max_gap,"min_observed_kernel_support":float(weights.min()),"nodes_below_75pct_kernel_support":int((weights<.75).sum()),"gaussian_sigma_m":sigma,"flat_test":flat}

def float_list(values,arity):
    if arity==3:
        rows=["("+" ".join(f"{n:.9g}" for n in row)+")" for row in values]
    else:rows=[f"{v:.9g}" for v in values]
    return "nonuniform List<"+("vector" if arity==3 else "scalar")+f">\n{len(values)}\n(\n"+"\n".join(rows)+"\n)"
def setup(case,n,sector,z0,flat,iterations,forcing=None,terrain_sigma_m=None,domain=None,shared_mesh=None,prepare_only=False):
    if forcing is None:
        obs = weather()
        speed = obs["sectors"][sector]["speed_median"]
        deg = obs["sectors"][sector]["from_circular_mean_deg"]
        convergence = obs["grid_convergence_at_station_deg"]
    else:
        speed = forcing["speed_m_s"]
        deg = forcing["from_deg"]
        convergence = forcing["grid_convergence_deg"]
        if not (math.isfinite(speed) and speed >= 0.5 and 0 < deg <= 360 and math.isfinite(convergence)):
            raise ValueError("A valid non-calm measured forcing is required")
    bearing=np.radians(deg-convergence)
    direction=np.array([-np.sin(bearing),-np.cos(bearing),0])
    ust=speed*KAPPA/np.log((10+z0)/z0)
    if domain is None:
        ground,receipt=heights(n,flat,terrain_sigma_m)
        bounds,lid=[WEST,SOUTH,EAST,NORTH],TOP
    else:
        ground,receipt=domain["ground"],domain["receipt"]
        bounds,lid=domain["bounds"],domain["lid_m"]
    ny,nx=np.array(ground.shape)-1
    width,height=bounds[2]-bounds[0],bounds[3]-bounds[1]
    if width/nx != height/ny or np.max(ground)+LOWER[-1] >= lid:
        raise ValueError("Expected square horizontal cells and a positive upper layer")
    levels=np.concatenate((ground[None]+LOWER[:,None,None],
                            (ground+LOWER[-1])[None]+UPPER_FRACTION[:,None,None]*(lid-LOWER[-1]-ground)[None]),axis=0)
    np.savez_compressed(case/"mesh_input.npz",ground_m=ground,levels_m=levels)
    vec=f"(0 0 0) ({width} 0 0) ({width} {height} 0) (0 {height} 0) (0 0 1) ({width} 0 1) ({width} {height} 1) (0 {height} 1)"
    patch={"west":"(0 4 7 3)","east":"(1 2 6 5)","south":"(0 1 5 4)","north":"(3 7 6 2)","ground":"(0 3 2 1)","top":"(4 5 6 7)"}
    bd=" ".join(f"{k} {{type {'wall' if k=='ground' else 'patch'}; faces ({v});}}" for k,v in patch.items())
    write(case,"system/blockMeshDict",f"scale 1; vertices ({vec}); blocks (hex (0 1 2 3 4 5 6 7) ({nx} {ny} {LAYERS}) simpleGrading (1 1 1)); boundary ({bd});")
    write(case,"system/controlDict",f"""application simpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime {iterations}; deltaT 1;
writeControl timeStep; writeInterval {iterations}; purgeWrite 1; writeFormat ascii; writePrecision 9;
runTimeModifiable false; libs (atmosphericModels);""")
    write(case,"system/fvSchemes","""ddtSchemes {default steadyState;}
gradSchemes { default cellLimited Gauss linear 1; }
divSchemes {default none; div(phi,U) bounded Gauss upwind; div(phi,k) bounded Gauss upwind; div(phi,epsilon) bounded Gauss upwind;
div((nuEff*dev2(T(grad(U))))) Gauss linear;}
laplacianSchemes {default Gauss linear limited 0.5;}
interpolationSchemes {default linear;}
snGradSchemes {default limited 0.5;}
wallDist {method meshWave;}""")
    write(case,"system/fvSolution","""solvers {
p {solver GAMG; smoother GaussSeidel; tolerance 1e-8; relTol 0.05;}
"(U|k|epsilon)" {solver smoothSolver; smoother symGaussSeidel; tolerance 1e-9; relTol 0.05;}}
SIMPLE { nNonOrthogonalCorrectors 1; consistent no; residualControl {p 0.0001; U 0.0001; k 0.0002; epsilon 0.0002;} }
relaxationFactors {fields {p 0.25;} equations {U 0.6;k 0.5;epsilon 0.5;}}""")
    write(case,"constant/transportProperties","transportModel Newtonian; nu [0 2 -1 0 0 0 0] 1.5e-5;")
    write(case,"constant/turbulenceProperties","simulationType RAS; RAS {RASModel kEpsilon; turbulence on; printCoeffs on; kEpsilonCoeffs {Cmu 0.09; C1 1.44; C2 1.92; sigmaEps 1.11;}}")
    if shared_mesh is not None:
        with np.load(shared_mesh/"mesh_input.npz") as previous:
            if not np.array_equal(previous["levels_m"],levels):
                raise ValueError("Shared mesh vertices differ")
        (case/"constant/polyMesh").symlink_to((shared_mesh/"constant/polyMesh").resolve(),target_is_directory=True)
        for log in ["log.blockMesh","log.checkMesh"]:
            (case/log).symlink_to((shared_mesh/log).resolve())
    else:
        native(case,["blockMesh"])
        pts_file=case/"constant/polyMesh/points"
        def moved(m):
            x,y,z=map(float,m.groups())
            i,j,k=round(x*nx/width),round(y*ny/height),round(z*LAYERS)
            return f"({x} {y} {levels[k,j,i]:.8f})"
        s,num=VEC.subn(moved,pts_file.read_text())
        assert num==(nx+1)*(ny+1)*(LAYERS+1)
        pts_file.write_text(s)
        native(case,["checkMesh"])
        meshlog=(case/"log.checkMesh").read_text()
        if "Mesh OK." not in meshlog: raise ValueError(meshlog[-1400:])
    # Face-owner order is read explicitly; no assumptions about patch ordering.
    poly=case/"constant/polyMesh"
    patches={k:(int(a),int(b)) for k,a,b in re.findall(r"(west|east|south|north|ground|top)\s*\{[^}]*?nFaces\s+(\d+);\s*startFace\s+(\d+);",(poly/"boundary").read_text(),re.S)}
    own_string=(poly/"owner").read_text()
    own=np.array(re.search(r"\n\d+\s*\(([^()]*)\)",own_string,re.S)[1].split(),dtype=int)
    node_c=(levels[:,:-1,:-1]+levels[:,1:,:-1]+levels[:,:-1,1:]+levels[:,1:,1:])/4
    agl=((node_c[1:]+node_c[:-1])/2-node_c[0]).ravel()
    kval=ust**2/np.sqrt(CMU)
    def profile(h):
        return {"U":(ust/KAPPA*np.log((h+z0)/z0))[:,None]*direction,
                "k":np.full(h.shape,kval),"epsilon":ust**3/(KAPPA*(h+z0))}
    profile_all=profile(agl)
    inlets=({"west"} if direction[0]>0 else {"east"}) | ({"south"} if direction[1]>0 else {"north"})
    dims={"U":"0 1 -1","k":"0 2 -2","epsilon":"0 2 -3","p":"0 2 -2","nut":"0 2 -1"}
    for f,dim in dims.items():
        arity=3 if f=="U" else 1
        internal=float_list(profile_all[f],arity) if f in profile_all else "uniform 0"
        patch_fields=[]
        for side in patch:
            if side=="ground":
                cond={"U":"type noSlip;","k":f"type kqRWallFunction; value uniform {kval};",
                      "epsilon":"type epsilonWallFunction; value uniform 0.001;",
                      "p":"type zeroGradient;","nut":f"type atmNutkWallFunction; boundNut false; z0 uniform {z0}; value uniform 0;"}[f]
            elif side=="top":
                cond={"U":"type slip;","k":"type zeroGradient;","epsilon":"type zeroGradient;","p":"type zeroGradient;","nut":"type calculated; value uniform 0;"}[f]
            elif f=="nut":cond="type calculated; value uniform 0;"
            elif f=="p":cond="type zeroGradient;" if side in inlets else "type fixedValue; value uniform 0;"
            else:
                count,start=patches[side]
                values=float_list(profile_all[f][own[start:start+count]],arity)
                cond=("type fixedValue; value "+values+";") if side in inlets else ("type inletOutlet; inletValue "+values+"; value "+values+";")
            patch_fields.append(f"{side} {{ {cond} }}")
        write(case,"0/"+f,f"dimensions [{dim} 0 0 0 0]; internalField {internal}; boundaryField {{\n"+"\n".join(patch_fields)+"\n}", "volVectorField" if f=="U" else "volScalarField")
    config={"sector":sector,"wind_from_deg":deg,"speed_m_s":speed,"ustar":ust,"roughness_m":z0,"reference_height_m":10,
            "grid":[int(nx),int(ny),LAYERS],"cell_m":width/nx,"bounds_m":bounds,"lid_absolute_m":lid,"solver":"simpleFoam v2512",
            "model":"steady dry neutral incompressible RANS k-epsilon, no emissions","ground":receipt,"inlet_sides":sorted(inlets)}
    if forcing is not None:
        config["forcing"] = forcing
    (case/"input.json").write_text(json.dumps(config,indent=2)+"\n")
    if prepare_only:
        return config
    native(case,["simpleFoam"])
    native(case,["postProcess","-func","writeCellCentres","-latestTime"])
    return config

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case",type=Path);parser.add_argument("--n",type=int,required=True)
    parser.add_argument("--sector",choices=["NW","SE","N"],required=True)
    parser.add_argument("--z0",type=float,default=.3);parser.add_argument("--flat",action="store_true")
    parser.add_argument("--iterations",type=int,default=800)
    args=parser.parse_args()
    if args.n < 2 or args.iterations < 1 or args.z0 <= 0:
        parser.error("n must exceed 1 and iterations and z0 must be positive")
    args.case.mkdir(parents=True,exist_ok=True)
    if any(args.case.iterdir()): raise FileExistsError(args.case)
    print(setup(args.case,args.n,args.sector,args.z0,args.flat,args.iterations))
if __name__=="__main__":main()
