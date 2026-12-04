"""Steady uniform-advection benchmark. Solve the transverse diffusion with OpenFOAM v2512."""
from pathlib import Path
import argparse
import json
import subprocess
import os
import numpy as np
from scipy.special import ndtr

U = 4.0
K = 10.0
H = 120.0
SIGMA_Y, SIGMA_Z = 60.0, 20.0
YMAX, ZMAX = 2800.0, 2400.0
GRIDS = {"coarse": (40, 20, 20), "medium": (20, 10, 10), "fine": (10, 5, 5)}

def dictionary(case, name, body, kind="dictionary"):
    path = case / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f"FoamFile\n{{version 2.0; format ascii; class {kind}; object {path.name};}}\n" + body + "\n")

def average(edges, centre, sigma):
    return np.diff(ndtr((edges-centre) / sigma)) / np.diff(edges)

def exact(dy, dz, distance):
    y = np.arange(-YMAX, YMAX+dy, dy)
    z = np.arange(0, ZMAX+dz, dz)
    sy = np.sqrt(SIGMA_Y**2 + 2*K*distance/U)
    sz = np.sqrt(SIGMA_Z**2 + 2*K*distance/U)
    # Mirror images at the reflecting ground, lid and transverse boundaries.
    lateral = sum(average(y, 2*i*YMAX, sy) for i in range(-4,5))
    vertical = sum(average(z, 2*i*ZMAX+sign*H, sz) for i in range(-3,4) for sign in (-1,1))
    return np.outer(vertical, lateral)

def setup(case, grid):
    dy,dz,_=GRIDS[grid]
    ny,nz=int(2*YMAX/dy),int(ZMAX/dz)
    verts=" ".join(f"({y} {z} {d})" for d in (0,1) for y,z in [(-YMAX,0),(YMAX,0),(YMAX,ZMAX),(-YMAX,ZMAX)])
    dictionary(case,"system/blockMeshDict",f"""scale 1; vertices ({verts});
blocks (hex (0 1 2 3 4 5 6 7) ({ny} {nz} 1) simpleGrading (1 1 1));
boundary (sides {{type patch; faces ((0 4 7 3)(1 2 6 5)(0 1 5 4)(3 7 6 2));}}
planes {{type empty; faces ((0 3 2 1)(4 5 6 7));}});""")
    # Equivalent x/U is the independent variable of the stationary transport equation.
    # Choose dt so every 250 s (1 km) is a native solver write.
    dt={"coarse":25,"medium":12.5,"fine":6.25}[grid]
    dictionary(case,"system/controlDict",f"""application laplacianFoam; startFrom startTime; startTime 0;
stopAt endTime; endTime 12500; deltaT {dt}; writeControl timeStep; writeInterval {int(250/dt)};
writeFormat ascii; writePrecision 11; writeCompression on; runTimeModifiable false;""")
    dictionary(case,"system/fvSchemes","""ddtSchemes {default CrankNicolson 1;}
gradSchemes {default Gauss linear;} divSchemes {default none;}
laplacianSchemes {default Gauss linear orthogonal;} interpolationSchemes {default linear;}
snGradSchemes {default orthogonal;} fluxRequired {default no;}""")
    dictionary(case,"system/fvSolution","""solvers { T {solver PCG; preconditioner DIC; tolerance 1e-11; relTol 0;} }
SIMPLE {nNonOrthogonalCorrectors 0;}""")
    dictionary(case,"constant/transportProperties",f"DT [0 2 -1 0 0 0 0] {K};")
    initial=exact(dy,dz,0).ravel()
    initial[initial < 1e-100] = 0  # Below the portable OpenFOAM scalar parser range of interest.
    dictionary(case,"0/T",f"dimensions [0 -2 0 0 0 0 0];\ninternalField nonuniform List<scalar>\n{initial.size}\n(\n"
        +"\n".join(f"{v:.12g}" for v in initial)+"\n);\nboundaryField {sides {type zeroGradient;} planes {type empty;}}","volScalarField")
    config={"grid":grid,"dy_m":dy,"dz_m":dz,"x_step_m":dt*U,"native_planes":51,
        "transverse_cells":ny*nz,"mixed_source_centre_m":H,"wind_m_s":U,"diffusivity_m2_s":K,
        "width_m":2*YMAX,"height_m":ZMAX,"inflow_sigma_m":[SIGMA_Y,SIGMA_Z],"physical_end_m":50000}
    (case/"parameters.json").write_text(json.dumps(config,indent=2)+"\n")

def execute(case, cmd):
    with (case/("log."+cmd)).open("w") as log:
        env=os.environ.copy()
        if env.get("WIND_FOAM_LIBRARY_PATH"):
            env["DYLD_LIBRARY_PATH"]=env["WIND_FOAM_LIBRARY_PATH"]
        subprocess.run([cmd], cwd=case, env=env, stdout=log, stderr=subprocess.STDOUT,check=True)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case",type=Path)
    parser.add_argument("grid",choices=GRIDS)
    options=parser.parse_args()
    case=options.case.resolve()
    case.mkdir(parents=True,exist_ok=True)
    if any(case.iterdir()): raise FileExistsError(case)
    setup(case,options.grid)
    for binary in ("blockMesh","checkMesh","laplacianFoam"):
        execute(case,binary)
        if binary=="checkMesh" and "Mesh OK." not in (case/"log.checkMesh").read_text():raise ValueError("Invalid mesh")
if __name__=="__main__":main()
