"""Refine M01-R1 2:1 on the three axes of the same topographic surface, then solve with MPI."""
import json
import os
from pathlib import Path
import re
import sys
import time

import numpy as np
from scipy.interpolate import RegularGridInterpolator
HERE=Path(__file__).resolve().parent
WIND=next(p for p in HERE.parents if (p/"scripts/solve.py").is_file() and (p/"Climatology").is_dir())
sys.path.insert(0,str(WIND / "scripts"))
import solve
from analyse import numeric

COARSE=WIND/"Climatology/Monthly_Regimes/Neutral_Wind/runs/M01-R1"
NATIVE=solve.native
LAST="1300"

def initialise(case):
    coords=np.arange(120)/2-.25
    vertical=np.arange(26)/2-.25
    kk,jj,ii=np.meshgrid(np.clip(vertical,0,12),np.clip(coords,0,59),np.clip(coords,0,59),indexing="ij")
    query=np.stack((kk,jj,ii),axis=-1)
    for field in ("U","p","k","epsilon","nut"):
        vector=field=="U"
        values=numeric(COARSE/LAST/field,vector=vector)
        shape=(13,60,60)+( (3,) if vector else () )
        mapped=RegularGridInterpolator((np.arange(13),np.arange(60),np.arange(60)),values.reshape(shape))(query)
        path=case/"0"/field
        text=path.read_text()
        start=text.index("internalField ")+len("internalField ");end=text.index("; boundaryField",start)
        assert np.isfinite(mapped).all()
        packed=mapped.reshape(-1,3) if vector else mapped.ravel()
        path.write_text(text[:start]+solve.float_list(packed,3 if vector else 1)+text[end:])

def same_surface(n,flat):
    assert n==120 and not flat
    coarse=np.load(COARSE/"mesh_input.npz")["ground_m"]
    jj,ii=np.meshgrid(np.arange(n+1)/2,np.arange(n+1)/2,indexing="ij")
    ground=RegularGridInterpolator((np.arange(61),np.arange(61)),coarse)(np.stack((jj,ii),axis=-1))
    assert np.array_equal(ground[::2,::2],coarse)
    source=json.loads((COARSE/"input.json").read_text())["ground"]
    return ground,dict(source,refinement="Bilinear subdivisions of original grid surface, original 250 m smoothing held fixed.")

def start(case,command):
    if command[0]=="postProcess":
        return # Native cell centres below are written only after reconstructing the fine fields.
    if command[0]!="simpleFoam":
        return NATIVE(case,command)
    initialise(case)
    # Use the same tightened pressure solver as the 1200/1300 coarse snapshots.
    (case/"system/fvSolution").write_bytes((COARSE/"system/fvSolution").read_bytes())
    control=case/"system/controlDict"
    control.write_text(re.sub(r"writeInterval \d+; purgeWrite 1;","writeInterval 100; purgeWrite 2;",control.read_text()))
    solve.write(case,"system/decomposeParDict","numberOfSubdomains 4; method simple; simpleCoeffs { n (2 2 1); delta 0.001; }")
    NATIVE(case,["decomposePar","-noFunctionObjects"])
    start_time=time.monotonic()
    NATIVE(case,["mpirun","-np","4","simpleFoam","-parallel"])
    (case/"mpi-wall-seconds.txt").write_text(f"{time.monotonic()-start_time:.6f}\n")
    times=sorted(int(p.name) for p in (case/"processor0").iterdir() if p.name.isdigit() and int(p.name)>0)
    if len(times)<2: raise ValueError(f"Need two native snapshots for drift, got {times}")
    NATIVE(case,["reconstructPar","-time",",".join(map(str,times[-2:])),"-noFunctionObjects"])
    NATIVE(case,["postProcess","-func","writeCellCentres","-latestTime"])

def run():
    case=HERE/"fine250"
    case.mkdir()
    if not (COARSE/LAST/"U").is_file():raise ValueError("Missing archived M01-R1 coarse field at iteration 1300")
    src=json.loads((COARSE/"input.json").read_text())
    lower=solve.LOWER.copy();upper=np.r_[0.,solve.UPPER_FRACTION]
    solve.LOWER=np.sort(np.r_[lower,(lower[1:]+lower[:-1])/2])
    solve.UPPER_FRACTION=np.sort(np.r_[upper[1:],(upper[1:]+upper[:-1])/2])
    solve.LAYERS=len(solve.LOWER)+len(solve.UPPER_FRACTION)-1
    assert solve.LAYERS==26
    solve.heights=same_surface;solve.native=start
    solve.setup(case,120,"M01-R1",src["roughness_m"],False,1100,forcing=src["forcing"])

if __name__=="__main__":
    run()
