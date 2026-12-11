"""Conservative tracer hand-off at an internal mesh plane in the heated reference case."""
import argparse
import json
import re
from pathlib import Path

import numpy as np

from diagnostics import field, patches
from prepare import digest, write

PATCHES = ("walls", "symmetrySides", "inlet", "outlet", "mouth", "top")


def setup(heated, target, carrier_step=800):
    native = heated.resolve() / str(carrier_step)
    target.mkdir(parents=True, exist_ok=False)
    initial, constant, system = [target / s for s in ("0", "constant", "system")]
    for d in (initial, constant, system):
        d.mkdir()
    (constant / "polyMesh").symlink_to(native.parent / "constant/polyMesh")
    for name in ("phi", "p", "nut"):
        (initial / name).symlink_to(native / name)
    # Copy under a distinct dictionary object name. T in the scalar solver is the mass fraction.
    heat = (native / "T").read_text()
    (initial / "carrierTemperature").write_text(re.sub(r"object\s+T;", "object carrierTemperature;", heat, count=1))
    write(system, "controlDict", "application valleyTransport; libs (turbulenceModels); startFrom startTime; startTime 0; stopAt endTime; endTime 70; deltaT 1; writeControl timeStep; writeInterval 35; writeFormat ascii; writePrecision 12; writeCompression off; runTimeModifiable no;")
    write(system, "fvSchemes", "ddtSchemes {default steadyState;} gradSchemes {default Gauss linear;} divSchemes {default none; div(phi,T) Gauss upwind;} laplacianSchemes {default Gauss linear corrected;} interpolationSchemes {default linear;} snGradSchemes {default corrected;} fluxRequired { default no; T; }")
    write(system, "fvSolution", "solvers { T {solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0.01;}} SIMPLE {nNonOrthogonalCorrectors 2;}")
    write(constant, "transportProperties", f"Dm [0 2 -1 0 0 0 0] 1.5e-5; ScT 0.7; R [0 2 -2 -1 0 0 0] {8314.46261815324/28.965:.12g};")
    bc = dict.fromkeys(PATCHES, "type zeroGradient;")
    bc.update(mouth="type fixedValue; value uniform 1;", inlet="type fixedValue; value uniform 0;", outlet="type inletOutlet; inletValue uniform 0; value uniform 0;")
    write(initial, "T", "dimensions [0 0 0 0 0 0 0]; internalField uniform 0; boundaryField {"+" ".join(f"{p} {{{b}}}" for p,b in bc.items())+"}", "volScalarField")
    write(initial, "source", "dimensions [1 -3 -1 0 0 0 0]; internalField uniform 0; boundaryField {"+" ".join(f"{p} {{type zeroGradient;}}" for p in PATCHES)+"}", "volScalarField")
    (target/"input.json").write_text(json.dumps({s:digest(native/s) for s in ("phi","T","p","nut")},indent=2)+"\n")


def mesh_rows(path):
    match = re.search(r"\n(\d+)\s*\n\(\n(.+?)\n\)", path.read_text(), re.S)
    count = int(match[1])
    body = match[2]
    if path.name == "faces":
        if not all(line.startswith("4(") for line in body.splitlines()):
            raise ValueError("This reader expects quadrilateral faces on the reference mesh")
        arr=np.fromstring(body.replace("4(","").replace(")",""), sep=" ",dtype=int).reshape(-1,4)
    else:
        arr=np.fromstring(body.replace("(","").replace(")",""), sep=" ").reshape(-1,3)
    assert len(arr)==count
    return arr


def measure(case, output, signed_diagnostic=False):
    mesh=case/"constant/polyMesh"
    points, faces=mesh_rows(mesh/"points"), mesh_rows(mesh/"faces")
    intervals={p:(int(n),int(i)) for p,n,i in re.findall(r"(\w+)\s*\{[^}]*?nFaces\s+(\d+);\s*startFace\s+(\d+);",(mesh/"boundary").read_text())}
    ninternal=min(i for n,i in intervals.values())
    faces=faces[:ninternal]
    cut=np.where(np.all(np.isclose(points[:,0],150.,rtol=0,atol=1e-7)[faces],axis=1))[0]
    corners=points[faces[cut]]
    normal=np.cross(corners[:,1]-corners[:,0],corners[:,2]-corners[:,0])
    assert len(cut)>50 and (abs(normal[:,0])>0).all()
    z=corners[:,:,2].mean(axis=1)
    records=[]
    for step in (35,70):
        text=(case/str(step)/"tracerFlux").read_text()
        flux=field(text,"internalField",ninternal)[cut]*np.sign(normal[:,0])
        b=patches(text.split("boundaryField",1)[1])
        sides={p:float(field(b[p],"value",n).sum()) for p,(n,i) in intervals.items()}
        inlet=-sides["mouth"]
        net=float(flux.sum())
        assert inlet>0 and abs(net/inlet-1)<.01 and abs(sum(sides.values())/inlet)<.001
        # The net forward tracer flux is aggregated over each native vertical band.
        heights,groups=np.unique(np.round(z,6),return_inverse=True)
        band=np.bincount(groups,weights=flux)
        if signed_diagnostic:
            # Retain reverse flow by layer for carrier convergence diagnostics.
            # A signed profile is never eligible for reinjection.
            fractions=band/net
        else:
            assert np.minimum(band,0).sum()>-1e-8*net
            keep=band>0
            heights,band=heights[keep],band[keep]
            fractions=band/band.sum()
        records.append(dict(step=step,plane_m=150,n_faces=len(cut),mouth_kg_s=inlet,plane_kg_s=net,
                            plane_relative_error=net/inlet-1,boundary_relative_error=sum(sides.values())/inlet,
                            signed_reverse_flux_fraction=-float(np.minimum(0,flux).sum())/net,
                            height_m=heights.tolist(),flux_fraction=fractions.tolist(),
                            mean_agl_m=float(fractions@heights)))
    if not signed_diagnostic:
        assert abs(records[0]["mean_agl_m"]-records[1]["mean_agl_m"])<.05
    output.write_text(json.dumps(dict(records=records,source_sha256=json.loads((case/"input.json").read_text())),indent=2)+"\n")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("action",choices=("setup","measure"))
    cli.add_argument("source",type=Path);cli.add_argument("target",type=Path)
    cli.add_argument("--carrier-step",type=int,choices=(400,800),default=800)
    args=cli.parse_args()
    if args.action=="setup":
        setup(args.source,args.target,args.carrier_step)
    else:
        measure(args.source,args.target)
