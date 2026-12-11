"""Generate physical isosurfaces at two fixed tracer levels for the browser and Blender."""
import argparse
import base64
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates
from skimage.measure import marching_cubes

from diagnostics import field,native_centres
from prepare import digest


def encode(data):
    return base64.b64encode(np.asarray(data,dtype="<u2").tobytes()).decode("ascii")


def build(root):
    cases={}
    for day in (5,8):
        for site in ("ferrania","cengio"):
            key=f"{day}-{site}-thermal"
            run=root/"runs"/key
            qa=json.loads((root/"results"/(key+".json")).read_text())
            snap=qa["snapshots"][-1]
            path=run/str(int(snap["time_label"]))/"T"
            assert digest(path)==snap["field_sha256"]
            c=native_centres(run/"0/C",qa["cells"])
            x,y=np.floor(c[:,:2]/500).astype(int).T
            order=np.lexsort((c[:,2],x,y)).reshape(60,60,13)
            q=field(path.read_text(),"internalField",qa["cells"])[order]
            result=[]
            for level in (1e-7,1e-6):
                vertices,triangles,_,_=marching_cubes(q,level,allow_degenerate=False)
                # Isosurfaces interpolate cell-centred values only. Keep open boundaries.
                xyz=np.column_stack([map_coordinates(c[:,i][order],vertices.T,order=1,mode="nearest") for i in range(3)])
                assert ((0<=xyz)&(xyz<65535)).all() and len(xyz)<65535
                assert len(triangles)>0 and triangles.max()<len(vertices)
                result.append(dict(level=level,xyz=encode(np.rint(xyz)),tri=encode(triangles),
                                   vertices=len(xyz),triangles=len(triangles)))
            cases[key]=result
    return cases


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("case_root",type=Path);cli.add_argument("output",type=Path)
    a=cli.parse_args();a.output.write_text(json.dumps(build(a.case_root),separators=(",",":"))+"\n")
