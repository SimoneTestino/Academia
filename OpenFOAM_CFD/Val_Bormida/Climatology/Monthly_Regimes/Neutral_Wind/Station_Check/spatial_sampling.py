"""Recheck the Dego station location against the native 10 m AGL layer."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from pyproj import Transformer
from evaluate import HERE, metrics

sys.path.insert(0,str(HERE.parents[3] / "scripts"))
from analyse import numeric


def weights(centres, target):
    """Invert the horizontal bilinear map on the quadrilateral of actual cell centres."""
    i,j = np.floor(target / 500 - 0.5).astype(int)
    if not (0 <= i < centres.shape[1]-1 and 0 <= j < centres.shape[0]-1):
        raise ValueError("Station outside the interior interpolation grid")
    block = centres[j:j+2,i:i+2,:2]
    s,t = target / 500 - .5 - [i,j]
    for _ in range(5):
        w = np.outer([1-t,t],[1-s,s])
        xy = np.einsum("ij,ijk->k",w,block)
        ds = (1-t)*(block[0,1]-block[0,0]) + t*(block[1,1]-block[1,0])
        dt = (1-s)*(block[1,0]-block[0,0]) + s*(block[1,1]-block[0,1])
        s,t = np.array([s,t]) - np.linalg.solve(np.column_stack([ds,dt]), xy-target)
    w = np.outer([1-t,t],[1-s,s])
    assert np.min(w)>=0 and abs(w.sum()-1)<1e-10
    assert np.linalg.norm(np.einsum("ij,ijk->k",w,block)-target)<1e-6
    return j,i,w


def run(runs,index):
    records=[]
    for row in json.loads(index.read_bytes())["cases"]:
        case = runs/row["id"]
        cfg = json.loads((case/"input.json").read_bytes())
        assert cfg["grid"] == [60,60,13] and cfg["cell_m"] == 500
        assert cfg["forcing"]["utc"] == row["utc_start"] and cfg["forcing"]["station"] == "ME00200"
        assert cfg["forcing"]["speed_m_s"] == row["cadibona"]["observed_speed_m_s"]
        target = np.array(Transformer.from_crs(4326,32632,always_xy=True).transform(8.33939,44.45176))-cfg["bounds_m"][:2]
        level = case/"1300"
        assert sha256((level/"U").read_bytes()).hexdigest() == row["velocity_sha256"]
        centres, velocity = [numeric(level/name,True).reshape(13,60,60,3)[0] for name in ("C","U")]
        j0,i0 = np.unravel_index(np.argmin(np.sum((centres[:,:,:2]-target)**2,axis=2)),(60,60))
        nearest = np.linalg.norm(velocity[j0,i0,:2])
        assert abs(nearest-row["dego"]["model_speed_m_s"])<=0.000051
        j,i,w = weights(centres,target)
        vector = np.einsum("ij,ijk->k",w,velocity[j:j+2,i:i+2,:2])
        records.append(dict(id=row["id"],observed=row["dego"]["observed_speed_m_s"],
                            nearest=float(nearest),interpolated=float(np.linalg.norm(vector))))
    target=[r["observed"] for r in records]
    return {"quantity":"horizontal speed at model first-layer height, m/s",
            "n":len(records), "scores":{k:metrics(target,[r[k] for r in records]) for k in ("nearest","interpolated")},
            "rows":records}


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("runs", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("--index",type=Path,default=HERE.parent/"assets/index.json")
    args=cli.parse_args()
    result=run(args.runs,args.index)
    args.out.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+"\n")
    print(result["scores"])
