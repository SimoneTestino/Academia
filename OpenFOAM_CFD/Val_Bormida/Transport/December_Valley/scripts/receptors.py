"""Sample the lowest resolved atmospheric layer at the OPAS Cairo station coordinates."""
import argparse
import json
from pathlib import Path

import numpy as np
from pyproj import Transformer

from diagnostics import field, native_centres
from prepare import digest

STATIONS = {"1043", "1044", "1187"}


def sample(root, catalogue):
    stations = [s for s in json.loads(catalogue.read_text()) if s["id"] in STATIONS]
    if {s["id"] for s in stations} != STATIONS or len(stations) != 3:
        raise ValueError("Incomplete or duplicated Cairo station records")
    transform = Transformer.from_crs(4326,32632,always_xy=True)
    records = {}
    for day in (5,8):
        for site in ("ferrania","cengio"):
            key = f"{day}-{site}-thermal"
            run = root/"runs"/key
            qa = json.loads((root/"results"/(key+".json")).read_text())
            xf, yf = qa["bounds_m"][:2]
            step=qa["snapshots"][-1]
            data=run/str(int(step["time_label"]))/"T"
            if digest(data) != step["field_sha256"]:
                raise ValueError("Solved field differs from QA result")
            c=native_centres(run/"0/C",qa["cells"])
            ix,iy=np.floor(c[:,:2]/500).astype(int).T
            surface=np.lexsort((c[:,2],ix,iy)).reshape(60,60,13)[:,:,0]
            vals=field(data.read_text(),"internalField",qa["cells"])
            if not np.all(ix[surface]==np.arange(60)) or not np.all(iy[surface]==np.arange(60)[:,None]):
                raise ValueError("Cell indexing does not match local grid")
            entries=[]
            for s in stations:
                e,n=transform.transform(s["longitude"],s["latitude"])
                i,j=int((e-xf)//500),int((n-yf)//500)
                if not (1<=i<59 and 1<=j<59):
                    raise ValueError("Missing receptor neighbourhood")
                v=float(vals[surface[j,i]])
                neighbours=vals[surface[j-1:j+2,i-1:i+2]]
                entries.append(dict(id=s["id"],name=s["name"],longitude=s["longitude"],latitude=s["latitude"],source=s["stationUrl"],
                                    cell_xy=[i,j],value_s_m3=v,adjacent_3x3_range_s_m3=[float(neighbours.min()),float(neighbours.max())]))
            records[key]=dict(field_sha256=step["field_sha256"],stations=entries)
    return dict(catalogue_sha256=digest(catalogue),unit="s/m³",layer_agl_m=[0,20],horizontal_m=500,
                meaning="Cell average conditioned on a unit continuous inert tracer release. The surrounding 3×3 range measures spatial variability, not uncertainty bounds. Very small numerical tails do not establish exposure.",
                cases=records)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("case_root",type=Path);cli.add_argument("catalogue",type=Path);cli.add_argument("output",type=Path)
    a=cli.parse_args()
    a.output.write_text(json.dumps(sample(a.case_root,a.catalogue),indent=2,ensure_ascii=False,allow_nan=False)+"\n")
