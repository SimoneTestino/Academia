"""Reduce archived native dimensionless T fields to their horizontal sums by terrain-relative layer."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import numpy as np
from derive import render
def sums(root):
    data={"horizontal_step_m":50,"vertical_step_m":40,"cells_per_layer":1600,"layers":10,
          "initial_inventory_m3":1600000,"horizontally_integrated":True,"cases":{}}
    for place in ("ferrania","cengio"):
        for direction in ("NW","SE"):
            key=place+"_"+direction
            base=root/(key+"_40")
            vertices=re.findall(rb'^\(([-.\de+]+) ([-.\de+]+) ([-.\de+]+)\)$',
                                (base/"constant/polyMesh/points").read_bytes(),re.I|re.M)
            xyz=np.asarray(vertices,float).reshape(11,41,41,3)
            np.testing.assert_allclose(xyz[:,:,:,2]-xyz[0,:,:,2],np.arange(11)[:,None,None]*40+np.zeros((41,41)),atol=1.e-6)
            data["cases"][key]=[]
            for seconds in (0,50,100):
                original=(base/str(seconds)/"T").read_bytes()
                text=original.split(b"boundaryField",1)[0].split(b"internalField",1)[1]
                raw=re.search(rb'nonuniform\s+List<scalar>\s+16000\s*\((.*?)\)\s*;',text,re.S)
                if raw is None:raise ValueError(f"{key} at {seconds} needs all 16,000 samples")
                vals=np.fromstring(raw[1],sep=" ").reshape(10,40,40)
                assert np.isfinite(vals).all() and vals.min()>=-1.e-7 and vals.max()<1.00001
                data["cases"][key].append(dict(seconds=seconds,sum_tracer_by_layer=vals.sum(axis=(1,2)).tolist(),
                      native_T_sha256=hashlib.sha256(original).hexdigest()))
    return data
if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__);cli.add_argument("archived_case_root",type=Path);cli.add_argument("--out",type=Path,required=True)
    args=cli.parse_args();args.out.write_text(render(sums(args.archived_case_root)))
