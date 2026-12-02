"""Recompute the ten vertical inventories, fractions and centroids from layer sums."""
import argparse
import hashlib
import json
from pathlib import Path
HERE=Path(__file__).resolve().parent

def derive(data):
    dz=data["vertical_step_m"]
    volume=data["horizontal_step_m"]**2 * dz
    heights=[(k+.5)*dz for k in range(data["layers"])]
    result={"vertical_centres_agl_m":heights,"tracer_unit":"dimensionless",
            "inventory_unit":"m³ of tracer-weighted volume","time_unit":"s","cases":{}}
    for case,frames in data["cases"].items():
        rows=[]
        for frame in frames:
            sums=frame["sum_tracer_by_layer"]
            assert len(sums)==len(heights) and all(x>=-1e-8 for x in sums)
            volumes=[v*volume for v in sums]
            mass=sum(volumes);initial=data["initial_inventory_m3"]
            rows.append(dict(seconds=frame["seconds"],inventory_m3_by_layer=volumes,
                fraction_by_layer=[v/mass for v in volumes],inventory_ratio=mass/initial,
                centre_agl_m=sum(v*z for v,z in zip(volumes,heights))/mass,native_T_sha256=frame["native_T_sha256"]))
        assert [x["seconds"] for x in rows]==[0,50,100]
        assert rows[0]["centre_agl_m"]==60 and rows[0]["inventory_ratio"]==1
        result["cases"][case]=rows
    return result

def render(data):
    return json.dumps(data,ensure_ascii=False,allow_nan=False,indent=2)+"\n"
if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__);cli.add_argument("--out",type=Path);args=cli.parse_args()
    buf=render(derive(json.loads((HERE/"layer-sums.json").read_text()))).encode()
    if args.out:
        args.out.write_bytes(buf)
    else:
        expected=(HERE/"profiles.json").read_bytes()
        if buf!=expected:raise SystemExit("Published profile differs from reconstruction")
        print("Verified 4 cases × 3 times × 10 layers;",hashlib.sha256(buf).hexdigest())
