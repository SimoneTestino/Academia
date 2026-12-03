"""Recompute paired holdout errors using scalar speeds and the law of cosines."""
import argparse
from datetime import datetime
import json
import math
from pathlib import Path
from statistics import mean

from matched import START,SPLIT,END,SITES,choose,measurements
from evaluate import moving, sector, targets, SHIFT


def check(archive, opas, result):
    expected=json.loads(result.read_bytes())
    c,m,hashes=measurements(archive,opas,1)
    training=choose({k:v for k,v in c.items() if k<SPLIT},{k:v for k,v in m.items() if k<SPLIT})
    assert training==expected["training_record"] and START<=datetime.fromisoformat(training["observed_hour_utc"][:-1])<SPLIT
    obs,_=targets(archive)
    seen=set()
    for field in expected["fields"].values():
        diag=field["diagnostics"]
        assert diag["U_sha256"] not in seen and diag["checkMesh"] and diag["net_flux_relative"]<1e-5
        assert diag["grid"]==[60,60,13] and diag["end_iteration"]==1300
        seen.add(diag["U_sha256"])
    for shift,offset in SHIFT.items():
        pass_data,local,_=measurements(archive,opas,offset)
        for name,target in obs.items():
            published=expected["scores_by_clock"][shift][name]["scores"]
            hours=[t for t in (target.keys() & pass_data.keys() & local.keys()) if
                SPLIT<=t<END and moving(*pass_data[t]) and moving(*local[t]) and
                [sector(pass_data[t][1]),sector(local[t][1])]==training["joint_sector"]]
            assert len(hours)==published["n_speed"]
            for site,driver in (("mazzucca",local),("cadibona",pass_data)):
                point=expected["fields"][site]["stations"][name]
                est=point["speed"]
                scalar=[]; vector_error=[]
                for t in hours:
                    q,b=target[t]
                    y=est*driver[t][0]/training[site][0]
                    scalar.append(y-q)
                    if moving(q,b):
                        dot=math.cos(math.radians(b-point["wind_from_deg"]))
                        vector_error.append(math.sqrt(max(0,y*y+q*q-2*y*q*dot)))
                checked=published["methods"][site+"_scaled"]
                assert math.isclose(mean(scalar),checked["speed_bias"],abs_tol=1e-10)
                assert math.isclose(mean(map(abs,scalar)),checked["speed_mae"],abs_tol=1e-10)
                assert math.isclose(mean(vector_error),checked["vector_mae"],abs_tol=1e-10)
    print("Verified both field diagnostics, reference-only selection and matched scalar/vector scores for each station and clock.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive",type=Path)
    cli.add_argument("opas",type=Path)
    cli.add_argument("result",type=Path)
    args=cli.parse_args()
    check(args.archive,args.opas,args.result)
