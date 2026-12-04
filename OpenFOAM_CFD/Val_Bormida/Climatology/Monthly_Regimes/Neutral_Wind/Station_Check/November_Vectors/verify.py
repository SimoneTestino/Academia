"""Replay the three-clock comparison and independently verify the vector conventions."""
import argparse
from datetime import datetime
import json
from pathlib import Path
import math
import numpy as np
from compare import HERE, VALLEY, field_response, from_deg, moving, omirl, run, vector


def main(archive, opas, models, scores):
    packed=json.loads(models.read_bytes())["fields"]
    expected=json.loads(scores.read_bytes())
    replay=run(archive,opas,models)
    assert replay==expected, "Scores differ from the committed fixture"
    for bearing, east, north in [(0,0,-1),(90,-1,0),(180,0,1),(270,1,0)]:
        assert abs(vector(1,bearing)-complex(east,north))<1e-12
    assert not moving(.4,360) and not moving(.5,0) and moving(.5,360)
    for row in packed:
        for reference in ("boundary","model_at_reference"):
            q,theta=row[reference]
            u,phi=row["model_at_dego"]
            test=vector(5,229)*field_response(row,reference)
            assert abs(abs(test)-5*u/q)<1e-10
            assert abs((from_deg(test)-229-phi+theta+180)%360-180)<1e-9
    groups={}
    for year in range(2021,2026):
        groups.update(omirl(archive/f"{VALLEY}_{year}.csv")[0])
    scores_by_method={"raw_pass":[],"original_field":[],"normalised_at_pass":[]}
    vector_errors={method:[] for method in scores_by_method}
    for row in packed:
        if row["family"]!="Cadibona":
            continue
        speed,angle=groups[datetime.fromisoformat(row["utc"].replace("Z",""))]
        inlet,in_angle=row["boundary"]
        model_pass,pass_angle=row["model_at_reference"]
        dego,direction=row["model_at_dego"]
        tested={"raw_pass":(inlet,in_angle),"original_field":(dego,direction),
                "normalised_at_pass":(dego*inlet/model_pass,direction+in_angle-pass_angle)}
        for name,(u,phi) in tested.items():
            scores_by_method[name].append(abs(u-speed))
            if moving(speed,angle):
                # Law of cosines on scalar speed and meteorological bearings, independent of complex arithmetic.
                distance=math.sqrt(max(0,u*u+speed*speed-2*u*speed*math.cos(math.radians(phi-angle))))
                vector_errors[name].append(distance)
    catalogue=replay["physically_solved_catalogue_hours_in_sample"]["methods"]
    for key in catalogue:
        np.testing.assert_allclose(catalogue[key]["speed_mae"],np.mean(scores_by_method[key]),atol=1e-12)
        np.testing.assert_allclose(catalogue[key]["vector_mae"],np.mean(vector_errors[key]),atol=1e-12)
    all_clocks=replay["hours_supported_for_all_three_clocks"]
    assert len({d["n_speed"] for d in all_clocks.values()})==1
    assert len({d["methods"]["cadibona_rans"]["vector_mae"] for d in all_clocks.values()})==1
    print("Three clocks replayed; 38 transfer fields and 36 native-hour scores independently checked.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("omirl",type=Path)
    cli.add_argument("opas",type=Path)
    cli.add_argument("--models",type=Path,default=HERE/"model_catalog.json")
    cli.add_argument("--scores",type=Path,default=HERE/"scores.json")
    args=cli.parse_args()
    main(args.omirl,args.opas,args.models,args.scores)
