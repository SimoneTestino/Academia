"""Pack only station statistics of the archived OpenFOAM fields for a portable check."""
import argparse
from hashlib import sha256
import json
from pathlib import Path


def main(root, destination):
    paths = {
        "monthly": root / "Climatology/Monthly_Regimes/Neutral_Wind/assets/index.json",
        "two_fields": root / "Climatology/november-check.json",
        "cairo_cells": root / "derived/wind-checks.json",
    }
    paths.update({case:root / "runs" / (case+"_60") / "input.json" for case in ["NW", "SE"]})
    data = {key:json.loads(path.read_bytes()) for key,path in paths.items()}
    models = []
    for case in data["monthly"]["cases"]:
        inlet, target = case["cadibona"], case["dego"]
        models.append(dict(id=case["id"], family="Cadibona", native_U_sha256=case["velocity_sha256"],
            boundary=[inlet["observed_speed_m_s"], inlet["observed_from_deg"]],
            model_at_reference=[inlet["model_speed_m_s"], inlet["model_from_deg"]],
            model_at_dego=[target["model_speed_m_s"], target["model_from_deg"]],
            utc=case["utc_start"], selected_utc=case["selected_utc_start"]))
    for key in ["NW", "SE"]:
        case = data[key]
        target = data["two_fields"]["stations"]["ME00338"]["scenarios"][key]["model"]
        reference = next(row for row in data["cairo_cells"]["station_samples"][key+"_60"] if row["name"]=="Mazzucca")
        models.append(dict(id=key+"_60",family="Mazzucca",native_U_sha256=target["sha256_U"],
            boundary=[case["speed_m_s"],case["wind_from_deg"]],
            model_at_reference=[reference["horizontal_speed_m_s"],reference["from_true_deg"]],
            model_at_dego=[target["speed"],target["from_true_deg"]]))
    assert len(models)==38 and len({row["id"] for row in models})==38
    digest={key:sha256(path.read_bytes()).hexdigest() for key,path in paths.items()}
    destination.write_text(json.dumps({"input_sha256":digest,"fields":models},indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("wind",type=Path)
    parser.add_argument("out",type=Path)
    args=parser.parse_args()
    main(args.wind,args.out)
