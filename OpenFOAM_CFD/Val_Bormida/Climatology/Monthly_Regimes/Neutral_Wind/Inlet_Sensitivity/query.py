"""Interrogate the November joint-NW sensitivity using two contemporaneous validated wind observations."""
import argparse
from datetime import datetime, timezone
from hashlib import sha256
import json
import math
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent


def hourly_scale(speed, native_speed):
    if not math.isfinite(speed) or not math.isfinite(native_speed) or speed<0 or native_speed<=0:
        raise ValueError("A finite nonnegative observed speed and positive reference speed are required.")
    return speed/native_speed


def utc_hour(timestamp):
    t=datetime.fromisoformat(timestamp)
    if t.utcoffset() is None: raise ValueError("Provide station timestamps with explicit timezone offsets.")
    t=t.astimezone(timezone.utc)
    if t.minute or t.second or t.microsecond: raise ValueError("Supply the start of an hourly interval.")
    return t


def supported_observations(bounds,observations):
    utc=[utc_hour(observations[site]["hour_start"]) for site in ("cadibona","mazzucca")]
    if utc[0]!=utc[1]: raise ValueError("The reference observations must describe the same UTC hour.")
    if utc[0].month!=11: raise ValueError("The supported comparison period is November.")
    for site in ("cadibona","mazzucca"):
        speed=observations[site]["speed_m_s"]
        bearing=observations[site]["from_deg"]
        if not math.isfinite(bearing) or not 292.5<=bearing<337.5: raise ValueError(f"{site}: joint NW forcing required.")
        if not math.isfinite(speed) or not bounds[site][0]<=speed<=bounds[site][1]: raise ValueError(f"{site}: speed outside the selection-period NW range {bounds[site]} m/s.")
    return utc[0]


def predict(results,observations):
    field=results["fields"]["mazzucca"]
    utc=supported_observations(results["training_record"]["joint_sector_speed_range_m_s"],observations)
    factor=hourly_scale(observations["mazzucca"]["speed_m_s"],field["boundary"][0])
    return {"mode":"conditional November NW wind sensitivity; no emitted substance",
        "utc_start":utc.isoformat(),"observations":observations,
        "field_sha256":field["diagnostics"]["U_sha256"],"field_velocity_multiplier":factor,
        "direction_rule":"Retain each native cell's solved direction. Cadibona is a regime check, not a second speed driver.",
        "stations":{name:{"estimated_speed_m_s":factor*pt["speed"],"from_true_deg":pt["wind_from_deg"],
            "comparison_hours":results["supported_query_scores"][name]["n_speed"]}
            for name,pt in field["stations"].items()}}


def export_field(native, output, factor, fingerprint):
    import numpy as np
    sys.path.insert(0,str(HERE.parents[3] / "scripts"))
    from analyse import numeric
    cfg=json.loads((native/"input.json").read_bytes())
    if cfg["forcing"]["station"]!="1043" or cfg["grid"]!=[60,60,13]:
        raise ValueError("The native case must match the solved Mazzucca terrain field.")
    latest=native/"1300"
    if sha256((latest/"U").read_bytes()).hexdigest()!=fingerprint:
        raise ValueError("The supplied native velocity field differs from the checked field.")
    xyz=numeric(latest/"C",True)
    velocity=numeric(latest/"U",True)
    if xyz.shape != (46800,3) or xyz.shape!=velocity.shape: raise ValueError("Unexpected native field shape")
    xyz[:,:2]+=cfg["bounds_m"][:2]
    with output.open("xb") as handle:
        np.savez_compressed(handle,centres_utm32n_e_n_z_m=xyz,velocity_grid_e_n_up_m_s=velocity*factor,
            grid_shape_zyx=[13,60,60],crs="EPSG:32632",native_U_sha256=fingerprint,amplitude_factor=factor)


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--results",type=Path,default=HERE/"results.json")
    for site in ("cadibona","mazzucca"):
        cli.add_argument("--"+site,required=True,nargs=3,metavar=("HOUR_START","M/S","FROM_DEG_TRUE"))
    cli.add_argument("--native-case",type=Path,help="Matched native Mazzucca case, for optional 3D vector export")
    cli.add_argument("--field-out",type=Path,help="New compressed NumPy output file for the full terrain field")
    args=cli.parse_args()
    if bool(args.native_case)!=bool(args.field_out): cli.error("--native-case and --field-out must be supplied together")
    try:
        obs={}
        for site in ("cadibona","mazzucca"):
            t,s,b=getattr(args,site)
            obs[site]=dict(hour_start=t,speed_m_s=float(s),from_deg=float(b))
        response=predict(json.loads(args.results.read_bytes()),obs)
        if args.field_out:
            export_field(args.native_case,args.field_out,response["field_velocity_multiplier"],response["field_sha256"])
    except (ValueError,OSError) as exc: cli.error(str(exc))
    print(json.dumps(response,ensure_ascii=False,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
