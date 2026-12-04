"""Score matched neutral wind fields on later hours, with independent stations and clock checks."""
import argparse
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import math
from statistics import mean

from query import hourly_scale, supported_observations
from matched import DEGO, END, HERE, SITES, SPLIT, WIND, choose, measurements
from compare import vector, moving, omirl, sector, metrics, interval, SHIFT
from analyse import field, directions
from solve import WEST, SOUTH
from pyproj import Proj, Transformer
import numpy as np

# Piedmont feed records include an explicit offset and use km/h; Dego uses hourly UTC and m/s.
STATIONS = {"Dego": DEGO, "Bergalli": (8.18222,44.40667), "Mombarcaro": (8.08556,44.46833)}


def targets(archive):
    dego_file=archive/"ME00338_2026_11.csv"
    dego, dego_hash=omirl(dego_file)
    result={"Dego":dego}
    digests={"Dego":dego_hash}
    for name,code in (("Bergalli","325"),("Mombarcaro","116")):
        path=archive.parent/f"wind-{code}.json"
        public_derivative=not path.is_file()
        if public_derivative:
            path=WIND/"data"/"raw_data"/path.name
        data=path.read_bytes()
        if public_derivative:
            manifest=json.loads((WIND/"data"/"manifest.json").read_bytes())["inputs"][path.relative_to(WIND).as_posix()]
            if sha256(data).hexdigest()!=manifest["sha256"] or f"station_code={code}&" not in manifest["source_url"]:
                raise ValueError(f"Unverified public derivative for {name}")
        series={}
        for row in json.loads(data)["data"]:
            if not public_derivative and row["station_code"]!=code: raise ValueError(f"{name} has a different provider ID")
            utc=datetime.fromisoformat(row["date"])
            if utc.utcoffset() is None: raise ValueError("Piedmont record requires a timezone")
            utc=utc.astimezone(timezone.utc).replace(tzinfo=None)
            if row["wind"] is None: continue
            if utc in series or row["wind"]<0: raise ValueError(f"Bad {name} row at {utc}")
            series[utc]=row["wind"]/3.6, (row["wind_direction"] or 360) if row["wind_direction"] is not None else None
        result[name]=series
        digests[name]=sha256(data).hexdigest()
    return result,digests


def extract(run,selected,reference):
    cfg,centres,us,ground,qa=field(run)
    assert cfg["grid"] == [60,60,13] and cfg["roughness_m"]==0.3
    assert cfg["forcing"]["utc"]==selected["observed_hour_utc"] and cfg["speed_m_s"]==selected[reference][0]
    assert cfg["wind_from_deg"]==selected[reference][1] and cfg["forcing"]["station"]==SITES[reference][0]
    tf=Transformer.from_crs(4326,32632,always_xy=True)
    records={}
    for name,(lon,lat) in STATIONS.items():
        x,y=tf.transform(lon,lat)
        i,j=int((x-WEST)//500), int((y-SOUTH)//500)
        if not (0<=i<60 and 0<=j<60): raise ValueError(f"{name} outside the solved grid")
        ux,uy=us[0,j,i,:2]
        speed=math.hypot(ux,uy)
        bearing=directions(ux,uy,Proj("EPSG:32632").get_factors(lon,lat).meridian_convergence)
        c=centres[0,j,i]
        records[name]=dict(speed=speed,wind_from_deg=bearing,
            distance_to_cell_centre_m=math.hypot(c[0]-(x-WEST),c[1]-(y-SOUTH)),
            grid_height_agl_m=float(c[2]-ground[j:j+2,i:i+2].mean()))
    return dict(boundary=selected[reference],stations=records,diagnostics=qa)


def score(archive,opas,runs,index):
    c,m,input_hashes=measurements(archive,opas,1)
    selected=choose(c,m)
    fields={site:extract(runs/site,selected,site) for site in SITES}
    observed,digests=targets(archive)
    hour=datetime.fromisoformat(selected["observed_hour_utc"][:-1])
    direct={name:dict(observed_speed=target[hour][0],observed_from_deg=target[hour][1],
                      inputs_m_s={site:selected[site][0] for site in SITES},
                      predicted_speed_m_s={site:fields[site]["stations"][name]["speed"] for site in SITES})
            for name,target in observed.items() if hour in target}
    results={}
    matched_records={}
    for shift,offset in SHIFT.items():
        col,maz,_=measurements(archive,opas,offset)
        samples={}
        for name,target in observed.items():
            rows=[]
            for utc in sorted(col.keys() & maz.keys() & target.keys()):
                if not SPLIT<=utc<END or not moving(*col[utc]) or not moving(*maz[utc]): continue
                if [sector(col[utc][1]),sector(maz[utc][1])] != selected["joint_sector"]: continue
                q,bearing=target[utc]
                target_vec=vector(q,bearing) if moving(q,bearing) else None
                estimated={}
                for site,measured in (("cadibona",col[utc]),("mazzucca",maz[utc])):
                    pt=fields[site]["stations"][name]
                    native=vector(pt["speed"],pt["wind_from_deg"])
                    estimated[site+"_fixed"]=(abs(native), native)
                    scaled=native*hourly_scale(measured[0],selected[site][0])
                    estimated[site+"_scaled"]=(abs(scaled),scaled)
                    estimated[site+"_raw"]=(measured[0],vector(*measured))
                rows.append((utc,None,q,target_vec,estimated))
            samples[name]=rows
        matched_records[shift]=samples
        results[shift]={name:dict(scores=metrics(rows),days=len({r[0].date() for r in rows}),
            scaled_valley_minus_pass=interval(rows,"mazzucca_scaled","cadibona_scaled",False),
            scaled_valley_minus_raw_valley=interval(rows,"mazzucca_scaled","mazzucca_raw",False)) for name,rows in samples.items()}
    col,maz,_=measurements(archive,opas,1)
    query_scores={}
    for name,cohort in matched_records["reported_cet_start"].items():
        rows=[]
        for row in cohort:
            utc=row[0]
            observations={site:dict(hour_start=utc.isoformat()+'Z',speed_m_s=values[utc][0],from_deg=values[utc][1])
                          for site,values in (("cadibona",col),("mazzucca",maz))}
            try:
                supported_observations(selected["joint_sector_speed_range_m_s"],observations)
            except ValueError:
                continue
            rows.append(row)
        query_scores[name]=metrics(rows)
    common={}
    for name in STATIONS:
        common_hours=set.intersection(*[{r[0] for r in cohort[name]} for cohort in matched_records.values()])
        common[name]={key:metrics([r for r in cohort[name] if r[0] in common_hours]) for key,cohort in matched_records.items()}
    # A previous hypothesis: apply the pass measurement at the pass cell by amplitude-only normalisation.
    # This reconstructs a diagnostic over the archived 36, without fitting any Dego observation.
    selected_cases=json.loads(index.read_bytes())["cases"]
    pass_anchor={}
    for denom in ("boundary","pass_cell"):
        errors=[]
        for r in selected_cases:
            c,d=r["cadibona"],r["dego"]
            factor=1 if denom=="boundary" else c["observed_speed_m_s"]/c["model_speed_m_s"]
            errors.append(factor*d["model_speed_m_s"]-d["observed_speed_m_s"])
        pass_anchor[denom]=dict(n=len(errors),bias=mean(errors),mae=mean(map(abs,errors)),over=sum(e>0 for e in errors))
    return dict(training="1–15 November 2026 UTC, references only; CET-start primary clock",
        test="16–30 November 2026 UTC, same observed joint wind sectors in both references; unit: m/s",
        training_record=selected, native_hour_station_check=direct, fields=fields,scores_by_clock=results,supported_query_scores=query_scores,identical_hours_across_clocks=common,
        hashes={**input_hashes,**digests,"monthly_index":sha256(index.read_bytes()).hexdigest()},
        previous_catalog_pass_normalisation=pass_anchor)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive",type=Path)
    cli.add_argument("opas",type=Path)
    cli.add_argument("runs",type=Path)
    cli.add_argument("output",type=Path)
    args=cli.parse_args()
    out=score(args.archive,args.opas,args.runs,HERE.parent/"assets/index.json")
    args.output.write_text(json.dumps(out,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
    for station,data in out["scores_by_clock"]["reported_cet_start"].items():
        print(station,data["scores"]["n_speed"],[(k,round(v["speed_mae"],3)) for k,v in data["scores"]["methods"].items()])
