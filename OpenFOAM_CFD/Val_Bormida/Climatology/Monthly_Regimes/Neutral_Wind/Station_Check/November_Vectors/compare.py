"""Compare hourly speed and horizontal vectors for two terrain response libraries at Dego."""
import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime, timedelta
from hashlib import sha256
import io
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PASS, VALLEY = "ME00200", "ME00338"
SECTORS = ("N","NE","E","SE","S","SW","W","NW")
THRESHOLD = 0.5
SHIFT = {"reported_utc_start":0,"reported_cet_start":1,"reported_cet_end":2}


def omirl(path):
    body=path.read_bytes()
    receipt=json.loads(path.with_suffix(".json").read_bytes())
    assert sha256(body).hexdigest()==receipt["sha256"]
    result={"speed":{},"bearing":{}}
    field=None
    for row in csv.reader(io.StringIO(body.decode("cp1252"))):
        if not row:
            continue
        if row[0]=="Parametro":
            if "Gradi_Nord" in row[1]:
                field="bearing"
            elif "(m/s)" in row[1]:
                field="speed"
            else:
                raise ValueError(row)
        elif len(row)==5 and row[-1]=="Sì":
            start,end=[datetime.strptime(v,"%d/%m/%Y %H:%M") for v in row[:2]]
            assert end-start==timedelta(hours=1) and start.minute==0 and row[3]=="Tutti i dati"
            value=float(row[2])
            if math.isfinite(value) and (field!="speed" or value>=0):
                assert start not in result[field]
                result[field][start]=value
    return {t:(s,result["bearing"].get(t)) for t,s in result["speed"].items()},receipt["sha256"]


def moving(speed, bearing):
    return speed>=THRESHOLD and bearing is not None and 0<bearing<=360


def vector(speed, bearing):
    # Complex plane: eastward + i*northward (velocity towards; bearing is wind FROM).
    theta=math.radians(bearing)
    return complex(-speed*math.sin(theta),-speed*math.cos(theta))


def error_deg(a,b):
    return abs((a-b+180)%360-180)


def sector(bearing):
    return SECTORS[math.floor((bearing+22.5)/45)%8]


def from_deg(v):
    return math.degrees(math.atan2(-v.real,-v.imag))%360


def field_response(field, denominator):
    return vector(*field["model_at_dego"])/vector(*field[denominator])


def nearest_response(catalog,bearing,denominator):
    # Equal weight among trials at exactly the same closest direction.
    gaps=[error_deg(row["boundary"][1],bearing) for row in catalog]
    delta=min(gaps)
    if delta>22.5+1e-8:
        return None
    nearest=[row for row,gap in zip(catalog,gaps) if abs(gap-delta)<1e-8]
    unique={row["native_U_sha256"]:row for row in nearest}
    return np.mean([field_response(row,denominator) for row in unique.values()])


def metrics(rows):
    if not rows:
        return {"n_speed":0,"n_vector":0}
    out={}
    for name in rows[0][4]:
        target=np.array([r[2] for r in rows])
        prediction=np.array([r[4][name][0] for r in rows])
        signed=prediction-target
        s={"speed_bias":float(signed.mean()),"speed_mae":float(abs(signed).mean()),
           "speed_rmse":float(np.sqrt(np.mean(signed**2)))}
        subset=[r for r in rows if r[3] is not None]
        if subset:
            o=np.asarray([r[3] for r in subset])
            y=np.asarray([r[4][name][1] for r in subset])
            diff=y-o
            s.update(vector_mae=float(np.mean(abs(diff))),vector_rmse=float(np.sqrt(np.mean(abs(diff)**2))),
                east_bias=float(diff.real.mean()),north_bias=float(diff.imag.mean()))
            directed=[error_deg(from_deg(a),from_deg(b)) for a,b in zip(o,y) if abs(b)>=THRESHOLD]
            if directed:
                s.update(direction_mae_degrees=float(np.mean(directed)),direction_hours=len(directed))
        out[name]=s
    return {"n_speed":len(rows),"n_vector":sum(r[3] is not None for r in rows),"methods":out}


def interval(rows, method, baseline, vector_score):
    # Whole UTC days are paired clusters, preserving their within-day temporal correlation.
    grouped=defaultdict(list)
    for t,_,speed,obs,pred in rows:
        if vector_score and obs is None:
            continue
        index=1 if vector_score else 0
        target=obs if vector_score else speed
        grouped[t.date()].append(abs(pred[method][index]-target)-abs(pred[baseline][index]-target))
    days=sorted(grouped)
    if len(days)<2:
        return None
    sums=np.array([sum(grouped[t]) for t in days])
    sizes=np.array([len(grouped[t]) for t in days])
    rng=np.random.default_rng(411)
    choices=rng.integers(len(days),size=(3000,len(days)))
    intervals=np.quantile(sums[choices].sum(axis=1)/sizes[choices].sum(axis=1),[.025,.975])
    return {"delta_mae":float(sums.sum()/sizes.sum()),"ci95_day_bootstrap":intervals.tolist(),"utc_days":len(days)}


def run(archive,opas,source):
    fields=json.loads(source.read_bytes())["fields"]
    cad=[r for r in fields if r["family"]=="Cadibona"]
    maz={r["id"][:2]:r for r in fields if r["family"]=="Mazzucca"}
    excluded={datetime.fromisoformat(r[key].rstrip("Z")) for r in cad for key in ("utc","selected_utc")}
    hashes={"model_catalog":sha256(source.read_bytes()).hexdigest(), "opas_1043":sha256(opas.read_bytes()).hexdigest()}
    local,hashes["dego_nov"]=omirl(archive/f"{VALLEY}_2026_11.csv")
    cross,hashes["pass_nov"]=omirl(archive/f"{PASS}_2026_11.csv")
    assert len(local)==len(cross)==720 and not set(local)&excluded
    cairo={}
    for row in json.loads(opas.read_bytes()):
        if row["VALIDAZIONE"]=="OPERATORE_PRIMO_LIVELLO" and all(row[x] is not None for x in ("VEL. VENTO","DIR. VENTO")):
            t=datetime.strptime(row["STR_DATA_OSSERVAZIONE"],"%d-%m-%Y %H")
            assert t not in cairo
            speed,bearing=float(row["VEL. VENTO"]),float(row["DIR. VENTO"])
            assert speed>=0 and 0<=bearing<=360
            cairo[t]=(speed,bearing or 360)
    assert len(cairo)==720
    # A legitimate zero-degree meteorological north is 360 in OMIRL; OPAS reports 0..360.
    samples=defaultdict(list)
    catalog_observations={}
    for y in range(2021,2026):
        h,hashes[f"dego_{y}"]=omirl(archive/f"{VALLEY}_{y}.csv")
        for t,(speed,bearing) in h.items():
            if t in excluded:
                catalog_observations[t]=(speed,bearing)
            if y<=2024 and t.month==11 and t not in excluded:
                samples[t.hour//6].append((speed,vector(speed,bearing) if moving(speed,bearing) else None))
    climate={k:(float(np.mean([s for s,_ in pairs])),np.mean([v for _,v in pairs if v is not None])) for k,pairs in samples.items()}
    # Mean vector is conditional on valid moving winds, like the evaluation vector cohort.
    assert sorted(climate)==list(range(4))
    summaries={}
    rows_by_shift={}
    for interpretation,shift in SHIFT.items():
        rows=[]
        coverage=Counter()
        for t,(target,bearing) in sorted(local.items()):
            coverage["target_speed"]+=1
            q=cairo.get(t+timedelta(hours=shift))
            if q is None or t not in cross:
                continue
            coverage["paired_inputs"]+=1
            if not moving(*q) or sector(q[1]) not in maz:
                continue
            coverage["mazzucca_supported"]+=1
            pass_speed,pass_from=cross[t]
            if not moving(pass_speed,pass_from):
                continue
            ratio=nearest_response(cad,pass_from,"boundary")
            if ratio is None:
                continue
            coverage["both_supported"]+=1
            case=maz[sector(q[1])]
            pass_vec=vector(pass_speed,pass_from)
            local_input=vector(*q)
            cairo_response=field_response(case,"boundary")
            used={
                "raw_cadibona":pass_vec, "raw_mazzucca":local_input,
                "cadibona_rans":pass_vec*ratio, "cadibona_speed_only":pass_vec*abs(ratio),
                "cadibona_reference_normalised":pass_vec*nearest_response(cad,pass_from,"model_at_reference"),
                "mazzucca_rans":local_input*cairo_response,
                "mazzucca_speed_only":local_input*abs(cairo_response),
                "mazzucca_reference_normalised":local_input*field_response(case,"model_at_reference"),
                "mazzucca_unscaled_case":vector(*case["model_at_dego"]),
            }
            predictions={label:(abs(val),val) for label,val in used.items()}
            predictions["dego_climatology"]=climate[t.hour//6]
            rows.append((t,case["id"][:2],target,vector(target,bearing) if moving(target,bearing) else None,predictions))
        rows_by_shift[interpretation]=rows
        pairs=[("cadibona_rans","raw_cadibona"),("cadibona_reference_normalised","raw_cadibona"),
               ("mazzucca_rans","raw_mazzucca"),("mazzucca_reference_normalised","raw_mazzucca"),
               ("mazzucca_rans","dego_climatology"),("cadibona_rans","dego_climatology"),
               ("mazzucca_rans","cadibona_rans"),("mazzucca_rans","mazzucca_speed_only"),
               ("cadibona_rans","cadibona_speed_only")]
        delta={a+"__minus__"+b:{"scalar":interval(rows,a,b,False),"vector":interval(rows,a,b,True)} for a,b in pairs}
        summaries[interpretation]={"coverage":dict(coverage),"all":metrics(rows),
            "by_mazzucca_sector":{k:metrics([r for r in rows if r[1]==k]) for k in maz},"paired_differences":delta}
    common=set.intersection(*[{r[0] for r in rows} for rows in rows_by_shift.values()])
    all_shifts={k:metrics([r for r in rows if r[0] in common]) for k,rows in rows_by_shift.items()}
    in_sample=[]
    for field in cad:
        speed,bearing=catalog_observations[datetime.fromisoformat(field["utc"].rstrip("Z"))]
        incoming=vector(*field["boundary"])
        absolute=vector(*field["model_at_dego"])
        corrected=incoming*field_response(field,"model_at_reference")
        preds={k:(abs(v),v) for k,v in [("raw_pass",incoming),("original_field",absolute),("normalised_at_pass",corrected)]}
        in_sample.append((None,None,speed,vector(speed,bearing) if moving(speed,bearing) else None,preds))
    return {"units":{"speeds_and_vector_errors":"m/s","bearing_errors":"degree"},"inputs_sha256":hashes,
        "unique_cadibona_velocity_fields":len({row["native_U_sha256"] for row in cad}),
        "unique_cadibona_inlet_bearings_deg":sorted({r["boundary"][1] for r in cad}),
        "climatology_training_november_observations":sum(len(v) for v in samples.values()),
        "physically_solved_catalogue_hours_in_sample":metrics(in_sample),
        "november":summaries,"hours_supported_for_all_three_clocks":all_shifts}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("omirl",type=Path)
    parser.add_argument("opas",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("--models",type=Path,default=HERE/"model_catalog.json")
    args=parser.parse_args()
    result=run(args.omirl,args.opas,args.models)
    args.out.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+"\n")
