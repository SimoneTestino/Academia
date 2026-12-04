"""Conditional comparison with independent wind sensors; make the clock ambiguity explicit."""
import json,hashlib
from datetime import datetime,timezone
from collections import Counter
import numpy as np
from weather import CAP,ROOT,SECTORS
from analyse import save
def main(qa_file=None):
    directory=CAP
    records=json.loads((CAP/"1043.json").read_text())
    op={datetime.strptime(r["STR_DATA_OSSERVAZIONE"],"%d-%m-%Y %H"): (float(r["VEL. VENTO"]),float(r["DIR. VENTO"])) for r in records
        if r["VALIDAZIONE"]=="OPERATORE_PRIMO_LIVELLO" and r["VEL. VENTO"] is not None and r["DIR. VENTO"] is not None}
    if qa_file is None:
        local=ROOT/"derived/wind-checks.json"
        if local.exists():
            qa_file=local
        else:
            qa_file=ROOT/"data/processed_data/Baseline/wind-checks.json"
    qa=json.loads(qa_file.read_bytes())
    if not {"NW_60","SE_60"}.issubset(qa["station_samples"]):
        raise ValueError("Both primary sectors are required. Complete both runs or call main() with a complete reference report.")
    allresults=[]
    for sid,label,alt in [("325","Bergalli",385),("116","Mombarcaro",896),("127","Bric Bertòn",773)]:
        path=directory/f"wind-{sid}.json";docs=json.loads(path.read_bytes());rows=docs["data"]
        paired={}
        availability=sum(r["wind"] is not None and r["wind_direction"] is not None for r in rows)
        for clock in ("reported_as_CET","reported_as_UTC"):
            pairs=[]
            for r in rows:
                t=datetime.fromisoformat(r["date"])
                key=(t if clock=="reported_as_CET" else t.astimezone(timezone.utc)).replace(tzinfo=None)
                if key not in op or r["wind"] is None:continue
                speed,direction=op[key]
                if speed>=.5:pairs.append((SECTORS[int(((direction+22.5)%360)//45)],float(r["wind"])/3.6,float(r["wind_direction"]) if r["wind_direction"] is not None else None))
            regimes={}
            for sector in ("NW","SE"):
                station=next(s for s in qa["station_samples"][sector+"_60"] if s["name"]==label)
                values=[v for v in pairs if v[0]==sector]
                speeds=[v[1] for v in values]
                bearings=np.radians([v[2] for v in values if v[1]>=.5 and v[2] is not None])
                c=np.mean(np.cos(bearings)) if len(bearings) else None
                s=np.mean(np.sin(bearings)) if len(bearings) else None
                direction=float(np.degrees(np.arctan2(s,c))%360) if len(bearings) else None
                med=float(np.median(speeds)) if speeds else None
                model_speed=station.get("horizontal_speed_m_s"); model_dir=station.get("from_true_deg")
                regimes[sector]={"paired_sector_hours":len(values),"direction_hours_speed_ge_0p5":len(bearings),
                                 "observed_median_m_s":med,"observed_from_circular_mean_deg":direction,
                                 "direction_resultant":float(np.hypot(s,c)) if len(bearings) else None,
                                 "reference_model_m_s":model_speed,"reference_model_from_deg":model_dir,
                                 "model_minus_observed_median_m_s":model_speed-med if model_speed is not None and med is not None else None,
                                 "signed_model_minus_observed_from_deg":float((model_dir-direction+180)%360-180) if direction is not None and model_dir is not None else None}
            paired[clock]={"screened_paired_hours":len(pairs),"sectors":regimes}
        allresults.append({"station":label,"api_station":sid,"source_url":f"https://utility.arpa.piemonte.it/api_realtime/data_pie?station_code={sid}&page_size=2000",
                          "source_sha256":hashlib.sha256(path.read_bytes()).hexdigest(),"earliest":rows[0]["date"],"latest":rows[-1]["date"],
                          "returned":len(rows),"valid_speed":sum(r["wind"] is not None for r in rows),"valid_speed_and_direction":availability,"wind_inventory_ground_m":alt,"mast_height_m":None,"source_units":"km/h, degrees from north",
                          "inside_domain":station["inside_domain"],"terrain_ground_m":station.get("ground_m"),"comparison":paired})
    save(ROOT/"derived/independent.json",{"status":"descriptive conditional check; real-time observations, mast heights and OPAS timezone unconfirmed",
        "selection":"Mazzucca hourly speed >= 0.5 m/s and sector. Piedmont median uses all paired valid speeds. Circular mean excludes independent speeds below 0.5 m/s.",
        "cases_fixed_for_month":True,"stations":allresults})

if __name__=="__main__":main()
