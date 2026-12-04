"""Summarise the actual observation hour, phase and wind sector without inventing timestamps."""
from collections import Counter
from datetime import datetime
import hashlib,json,math
from pathlib import Path
import numpy as np
from pyproj import Proj

ROOT=Path(__file__).resolve().parents[1]
CAP=ROOT/"data/raw_data"
SECTORS="N NE E SE S SW W NW".split()
def weather():
    p=CAP/"1043.json"
    d=json.loads(p.read_bytes())
    rows=[]
    for r in d:
        if r["VALIDAZIONE"]!="OPERATORE_PRIMO_LIVELLO": continue
        if r["VEL. VENTO"] is None or r["DIR. VENTO"] is None:continue
        stamp=datetime.strptime(r["STR_DATA_OSSERVAZIONE"],"%d-%m-%Y %H")
        speed,bearing=map(float,(r["VEL. VENTO"],r["DIR. VENTO"]))
        assert 0<=bearing<=360 and speed>=0
        rows.append((stamp,speed,bearing,SECTORS[int(((bearing+22.5)%360)//45)]))
    assert len({r[0] for r in rows})==len(rows)==720
    stable=[r for r in rows if r[1]>=.5]
    def group(group):
        if not group:return {"n":0}
        a=np.radians([r[2] for r in group])
        c,s=np.cos(a).mean(),np.sin(a).mean()
        return dict(n=len(group),speed_median=float(np.median([r[1] for r in group])),
                    speed_mean=float(np.mean([r[1] for r in group])),
                    from_circular_mean_deg=float(np.degrees(np.arctan2(s,c))%360),
                    direction_resultant=float(np.hypot(s,c)))
    by_sector={k:group([r for r in stable if r[3]==k]) for k in SECTORS}
    by_hour=[{"reported_hour":h,"all":group([r for r in rows if r[0].hour==h]),
              "frequency_speed_ge_0p5":dict(Counter(r[3] for r in stable if r[0].hour==h))}
             for h in range(24)]
    convergence=Proj("EPSG:32632").get_factors(8.28381,44.38325).meridian_convergence
    j=dict(station="OPAS 1043 • Mazzucca",period=["2026-11-01","2026-11-30"],observations=len(rows),
           hours_below_0p5=len(rows)-len(stable),missing=0,threshold_m_s=.5,
           hours_convention="OPAS reported hour; time-zone offset unconfirmed",station_height_m=None,
           url="https://opas.isprambiente.it/ws/val/SV-MAZZUCCA-MONTENOTTE.json",
           sha256=hashlib.sha256(p.read_bytes()).hexdigest(),licence="IODL 2.0",
           grid_convergence_at_station_deg=convergence,sectors=by_sector,by_reported_hour=by_hour)
    (ROOT/"derived").mkdir(exist_ok=True)
    (ROOT/"derived/observations.json").write_text(json.dumps(j,indent=2,ensure_ascii=False)+"\n")
    return j
if __name__=="__main__": print(weather()["sectors"])
