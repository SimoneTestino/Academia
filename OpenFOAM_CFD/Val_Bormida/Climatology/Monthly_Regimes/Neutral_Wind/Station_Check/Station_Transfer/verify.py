"""Independent scalar reconstruction of the fitted model and metrics on the additional extract."""
import argparse
from datetime import datetime
import hashlib
import json
import math
from pathlib import Path
import sys
import subprocess
import calendar

import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from November_Vectors.compare import omirl


def reconstruct(t,speed,bearing):
    d=2*math.pi*t.hour/24
    y=2*math.pi*(t.timetuple().tm_yday-1)/(365+int(calendar.isleap(t.year)))
    h=[math.sin(d),math.cos(d),math.sin(2*d),math.cos(2*d)]
    a=[math.sin(y),math.cos(y)]
    temporal=[1,*h,*a,*[v*w for v in h for w in a]]
    missing=bearing is None or not 0 < bearing <= 360
    theta=math.radians(bearing) if not missing else 0
    east=-math.sin(theta) if speed>=.5 and not missing else 0
    north=-math.cos(theta) if speed>=.5 and not missing else 0
    winds=[1,speed,east,north,east*speed,north*speed,float(missing and speed>=.5)]
    return [v*w for v in temporal for w in winds][1:]


def verify(archive, directory):
    m=json.loads((directory/'parameters.json').read_bytes())
    scores=json.loads((directory/'scores.json').read_bytes())
    assert hashlib.sha256((directory/'parameters.json').read_bytes()).hexdigest()==scores['parameters_sha256']
    assert len(m['training']['source_sha256'])==8
    for name,digest in scores['source_sha256'].items():
        assert hashlib.sha256((archive/name).read_bytes()).hexdigest()==digest
    for name in m['training']['source_sha256']:
        year=int(name[8:12])
        assert 2021<=year<=2024
    idx=json.loads((HERE.parents[1]/'assets/index.json').read_bytes())
    excluded={datetime.fromisoformat(c[k][:-1]).date().isoformat() for c in idx['cases'] for k in ('utc_start','selected_utc_start')}
    assert set(m['training']['excluded_dates'])==excluded
    d,_=omirl(archive/'ME00338_2026_01-10.csv')
    p,_=omirl(archive/'ME00200_2026_01-10.csv')
    hours=sorted(d.keys() & p.keys())
    X=np.array([reconstruct(t,*p[t]) for t in hours])
    out=[]
    for field in ('speed','direction'):
        coeff=m[field]
        slopes=np.asarray(coeff['coef'])/np.asarray(coeff['scale']).reshape((-1,)+(1,)*(np.ndim(coeff['coef'])-1))
        intercept=coeff['offset']-np.asarray(coeff['mean']) @ slopes
        out.append(intercept+X @ slopes)
    speeds=np.maximum(0,out[0])
    target=np.array([d[t][0] for t in hours]); signed=speeds-target
    phase=scores['phases']['new_jan_oct_2026']
    assert len(hours)==phase['paired_speed_hours']
    for value,key in ((np.mean(signed),'bias'),(np.mean(abs(signed)),'mae'),(np.sqrt(np.mean(signed**2)),'rmse')):
        assert abs(phase['speeds']['station_transfer'][key]-value)<1e-10
    errors=[]
    for i,t in enumerate(hours):
        s,b=d[t]; upstream,az=p[t]
        if min(s,upstream)<.5 or any(v is None or not 0<v<=360 for v in (b,az)):
            continue
        x,y=out[1][i]
        angle=math.atan2(-x,-y)
        # Law of cosines on the two magnitudes and meteorological angles.
        errors.append(math.sqrt(max(0,s*s+speeds[i]**2-2*s*speeds[i]*math.cos(angle-math.radians(b)))))
    vec=phase['vectors_on_joint_moving_cohort']['station_transfer']
    assert len(errors)==vec['n'] and abs(np.mean(errors)-vec['mae_m_s'])<1e-10
    cases=idx['cases']
    dego=np.asarray([c['dego']['observed_speed_m_s'] for c in cases])
    field=np.asarray([c['dego']['model_speed_m_s'] for c in cases])
    assert len(dego)==36 and (field>dego).sum()==35
    assert abs(np.abs(field-dego).mean()-scores['phases']['catalogue_selected_hours']['solved_neutral_rans']['mae'])<1e-10
    example = [sys.executable,str(HERE/'model.py')]
    options = ['4.5','315','--parameters',str(directory/'parameters.json')]
    one = json.loads(subprocess.check_output([*example,'2026-10-10T12:00Z',*options]))
    two = json.loads(subprocess.check_output([*example,'2026-10-10T14:00+02:00',*options]))
    assert one == two and one['utc_start']=='2026-10-10T12:00Z' and one['pass_speed_within_training_range']
    assert m['training']['pass_speed_range_m_s'][0] <= 0.1 and m['training']['pass_speed_range_m_s'][1] > 4.5
    print(f"Verified the original 36 pairs, 8 training digests, all source hashes, {len(hours)} new speed estimates and {len(errors)} vector differences.")


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('archive',type=Path)
    cli.add_argument('--results',type=Path,default=HERE)
    args=cli.parse_args()
    verify(args.archive,args.results)
