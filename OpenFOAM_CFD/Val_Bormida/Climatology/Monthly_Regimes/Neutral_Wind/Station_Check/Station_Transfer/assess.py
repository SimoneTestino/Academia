"""Fit once, reproduce the selected-hour discrepancy and compare on separate periods."""
import argparse
from collections import defaultdict
from datetime import datetime
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from November_Vectors.compare import moving, omirl, sector, vector
from evaluate import fit as fit_old
from evaluate import metrics
from model import features, fit, predict

PASS, LOCAL = 'ME00200','ME00338'


def dump(path, obj):
    path.write_text(json.dumps(obj, indent=2, allow_nan=False)+'\n')


def paired(archive, periods):
    records, hashes = {}, {}
    for period in periods:
        data = {}
        for site in (PASS,LOCAL):
            path = archive/f'{site}_{period}.csv'
            data[site], hashes[path.name] = omirl(path)
        matches = data[PASS].keys() & data[LOCAL].keys()
        if any(t in records or t.year != int(period[:4]) for t in matches):
            raise ValueError('Overlapping or misdated extraction')
        if period == '2026_01-10' and any(t.month>10 for t in matches):
            raise ValueError('Unexpected month in fresh verification data')
        if period == '2026_11' and any(t.month!=11 for t in matches):
            raise ValueError('Unexpected timestamp in November data')
        for t in matches:
            records[t] = (*data[PASS][t], *data[LOCAL][t])
    return records,hashes


def inputs(hours,records):
    return np.array([records[t] for t in hours],dtype=float).T


def pass_class(speed,bearing):
    return 'CALM' if speed < .5 else sector(bearing) if moving(speed,bearing) else 'UNKNOWN'


def week_interval(hours, values):
    """Paired uncertainty under exchangeable calendar weeks, with unequal hours per week."""
    groups = defaultdict(list)
    for t, value in zip(hours, values):
        week_year, week, _ = t.isocalendar()
        groups[week_year,week].append(float(value))
    weights = np.array([len(rows) for rows in groups.values()])
    totals = np.array([sum(rows) for rows in groups.values()])
    generator = np.random.default_rng(20261203)
    draws = generator.integers(len(weights), size=(3000,len(weights)))
    distribution = totals[draws].sum(axis=1)/weights[draws].sum(axis=1)
    return {'weeks':len(weights), 'mean':float(np.mean(values)),
            'interval_95':np.quantile(distribution,[.025,.975]).tolist()}


def summary(hours, records, fitted, climate, old_lines):
    ps, pb, ds, db = inputs(hours,records)
    corrected, corrected_vec = predict(fitted,features(hours,ps,pb))
    lines, default, climate_speed = old_lines
    previous = []
    for t,s,b in zip(hours,ps,pb):
        offset, slope = lines.get((pass_class(s,b),t.hour//6),default)
        previous.append(max(0.,offset+slope*s))
    cs = np.array([climate_speed[t.month,t.hour//6] for t in hours])
    estimates={'raw_pass':ps, 'historical_climatology':cs, 'previous_scalar_transfer':np.array(previous), 'station_transfer':corrected}
    speed = {key:metrics(ds, values) for key,values in estimates.items()}
    moving_both=np.array([moving(s,b) and moving(v,d) for s,b,v,d in zip(ps,pb,ds,db)])
    raw=np.deg2rad(pb[moving_both])
    obs=np.deg2rad(db[moving_both])
    target=-ds[moving_both,None]*np.column_stack((np.sin(obs),np.cos(obs)))
    climate_vec=np.array([climate[t.month,t.hour//6] for t in hours])[moving_both]
    raw_vec=-ps[moving_both,None]*np.column_stack((np.sin(raw),np.cos(raw)))
    vec={}
    for name,pred in {'raw_pass':raw_vec,'historical_climatology':climate_vec,'station_transfer': corrected_vec[moving_both]}.items():
        if not np.isfinite(pred).all():
            raise ValueError('Indeterminate vector prediction in validation cohort')
        delta=pred-target
        positive=np.linalg.norm(pred,axis=1) > 1e-12
        if positive.any():
            cross=np.arctan2(pred[positive,1],pred[positive,0])-np.arctan2(target[positive,1],target[positive,0])
            deg=np.abs((np.rad2deg(cross)+180)%360-180)
        vec[name]={'n':len(target),'mae_m_s':float(np.linalg.norm(delta,axis=1).mean()),
                   'east_bias':float(delta[:,0].mean()),'north_bias':float(delta[:,1].mean()),
                   'mae_bearing_deg':float(deg.mean()) if positive.any() else None,'bearing_n':int(positive.sum())}
    bands={}
    for label,mask in {'calm_lt_0.5':ds<.5,'0.5_to_2':(ds>=.5)&(ds<2),'2_to_4':(ds>=2)&(ds<4),'at_least_4':ds>=4}.items():
        if mask.any():
            bands[label]={k:metrics(ds[mask],v[mask]) for k,v in estimates.items()}
    intervals = {}
    if len(hours) > 36:
        intervals['signed_speed_bias'] = week_interval(hours, corrected-ds)
        for baseline in ('historical_climatology','previous_scalar_transfer'):
            delta = abs(corrected-ds)-abs(estimates[baseline]-ds)
            intervals['speed_mae_minus_'+baseline] = week_interval(hours, delta)
        delta = np.linalg.norm(corrected_vec[moving_both]-target,axis=1)-np.linalg.norm(climate_vec-target,axis=1)
        intervals['vector_mae_minus_historical_climatology'] = week_interval(
            [t for t,keep in zip(hours,moving_both) if keep], delta)
    return {'paired_speed_hours':len(hours),'first_utc':hours[0].isoformat()+'Z','last_utc':hours[-1].isoformat()+'Z',
            'mean_speed_observed':float(ds.mean()),'mean_pass_speed':float(ps.mean()),'speeds':speed,
            'vectors_on_joint_moving_cohort':vec,'speed_by_observed_local_band':bands,
            'paired_utc_week_bootstrap':intervals}


def run(archive,out,index):
    cases=json.loads(index.read_bytes())['cases']
    case_hours={datetime.fromisoformat(c['utc_start'][:-1]):c for c in cases}
    banned={datetime.fromisoformat(c[k][:-1]).date() for c in cases for k in ('utc_start','selected_utc_start')}
    periods=['2021','2022','2023','2024','2025','2026_01-10','2026_11']
    records,hashes=paired(archive,periods)
    train=sorted(t for t in records if t.year <= 2024 and t.date() not in banned)
    phases={'catalogue_selected_hours':sorted(case_hours),
            'year_2025_excluding_catalogue_dates':sorted(t for t in records if t.year==2025 and t.date() not in banned),
            'new_jan_oct_2026':sorted(t for t in records if t.year==2026 and t.month<=10),
            'previously_studied_nov_2026':sorted(t for t in records if t.year==2026 and t.month==11)}
    sets=[{t.date() for t in group} for group in [train,*phases.values()]]
    if any(a&b for i,a in enumerate(sets) for b in sets[i+1:]):
        raise ValueError('Training and evaluation share UTC days')
    ps,pb,ds,db=inputs(train,records)
    fitted=fit(features(train,ps,pb),ds,db)
    fitted['training']={'years':[2021,2024], 'n_hours':len(train), 'pass_speed_range_m_s':[float(ps.min()),float(ps.max())],
                        'excluded_dates':sorted(t.isoformat() for t in banned),
                        'source_sha256':{k:v for k,v in hashes.items() if int(k[8:12])<=2024}}
    out.mkdir(exist_ok=True,parents=True)
    dump(out/'parameters.json',fitted)
    old=fit_old(train,{t:(s,d,pass_class(s,b),None) for t,(s,b,d,_) in records.items()})
    vector_climate=defaultdict(list)
    for t in train:
        _,_,s,b=records[t]
        if moving(s,b):
            z=vector(s,b)
            vector_climate[t.month,t.hour//6].append([z.real,z.imag])
    climate={k:np.mean(v,axis=0) for k,v in vector_climate.items()}
    scores={name:summary(hours,records,fitted,climate,old) for name,hours in phases.items()}
    local=[]; field=[]
    for t,c in sorted(case_hours.items()):
        s,_,d,_=records[t]
        if (d,s)!=(c['dego']['observed_speed_m_s'],c['cadibona']['observed_speed_m_s']):
            raise ValueError('Selected source hour does not agree with the recorded forcing')
        local.append(d); field.append(c['dego']['model_speed_m_s'])
    scores['catalogue_selected_hours']['solved_neutral_rans']=metrics(local,field)
    report={'units':'m/s unless otherwise indicated','method':'Contemporaneous observation-based transfer at Dego',
            'source_sha256':hashes,'catalogue_sha256':hashlib.sha256(index.read_bytes()).hexdigest(),
            'parameters_sha256':hashlib.sha256((out/'parameters.json').read_bytes()).hexdigest(),
            'training_speed_hours':len(train),'training_moving_vector_hours':int(np.sum((ds>=.5)&(db>0)&(db<=360))),
            'phases':scores}
    dump(out/'scores.json',report)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('archive',type=Path)
    cli.add_argument('--out',type=Path,default=HERE)
    cli.add_argument('--index',type=Path,default=HERE.parents[1]/'assets/index.json')
    args=cli.parse_args()
    run(args.archive,args.out,args.index)
