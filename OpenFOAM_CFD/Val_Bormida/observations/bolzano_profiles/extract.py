"""Extract meteorological columns at their native times/heights. Python 3 standard library."""
import argparse
import csv
from datetime import datetime, timedelta, timezone
from hashlib import sha256
import io
import json
from math import hypot, isfinite
from pathlib import Path
import re
from statistics import median
from zipfile import ZipFile

DATE = '2017-02-14'
CET = timezone(timedelta(hours=1))
WINDOWS = {'AM':('07:00','08:00'), 'PM':('12:45','14:15')}
WIND_HEIGHTS = tuple(range(315, 686, 10))
TEMP_HEIGHTS = tuple(range(250, 1251, 50))


def instant(value):
    return datetime.fromisoformat(value).replace(tzinfo=CET)


def local(clock):
    return instant(DATE+'T'+clock)


def read_table(archive, name):
    payload=archive.read(name).decode('utf-8-sig').replace('\r\n','\n')
    metadata,table=payload.split('*/\n',1)
    return list(csv.DictReader(io.StringIO(table),delimiter='\t')), metadata


def number(value):
    if not value.strip(): return None
    n=float(value)
    if not isfinite(n): raise ValueError(f'Unexpected non-finite observation {value}')
    return n


def union(intervals):
    merged=[]
    for a,b in sorted(intervals):
        if b<=a: raise ValueError('Nonpositive sampling interval')
        if merged and a<=merged[-1][1]: merged[-1]=(merged[-1][0],max(b,merged[-1][1]))
        else: merged.append((a,b))
    return merged


def overlap(a,b,windows):
    return sum(max(0,(min(b,v)-max(a,u)).total_seconds()) for u,v in windows)/60


def write_csv(path,rows):
    with path.open('w',newline='',encoding='utf-8') as file:
        writer=csv.DictWriter(file,fieldnames=rows[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def write_json(path,value):
    path.write_text(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False)+'\n')


def extract(archives, dest):
    dest.mkdir(parents=True,exist_ok=True)
    with ZipFile(archives/'series.zip') as archive:
        wind,wm=read_table(archive,'datasets/BTEX_SODAR.tab')
        temp,tm=read_table(archive,'datasets/BTEX_TempProfiler.tab')
        samples,sm=read_table(archive,'datasets/BTEX_SF6.tab')
    for metadata,number_id,licence in ((wm,'898758','CC-BY-4.0'),(tm,'898759','CC-BY-NC-4.0'),(sm,'898757','CC-BY-NC-4.0')):
        assert f'PANGAEA.{number_id}' in metadata and f'({licence})' in metadata
    fields=['U','V','W']
    wind_out=[];temp_out=[];summary={}
    temp_columns={int(re.search(r'at (\d+) m',k)[1]):k for k in temp[0] if k.startswith('TTT [°C]')}
    assert tuple(temp_columns)==TEMP_HEIGHTS
    for phase,(first,last) in WINDOWS.items():
        window=[(local(first),local(last))]
        # Identifiers start M for the morning and A for the afternoon.
        sr=[r for r in samples if r['Sample ID'].startswith({'AM':'M','PM':'A'}[phase])]
        sample_windows=union([(instant(r['Date/Time (sampling start)']),instant(r['Date/Time (sampling end)'])) for r in sr])
        print_window=lambda w:[x.isoformat(timespec='minutes') for x in w]
        info={'release_window_CET':print_window(window[0]),'sampler_coverage_CET':list(map(print_window,sample_windows)),
              'source_sampling_intervals':len(sr),'wind_release_profiles':{},'mtp_release_times':[]}
        for row in wind:
            end=instant(row['Date/Time (UTC+1)']);start=end-timedelta(minutes=30)
            release=overlap(start,end,window);sampling=overlap(start,end,sample_windows)
            if not (release or sampling): continue
            z=int(row['Elevation [m a.s.l.]'])
            assert z in WIND_HEIGHTS
            quality={k:int(row[f'Flag ({k})']) for k in fields}
            components={k:number(row[f'{k} [m/s] (vertical profile)']) if quality[k] in (10,11) else None for k in fields}
            case={'window':phase,'start_CET':start.isoformat(timespec='minutes'),'end_CET':end.isoformat(timespec='minutes'),
                  'release_overlap_min':int(release),'sampler_union_overlap_min':int(sampling),'z_ASL_m':z,
                  'z_AGL_m':z-245,'z_above_antenna_m':z-285}
            for k in fields:
                case[k+'_m_s']=components[k]
                case[k+'_QCC']=quality[k]
            valid=all(components[k] is not None for k in ('U','V'))
            case['horizontal_speed_from_UV_m_s']=round(hypot(components['U'],components['V']),6) if valid else None
            case['provider_error_code']=int(row['Comment (0: no error; 256: ground clut...)'])
            wind_out.append(case)
            if release:
                slot=info['wind_release_profiles'].setdefault(end.strftime('%H:%M'),{'overlap_min':int(release),'uv_levels':[], 'w_levels':[], 'flag256_uv_levels':[]})
                if valid:slot['uv_levels'].append(z)
                if components['W'] is not None:slot['w_levels'].append(z)
                if valid and case['provider_error_code']==256:slot['flag256_uv_levels'].append(z)
        gradients=[]
        for row in temp:
            t=instant(row['Date/Time (UTC+1)'])
            inside=window[0][0]<=t<=window[0][1]
            in_samples=any(a<=t<=b for a,b in sample_windows)
            if not (inside or in_samples): continue
            profile={z:number(row[temp_columns[z]]) for z in TEMP_HEIGHTS}
            for z,c in profile.items():
                previous=profile.get(z-50)
                temp_out.append({'window':phase,'timestamp_CET':t.isoformat(timespec='minutes'),'during_release':int(inside),
                    'during_sampler_coverage':int(in_samples),'z_ASL_m':z,'z_AGL_m':z-238,'z_above_MTP_m':z-250,
                    'T_observed_C':c,'T_K':round(c+273.15,3) if c is not None else None,
                    'gradient_over_preceding_50m_K_km':round((c-previous)*20,4) if None not in (previous,c) else None})
            if inside:
                info['mtp_release_times'].append(t.strftime('%H:%M'))
                if profile[250] is not None and profile[350] is not None:
                    gradients.append(round((profile[350]-profile[250])*10,4))
        for slot in info['wind_release_profiles'].values():
            slot['uv_missing_ASL_m']=[z for z in WIND_HEIGHTS if z not in slot['uv_levels']]
            slot['w_missing_ASL_m']=[z for z in WIND_HEIGHTS if z not in slot['w_levels']]
        info['mtp_250_350m_gradients_K_per_km']={'per_timestamp':gradients,'median':median(gradients),'min':min(gradients),'max':max(gradients)}
        info['mtp_release_valid_by_time']={ts:sum(r['T_observed_C'] is not None for r in temp_out if r['window']==phase and ts==r['timestamp_CET'][11:16]) for ts in info['mtp_release_times']}
        summary[phase]=info
    assert len({(r['window'],r['end_CET'],r['z_ASL_m']) for r in wind_out})==len(wind_out)
    assert len({(r['window'],r['timestamp_CET'],r['z_ASL_m']) for r in temp_out})==len(temp_out)
    write_csv(dest/'sodar_observed.private.csv',wind_out)
    write_csv(dest/'mtp_observed.private.csv',temp_out)
    write_json(dest/'profiles.private.json',{'campaign_date':DATE,'timezone':'UTC+01:00','instruments':{
      'sodar':{'station_elevation_ASL_m':245,'height_above_ground_m':40,'sample_layer_thickness_m':30,'nominal_gate_spacing_m':10,'timestamp':'end of preceding 30 min average','units':'m/s, U east, V north, W up','component_qc':[10,11],'provider_error_256':'horizontal ground clutter detected and removed; retain flag'},
      'MTP':{'station_elevation_ASL_m':238,'height_above_ground_m':12,'retrieval_spacing_m':50,'cadence_min':10,'timestamp':'reported time of profile; averaging interval unspecified','measurement':'MTP-5HE radiometric retrieval, temperature in degrees Celsius','provider_point_qc':'no component-level quality flag supplied'}},
      'instruments_at_separate_sites':True,'pressure_profile_supplied':False,'source_dois':{'wind':'10.1594/PANGAEA.898758','temperature':'10.1594/PANGAEA.898759','sampling_times':'10.1594/PANGAEA.898757','paper':'10.5194/essd-12-277-2020'},
      'licences':{'SODAR_tabular':'CC BY 4.0','MTP_tabular':'CC BY-NC 4.0','sampler_times_tabular':'CC BY-NC 4.0','combined_tables_and_figures':'Local research; include materials under CC BY-NC 4.0'},'series_sha256':sha256((archives/'series.zip').read_bytes()).hexdigest(),'by_window':summary})

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('archives',type=Path);p.add_argument('destination',type=Path)
    a=p.parse_args();extract(a.archives,a.destination)
