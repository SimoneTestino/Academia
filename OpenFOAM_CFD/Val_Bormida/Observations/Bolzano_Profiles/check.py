"""Independently check the extraction against the authors' original files (no extract imports)."""
import argparse
import csv
from collections import Counter, defaultdict
from datetime import datetime
from decimal import Decimal as D
from hashlib import sha256
from io import StringIO
import json
from math import asin, cos, radians, sin, sqrt
from pathlib import Path
from statistics import median
from zipfile import ZipFile

DATE = '2017-02-14'
RELEASE = {'AM': (420, 480), 'PM': (765, 855)}
SAMPLING = {'AM': (510, 650), 'PM': (790, 1000)}
GOOD = {10, 11}


def clock(text):
    date = datetime.fromisoformat(text)
    return 60 * date.hour + date.minute


def original_rows(payload):
    return list(csv.DictReader([line for line in payload.decode('utf-8-sig').splitlines() if line.strip()], delimiter='\t'))


def read_output(path, stamp):
    with path.open(encoding='utf-8') as file:
        rows = list(csv.DictReader(file))
    assert all(r[stamp].startswith(DATE + 'T') and r[stamp].endswith('+01:00') for r in rows)
    keyed = {(r['window'], clock(r[stamp]), int(r['z_ASL_m'])): r for r in rows}
    assert len(keyed) == len(rows)
    return keyed


def overlap_minutes(t, interval):
    return sum(interval[0] <= minute < interval[1] for minute in range(t - 30, t))


def maybe_number(text):
    return D(text) if text.strip() else None


def audit(archives, out):
    src = archives / 'original.zip'
    with ZipFile(src) as z:
        members = {n: z.read('OriginalFiles/' + n) for n in ('BTEX_SODAR.dat','BTEX_TemperatureProfiler.dat','Falocchi_etal_BTEX_DataSet_Metadata.pdf')}
    raw_w = original_rows(members['BTEX_SODAR.dat'])
    raw_t = original_rows(members['BTEX_TemperatureProfiler.dat'])
    wind = read_output(out/'sodar_observed.private.csv', 'end_CET')
    temp = read_output(out/'mtp_observed.private.csv', 'timestamp_CET')
    checked_w, checked_t = set(), set()
    wind_good = defaultdict(Counter)
    temp_good = Counter()
    gradients = defaultdict(list)
    flags = Counter()
    coords = {}
    for native in raw_w:
        ts = native['DataTime']
        if not ts.startswith(DATE): continue
        coords['SODAR'] = tuple(float(native[k]) for k in ('Lat.', 'Lon.'))
        t, z = clock(ts), int(native['Alt.'])
        for phase in RELEASE:
            release = overlap_minutes(t, RELEASE[phase])
            sampling = overlap_minutes(t, SAMPLING[phase])
            if not (release or sampling): continue
            key = phase, t, z
            assert key not in checked_w
            checked_w.add(key)
            c = wind[key]
            assert int(c['release_overlap_min']) == release and int(c['sampler_union_overlap_min']) == sampling
            assert clock(c['start_CET']) == t-30 and c['start_CET'].endswith('+01:00')
            assert int(c['z_AGL_m']) == z-245 and int(c['z_above_antenna_m']) == z-285
            assert native['error'] == c['provider_error_code']
            observed = {}
            for k in 'UVW':
                flag = int(native[k+'[QCC]'])
                assert int(c[k+'_QCC']) == flag
                val = maybe_number(native[k]) if flag in GOOD else None
                assert val == maybe_number(c[k+'_m_s'])
                observed[k] = val
                flags[(k,flag)] += 1
            if observed['U'] is not None and observed['V'] is not None:
                speed = (observed['U']**2 + observed['V']**2).sqrt()
                assert abs(speed-D(c['horizontal_speed_from_UV_m_s'])) <= D('0.0000005')
                if release: wind_good[(phase,t)]['UV'] += 1
                if native['error'] == '256' and release: wind_good[(phase,t)]['accepted_with_256'] += 1
            else:
                assert not c['horizontal_speed_from_UV_m_s']
            if release and observed['W'] is not None: wind_good[(phase,t)]['W'] += 1
    for native in raw_t:
        ts = native['DateTime[UTC+1]']
        if not ts.startswith(DATE): continue
        coords['MTP'] = tuple(float(native[k]) for k in ('Lat.[N]', 'Lon.[E]'))
        t = clock(ts)
        for phase, (begin,end) in RELEASE.items():
            inside = begin <= t <= end
            sampled = SAMPLING[phase][0] <= t <= SAMPLING[phase][1]
            if not (inside or sampled): continue
            previous = None
            for z in range(250,1251,50):
                key = phase,t,z
                assert key not in checked_t
                checked_t.add(key)
                c = temp[key]
                assert int(c['during_release']) == inside and int(c['during_sampler_coverage']) == sampled
                assert int(c['z_AGL_m']) == z-238 and int(c['z_above_MTP_m']) == z-250
                value = maybe_number(native[f'T@{z}[°C]'])
                assert maybe_number(c['T_observed_C']) == value
                assert maybe_number(c['T_K']) == (value+D('273.15') if value is not None else None)
                expected = (value-previous)*20 if None not in (previous,value) else None
                assert maybe_number(c['gradient_over_preceding_50m_K_km']) == expected
                previous = value
                if inside and value is not None: temp_good[(phase,t)] += 1
            if inside: gradients[phase].append((D(native['T@350[°C]'])-D(native['T@250[°C]']))*10)
    assert checked_w == set(wind) and checked_t == set(temp)
    assert [(t,b['UV'],b['W']) for (phase,t),b in sorted(wind_good.items())] == [
        (450,26,38),(480,25,38),(780,32,37),(810,31,29),(840,31,38),(870,29,28)]
    assert len(temp_good) == 16 and set(temp_good.values()) == {21}
    assert [median(gradients[p]) for p in RELEASE] == [D('-3'),D('-8')]
    lat1,lon1 = map(radians,coords['SODAR'])
    lat2,lon2 = map(radians,coords['MTP'])
    distance = 6371008.8 * 2 * asin(sqrt(sin((lat2-lat1)/2)**2 + cos(lat1)*cos(lat2)*sin((lon2-lon1)/2)**2))
    report = {
        'method':'Independent comparison against native author DAT files in original.zip; exact decimals for measured components and temperature. Interval overlaps recounted by minute.',
        'date':DATE,'timezone':'UTC+01:00',
        'original_zip_sha256':sha256(src.read_bytes()).hexdigest(),
        'native_members_sha256':{k:sha256(v).hexdigest() for k,v in members.items()},
        'native_total_rows':{'SODAR':len(raw_w),'MTP':len(raw_t)},
        'matched_selected_native_height_time_window_rows':{'SODAR':len(wind),'MTP':len(temp)},
        'SODAR_QCC_counts_including_sampler_coverage':{f'{k}_{v}':n for (k,v),n in sorted(flags.items())},
        'SODAR_release_counts':{f'{p} {t//60:02d}:{t%60:02d}':dict(c) for (p,t),c in sorted(wind_good.items())},
        'MTP_release_counts':{f'{p} {t//60:02d}:{t%60:02d}':n for (p,t),n in sorted(temp_good.items())},
        'MTP_250_350m_bulk_dT_dz_K_km':{p:{'values':list(map(float,x)),'min':float(min(x)),'median':float(median(x)),'max':float(max(x))} for p,x in gradients.items()},
        'sensor_coordinates_deg_lat_lon':coords,'sensor_distance_great_circle_m':round(distance),
        'native_wind_height_ASL_m':[315,685],'native_temperature_height_ASL_m':[250,1250],
        'public_paper_sampling_ends_CET':{'AM':'10:45','PM':'16:30'},
        'tabular_union_sampling_ends_CET':{'AM':'10:50','PM':'16:40'},
        'note':'The paper and distribution agree on release times; the paper reports shorter sampling collection windows. Selection includes tabular extents and retains coverage labels.',
        'files_checked_sha256':{f.name:sha256(f.read_bytes()).hexdigest() for f in (out/'mtp_observed.private.csv',out/'sodar_observed.private.csv',out/'profiles.private.json')}
    }
    (out/'audit.private.json').write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps({k:report[k] for k in ('matched_selected_native_height_time_window_rows','SODAR_release_counts','MTP_250_350m_bulk_dT_dz_K_km','sensor_distance_great_circle_m')},indent=2))

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archives',type=Path)
    parser.add_argument('destination',type=Path)
    args = parser.parse_args()
    audit(args.archives,args.destination)
