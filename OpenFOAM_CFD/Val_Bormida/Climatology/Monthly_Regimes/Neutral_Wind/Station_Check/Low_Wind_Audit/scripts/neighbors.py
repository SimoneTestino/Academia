"""Compare routine low-wind frequencies on simultaneous hours and, separately, paired days.

python3 neighbors.py HOURLY_ARCHIVE NEIGHBOR_ARCHIVE --acquire --output neighbors.json
The first archive contains existing Dego/Cadibona exports. Only new controls and
Piemonte daily archives are downloaded to the second directory. Omit --acquire
to regenerate the results offline. All exact hourly speeds are integer tenths of m/s.
"""
import argparse
import calendar
import hashlib
import json
import math
import sys
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path
from urllib.parse import urlencode, urlsplit
from urllib.request import urlopen

from raw_audit import read_export

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]))
from acquire import extract

YEARS = (2023, 2024, 2025)
TARGET = 'ME00338'
SITES = {
    TARGET: ('DEGO - GIRINI', 'DEGIR'),
    'ME00200': ('COLLE DI CADIBONA', 'CCADB'),
    'ME00334': ('STELLA - BURDONE', 'STBUR'),
    'ME00214': ('MONTE SETTEPANI', 'MSETT'),
}
PIEMONTE = 'https://utility.arpa.piemonte.it/meteoidro/'
BERGALLI = 'PIE-004201-900'
ARCHIVE = 'https://ambientepub.regione.liguria.it/SiraQualMeteo/script/'


def write_json(path, content):
    part = path.with_suffix(path.suffix + '.tmp')
    part.write_text(json.dumps(content, indent=2, allow_nan=False, ensure_ascii=False) + '\n')
    part.replace(path)


def capture(path, loader):
    """Reuse only hash-verified completed captures."""
    receipt = path.with_suffix('.receipt.json') if path.suffix == '.json' else path.with_suffix('.json')
    if not path.exists():
        body, info = loader()
        if info['bytes'] != len(body) or info['sha256'] != hashlib.sha256(body).hexdigest():
            raise ValueError(f'Provider capture integrity check failed for {path.name}')
        part = path.with_suffix(path.suffix + '.tmp')
        part.write_bytes(body)
        write_json(receipt, info)
        part.replace(path)
    body = path.read_bytes()
    info = json.loads(receipt.read_bytes())
    if info['sha256'] != hashlib.sha256(body).hexdigest() or info['bytes'] != len(body):
        raise ValueError(f'Cached capture integrity check failed for {path.name}')
    return body, info


def remote_json(url):
    body = urlopen(url, timeout=60).read()
    json.loads(body)
    return body, {'url': url, 'sha256': hashlib.sha256(body).hexdigest(), 'bytes': len(body)}


def daily_url(year):
    return PIEMONTE + 'dati_giornalieri_meteo/?' + urlencode({
        'fk_id_punto_misura_meteo': BERGALLI, 'data_min': f'{year}-01-01', 'data_max': f'{year}-12-31',
    })


def fetch(new):
    new.mkdir(exist_ok=True, parents=True)
    for code in ('ME00334', 'ME00214'):
        for year in YEARS:
            path = new / f'{code}_{year}.csv'
            capture(path, lambda: extract(code, SITES[code][0], year))
            print(f'Verified {path.name}', flush=True)
        capture(new / f'{code}_2026_11.csv', lambda: extract(code, SITES[code][0], 2026, '01/11', '30/11'))
    station_url = PIEMONTE + 'stazione_meteorologica/?codice_istat_comune=004201'
    capture(new / 'bergalli-station.json', lambda: remote_json(station_url))
    for year in YEARS:
        url = daily_url(year)
        page = 1
        visited = set()
        while url:
            if url in visited or urlsplit(url).netloc != 'utility.arpa.piemonte.it':
                raise ValueError(f'Unexpected pagination for {year}')
            visited.add(url)
            path = new / f'bergalli-{year}-{page}.json'
            body, info = capture(path, lambda: remote_json(url))
            if info['url'] != url:
                raise ValueError(f'Cached pagination mismatch: {path.name}')
            url = json.loads(body)['next']
            page += 1
        print(f'Verified daily Bergalli {year}', flush=True)


def verified_json(path):
    body = path.read_bytes()
    receipt = json.loads(path.with_suffix('.receipt.json').read_bytes())
    if receipt['bytes'] != len(body) or receipt['sha256'] != hashlib.sha256(body).hexdigest():
        raise ValueError(f'Invalid daily archive receipt: {path.name}')
    return json.loads(body), receipt


def load_hourly(code, archive, sources):
    values = {}
    for year in YEARS:
        path = archive / f'{code}_{year}.csv'
        fields, info = read_export(path, code)
        if info['station_name'] != SITES[code][0] or not all(t.year == year for t in fields['speed']):
            raise ValueError(f'Unexpected station or year in {path.name}')
        values.update(fields['speed'])
        sources[path.name] = {k: info[k] for k in (
            'station_name', 'source_sha256', 'provider_request', 'expected_hours', 'provider_rows')}
    return values


def scaled_mean(values, scale):
    return round(sum(values) / len(values) / scale, 4) if values else None


def speed_pair(cohort):
    left = [a for a, _ in cohort]
    right = [b for _, b in cohort]
    return {
        'paired_hours': len(cohort),
        'dego_below_0p5': sum(x < 5 for x in left),
        'neighbor_below_0p5': sum(x < 5 for x in right),
        'both_below_0p5': sum(a < 5 and b < 5 for a, b in cohort),
        'dego_mean_m_s': scaled_mean(left, 10), 'neighbor_mean_m_s': scaled_mean(right, 10),
    }


def month_keys():
    return [f'{year}-{month:02}' for year in YEARS for month in range(1, 13)]


def matched_hours(target, control):
    stamps = sorted(target.keys() & control.keys())
    pairs = {t: (target[t], control[t]) for t in stamps}
    months = {key: [] for key in month_keys()}
    common = {year: {} for year in YEARS}
    for t, record in pairs.items():
        months[t.strftime('%Y-%m')].append(record)
        common[t.year][t.month, t.day, t.hour] = record
    series = {}
    for key, cohort in months.items():
        year, month = map(int, key.split('-'))
        series[key] = {'expected_hours': 24 * calendar.monthrange(year, month)[1], **speed_pair(cohort)}
    shared_slots = sorted(set.intersection(*(set(records) for records in common.values())))
    periods = {'jan01_jun30': lambda m,d: m <= 6, 'jul10_dec31': lambda m,d: (m,d) >= (7,10)}
    matched = {}
    for label, keep in periods.items():
        slots = [slot for slot in shared_slots if keep(*slot[:2])]
        matched[label] = {str(year): speed_pair([common[year][slot] for slot in slots]) for year in YEARS}
    if sum(m['paired_hours'] for m in series.values()) != len(pairs):
        raise ValueError('Monthly pairs do not partition the available simultaneous hours')
    return {'months': series, 'matched_calendar_periods': matched}


def load_daily(archive, sources):
    metadata, info = verified_json(archive / 'bergalli-station.json')
    station = metadata['results'][0]
    if metadata['count'] != 1 or station['codice_stazione'] != '325' or station['denominazione'] != 'BERGALLI':
        raise ValueError('Station identity mismatch')
    sources['bergalli-station.json'] = info
    result = {}
    classes = Counter()
    for year in YEARS:
        expected_url = daily_url(year)
        provider_count = None
        page = 1
        seen = set()
        while expected_url:
            path = archive / f'bergalli-{year}-{page}.json'
            dataset, receipt = verified_json(path)
            if receipt['url'] != expected_url or (provider_count is not None and dataset['count'] != provider_count):
                raise ValueError(f'Pagination or row-count mismatch: {path.name}')
            sources[path.name] = receipt
            provider_count = dataset['count']
            expected_url = dataset['next']
            for row in dataset['results']:
                day = date.fromisoformat(row['data'])
                if day.year != year or day in seen or not row['fk_id_punto_misura_meteo'].endswith('/' + BERGALLI + '/'):
                    raise ValueError(f'Unexpected station, day, or duplicate: {day}')
                seen.add(day)
                flag = row['vclasse'] or ''
                classes[flag] += 1
                speed = row['vmedia']
                if len(flag) != 6 or flag[0] not in ('A', 'M') or flag[1] not in 'Z0' or speed is None:
                    continue
                if not math.isfinite(speed) or speed < 0:
                    raise ValueError(f'Invalid accepted daily speed: {day}')
                minutes = row['durata_calma'] if flag[5] in 'Z0' else None
                if minutes is not None and not 0 <= minutes <= 1440:
                    raise ValueError(f'Invalid daily calm duration: {day}')
                result[day] = (speed, flag[0], minutes)
            page += 1
        if len(seen) != provider_count:
            raise ValueError(f'Daily source total disagrees with returned rows for {year}')
    return result, dict(sorted(classes.items())), station


def day_stats(rows):
    minutes = [v for _, _, _, v in rows if v is not None]
    return {'paired_days': len(rows), 'bergalli_manually_validated_days': sum(flag == 'M' for _, _, flag, _ in rows),
            'dego_mean_m_s': scaled_mean([a for a, _, _, _ in rows], 1),
            'neighbor_mean_m_s': scaled_mean([b for _, b, _, _ in rows], 1),
            'bergalli_valid_calm_minutes_days': len(minutes),
            'bergalli_mean_daily_minutes_lt_0p3_m_s': scaled_mean(minutes, 1)}


def daily_comparison(target, control):
    groups = defaultdict(list)
    for t, value in target.items():
        groups[t.date()].append(value)
    pairs = {d: (sum(grp)/240, *control[d]) for d, grp in groups.items() if len(grp) == 24 and d in control}
    months = {key: [] for key in month_keys()}
    for d, pair in pairs.items():
        months[d.strftime('%Y-%m')].append(pair)
    if sum(map(len, months.values())) != len(pairs):
        raise ValueError('Daily pairs outside the specified time span')
    common = {year: {(d.month, d.day): rec for d, rec in pairs.items() if d.year == year} for year in YEARS}
    shared = set.intersection(*(set(records) for records in common.values()))
    period = {}
    for label, slots in [('jan01_jun30', sorted(s for s in shared if s[0] <= 6)),
                         ('jul10_dec31', sorted(s for s in shared if s >= (7,10)))]:
        period[label] = {str(y): day_stats([common[y][slot] for slot in slots]) for y in YEARS}
    return {'months': {k: day_stats(rows) for k, rows in months.items()}, 'matched_calendar_periods': period}


def generate(archive, new):
    sources = {}
    local = load_hourly(TARGET, archive, sources)
    coords = {TARGET: (44.45176, 8.33939, 450), 'ME00200': (44.33297, 8.38289, 385),
              'ME00334': (44.40610, 8.50244, 570), 'ME00214': (44.24398, 8.19581, 1375)}
    hourly = {}
    for code in ('ME00200', 'ME00334', 'ME00214'):
        control = load_hourly(code, archive if code == 'ME00200' else new, sources)
        lat, lon, alt = coords[code]
        hourly[code] = {
            'station': SITES[code][0], 'short_code': SITES[code][1], 'lat': lat, 'lon': lon,
            'elevation_m_asl': alt, 'station_sheet': ARCHIVE.replace('/script/', '/script_annali/') + 'StazioneCMIRL.asp?stazione=' + code,
            **matched_hours(local, control)}
    control, flags, metadata = load_daily(new, sources)
    bergalli = {'station': 'Saliceto – Bergalli', 'station_code': metadata['codice_stazione'],
                'lat': metadata['latitudine_n_wgs84_d'], 'lon': metadata['longitudine_e_wgs84_d'],
                'elevation_m_asl': metadata['quota_stazione'], 'vclasse_counts_received': flags,
                **daily_comparison(local, control)}
    return {
        'target': {'id': TARGET, 'name': SITES[TARGET][0], 'lat': coords[TARGET][0], 'lon': coords[TARGET][1],
                   'elevation_m_asl': coords[TARGET][2]},
        'period': ['2023-01-01', '2025-12-31'],
        'definitions': {
            'hourly': 'Only identical UTC interval starts at Dego and the control, accepted hourly mean speed, both in m/s. Counts use speeds strictly below 0.5 m/s before rounding, irrespective of direction.',
            'daily': 'Separate comparison of published Bergalli daily mean wind speed in m/s on the same calendar date as a Dego mean from all 24 accepted UTC hours. Provider speed classes 0/Z retained. Validation may be automatic (A) or manual (M), with the latter counted separately. Native Bergalli calm minutes use the independent daily field for speed <0.3 m/s, quality 0/Z. Daily speed cannot recover the number of calm hours.',
            'matched_calendar_periods': 'Exact month/day/UTC-hour slots (daily: month/day) present at both stations in each of 2023, 2024, 2025. Feb 29 drops out. July 10 is a retrospective division for the Dego distribution, not a maintenance date.',
            'scope': 'Different station exposures. Descriptive paired comparisons only. No causal inference or model training.'},
        'availability': {
            'cairo_mazzucca': {'source': 'https://opas.isprambiente.it/ws', 'scope': 'Public OPAS rolling validated feed documents the latest 30 days. No 2023–2025 Mazzucca wind archive was retrieved.'},
            'saliceto_bergalli': {'source': 'https://www.arpa.piemonte.it/dato/open-data', 'scope': 'Public historical API returns daily values. The separate historical hourly request form delivers by email; no request was submitted.',
                                 'hourly_form': 'https://webgis.arpa.piemonte.it/radar/open-scripts/richiesta_dati_hh.php',
                                 'daily_guide': 'https://www.arpa.piemonte.it/rischi_naturali/document/Guida_alla_lettura_dei_dati.pdf'},
        }, 'hourly': hourly, 'daily': {BERGALLI: bergalli}, 'sources': sources}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('hourly_archive', type=Path)
    parser.add_argument('neighbor_archive', type=Path)
    parser.add_argument('--acquire', action='store_true')
    parser.add_argument('--output', type=Path, default=HERE.parent / 'data/neighbors.json')
    args = parser.parse_args()
    if args.acquire:
        fetch(args.neighbor_archive)
    write_json(args.output, generate(args.hourly_archive, args.neighbor_archive))
