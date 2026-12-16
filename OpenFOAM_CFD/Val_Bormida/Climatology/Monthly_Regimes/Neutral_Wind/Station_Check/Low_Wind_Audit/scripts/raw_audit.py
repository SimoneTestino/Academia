"""Recount archived hourly OMIRL wind speeds exactly as exported by the provider."""
import argparse
import calendar
import csv
import hashlib
import io
import json
import re
from collections import Counter, defaultdict
from datetime import datetime, timedelta
from decimal import Decimal
from html import unescape
from pathlib import Path
from urllib.parse import parse_qs, urlsplit

HOUR = timedelta(hours=1)
PERIODS = ('2021', '2022', '2023', '2024', '2025', '2026_01-10', '2026_11')
SITES = {'ME00338': 'DEGIR', 'ME00200': 'CCADB'}
FORMAT = '%d/%m/%Y %H:%M'
SPEED = 'VENTO - INTENSITÀ MEDIA DEL VENTO (m/s)'
BEARING = 'VENTO - DIREZIONE DI PROVENIENZA DEL VENTO PREVALENTE (Gradi_Nord)'


def stamp(hour):
    return hour.isoformat(timespec='minutes') + 'Z' if hour is not None else None


def digest(body):
    return hashlib.sha256(body).hexdigest()


def read_export(path, site):
    """Check receipt, column metadata, footer totals, validity flags and every interval."""
    data = path.read_bytes()
    receipt = json.loads(path.with_suffix('.json').read_bytes())
    query = parse_qs(urlsplit(receipt['query']).query)
    if (digest(data) != receipt['sha256'] or len(data) != receipt['bytes']
            or receipt['station'] != site or query['Frequenza'] != ['HH']
            or query['CodParam'] != ['DIRVWAN,VVMDTACWAN']):
        raise ValueError(f'Export provenance mismatch: {path.name}')
    start = datetime.strptime(query['DataIniz'][0] + ' ' + query['InizOra'][0], FORMAT)
    last = datetime.strptime(query['DataFine'][0] + ' ' + query['FineOra'][0], FORMAT)
    labels = {SPEED: 'speed', BEARING: 'bearing'}
    values = {field: {} for field in labels.values()}
    flags = {field: Counter() for field in labels.values()}
    rejected = {field: Counter() for field in labels.values()}
    reported = {field: {} for field in labels.values()}
    seen = {field: set() for field in labels.values()}
    field = None
    empty = set()
    for row in csv.reader(io.StringIO(data.decode('cp1252'))):
        if not row:
            continue
        key = row[0]
        if key == 'Stazione':
            if row[1] != receipt['name']:
                raise ValueError(f'Station label differs from receipt: {path.name}')
        elif key == 'Parametro':
            field = labels[row[1]]
        elif row == ['Nessun dato presente']:
            if field not in labels.values() or seen[field] or reported[field]:
                raise ValueError(f'Inconsistent empty parameter: {path.name}, {field}')
            # Explicit absence of a parameter is not an hourly measurement of zero.
            reported[field] = {'Dati letti': 0, 'Dati validi': 0}
            empty.add(field)
        elif field in empty:
            raise ValueError(f'Rows after an empty parameter: {path.name}, {field}')
        elif key == 'Inizio rilevazione':
            if row != ['Inizio rilevazione', 'Fine rilevazione', 'Valore', 'Dataset', 'Valido']:
                raise ValueError(f'Unexpected schema: {row}')
        elif key in ('Dati letti', 'Dati validi'):
            reported[field][key] = int(row[1])
        elif len(row) == 5:
            t, u = (datetime.strptime(s, FORMAT) for s in row[:2])
            if not start <= t <= last or t.minute or u - t != HOUR or t in seen[field]:
                raise ValueError(f'Invalid or repeated hour: {path.name}, {row}')
            seen[field].add(t)
            flags[field][row[4]] += 1
            if row[3] != 'Tutti i dati' or row[4] != 'Sì':
                rejected[field]['dataset_or_validity'] += 1
                continue
            v = Decimal(row[2])
            if not v.is_finite() or (field == 'speed' and v < 0):
                rejected[field]['nonfinite_or_negative_speed'] += 1
                continue
            if field == 'speed':
                if 10 * v != int(10 * v):
                    raise ValueError(f'Unexpected sub-decimal resolution: {row}')
                values[field][t] = int(10 * v)
            else:
                values[field][t] = float(v)
        else:
            raise ValueError(f'Unrecognized CSV row: {row}')
    for f in values:
        if reported[f] != {'Dati letti': len(seen[f]), 'Dati validi': flags[f]['Sì']}:
            raise ValueError(f'Provider footer disagrees with CSV: {path.name}, {f}')
    n = (last - start) // HOUR + 1
    provenance = {
        'station_name': receipt['name'], 'source_sha256': receipt['sha256'],
        'bytes': len(data), 'provider_request': {k: v[0] for k, v in query.items() if k != 'IdRichiesta'},
        'requested_first_utc': stamp(start), 'requested_last_utc': stamp(last),
        'expected_hours': n, 'provider_rows': reported, 'validity_flags': flags,
        'excluded_rows': rejected, 'absent_speed_rows': n - len(seen['speed']),
        'absent_bearing_rows': n - len(seen['bearing']),
        'direction_codes_outside_1_to_360': dict(sorted(Counter(
            v for v in values['bearing'].values() if not 0 < v <= 360).items())),
    }
    return values, provenance


def quantile(sorted_values, fraction):
    """Linearly interpolated empirical quantile; stored speeds are integer tenths."""
    index = (len(sorted_values) - 1) * fraction
    lo = int(index)
    remainder = index - lo
    hi = min(lo + 1, len(sorted_values) - 1)
    return round(((1 - remainder) * sorted_values[lo] + remainder * sorted_values[hi]) / 10, 4)


def distribution(values):
    data = sorted(values)
    counts = Counter(data)
    tenths = [counts[v] for v in range(11)]
    bands = [sum(tenths[:5]), sum(tenths[5:10]), sum(n for v, n in counts.items() if 10 <= v < 20),
             sum(n for v, n in counts.items() if 20 <= v < 40), sum(n for v, n in counts.items() if v >= 40)]
    if sum(bands) != len(data):
        raise ValueError('Speed bands do not cover the sample')
    return {'hours': len(data), 'calm_lt_0_5': bands[0],
            'calm_fraction': round(bands[0] / len(data), 8) if data else None,
            'exact_tenths': tenths, 'speed_bands': bands,
            'mean_m_s': round(sum(data) / (10 * len(data)), 5) if data else None,
            'quartiles_m_s': [quantile(data, p) for p in (.25, .5, .75)] if data else None}


def hourly_slots(start, stop):
    return [start + n * HOUR for n in range((stop - start) // HOUR)]


def gaps(times):
    runs = []
    for moment in sorted(times):
        if runs and moment - runs[-1][-1] == HOUR:
            runs[-1].append(moment)
        else:
            runs.append([moment])
    return [{'first_utc': stamp(run[0]), 'last_utc': stamp(run[-1]), 'hours': len(run)}
            for run in runs]


def month_row(y, m, speed, bearing):
    first = datetime(y, m, 1)
    hours = hourly_slots(first, first + timedelta(days=calendar.monthrange(y, m)[1]))
    paired = [t for t in hours if all(t in speed[site] for site in SITES)]
    stations = {}
    for site in SITES:
        available = [t for t in hours if t in speed[site]]
        b = bearing[site]
        stations[site] = {
            'all': distribution(speed[site][t] for t in available),
            'paired': distribution(speed[site][t] for t in paired),
            'missing_speed_intervals': gaps(set(hours) - set(available)),
            'bearing_among_available_speeds': {
                'missing': sum(t not in b for t in available),
                'minus_one': sum(b.get(t) == -1 for t in available),
                'zero': sum(b.get(t) == 0 for t in available),
                'usable_1_to_360': sum(t in b and 0 < b[t] <= 360 for t in available),
            },
        }
    return {'expected_hours': len(hours), 'stations': stations}


def seasonal_windows(speed, paired):
    periods = {'january_to_june': range(1, 7), 'august_to_november': range(8, 12),
               'january_to_october': range(1, 11)}
    output = {}
    for name, months in periods.items():
        dates = {y: sorted(t for t in paired if t.year == y and t.month in months)
                 for y in range(2021, 2027)}
        slots = {y: {(t.month, t.day, t.hour) for t in hours} for y, hours in dates.items()}
        common = set.intersection(*slots.values())
        matched = {y: [datetime(y, m, d, h) for m, d, h in sorted(common)] for y in dates}
        rows = {}
        for y, hours in dates.items():
            rows[str(y)] = {
                site: {'paired': distribution(speed[site][t] for t in hours),
                       'paired_all_years_common_clock': distribution(speed[site][t] for t in matched[y])}
                for site in SITES}
        epochs = {}
        for label, years in {'before_2021_2023': (2021, 2022, 2023),
                             'after_2025_2026': (2025, 2026)}.items():
            epochs[label] = {site: distribution(speed[site][t] for y in years for t in matched[y])
                             for site in SITES}
        output[name] = {'months': list(months), 'common_clock_hours_per_year': len(common),
                        'years': rows, 'before_after_on_identical_clock_slots': epochs}
    return output


def transition(speed):
    cut = datetime(2024, 7, 10)
    windows = {}
    for site in SITES:
        observations = speed[site]
        thresholds = {}
        for limit in (3, 4, 5):
            prior = max(t for t in observations if t < cut and observations[t] < limit)
            later = min((t for t in observations if t >= cut and observations[t] < limit), default=None)
            end_exclusive = later if later else max(observations) + HOUR
            n = sum(prior < t < end_exclusive for t in observations)
            thresholds[f'lt_0_{limit}'] = {
                'last_before_utc': stamp(prior), 'last_value_m_s': observations[prior] / 10,
                'next_after_utc': stamp(later), 'next_value_m_s': observations[later] / 10 if later else None,
                'intervening_calendar_hours': (end_exclusive - prior) // HOUR - 1,
                'intervening_observed_hours': n, 'last_audited_utc': stamp(max(observations)),
            }
        windows[site] = {
            'brackets': thresholds,
            'daily': {f'2024-07-{d:02}': distribution(observations[t] for t in
                      hourly_slots(datetime(2024, 7, d), datetime(2024, 7, d) + timedelta(days=1))
                      if t in observations) for d in range(1, 32)}
        }
    return windows


def station_metadata(archive, site):
    """Read the identity and coordinates from the archived regional station sheet."""
    body = (archive / f'{site}-station.html').read_bytes().decode('cp1252')
    rows = {}
    for row in re.findall(r'<tr\b[^>]*>(.*?)</tr>', body, re.IGNORECASE | re.DOTALL):
        cells = [unescape(re.sub('<[^>]*>', '', content)).strip() for content in
                 re.findall(r'<td\b[^>]*>(.*?)</td>', row, re.IGNORECASE | re.DOTALL)]
        if len(cells) >= 2:
            rows[cells[0]] = cells[-1]
    if f'Stazione: {SITES[site]}' not in body:
        raise ValueError(f'Station code mismatch in {site} sheet')
    return {'short_code': SITES[site], 'name': rows['Descrizione'],
            'latitude_deg': float(rows['Latitudine']), 'longitude_deg': float(rows['Longitudine']),
            'station_elevation_m_asl': float(rows['Altezza sul livello del mare (m)']),
            'sensor_height_m_agl': None, 'dated_sensor_change_history': None}


def build(archive):
    speed = {site: {} for site in SITES}
    bearing = {site: {} for site in SITES}
    sources = {}
    for site in SITES:
        for period in PERIODS:
            path = archive / f'{site}_{period}.csv'
            fields, sources[path.name] = read_export(path, site)
            for target, key in [(speed, 'speed'), (bearing, 'bearing')]:
                if target[site].keys() & fields[key].keys():
                    raise ValueError(f'Overlapping exports: {path.name}, {key}')
                target[site].update(fields[key])
    metadata = json.loads((archive / 'metadata-sources.json').read_bytes())
    for item in metadata:
        if digest((archive / item['file']).read_bytes()) != item['sha256']:
            raise ValueError(f"Station metadata provenance mismatch: {item['file']}")
    monthly = {f'{y}-{m:02}': month_row(y, m, speed, bearing)
               for y in range(2021, 2027) for m in range(1, 13) if (y, m) <= (2026, 11)}
    paired = set.intersection(*(set(s) for s in speed.values()))
    for site in SITES:
        if (sum(r['stations'][site]['all']['hours'] for r in monthly.values()) != len(speed[site])
                or sum(r['stations'][site]['paired']['hours'] for r in monthly.values()) != len(paired)):
            raise ValueError('Hourly/monthly accounting mismatch')
    return {
        'description': 'Exact recount of OMIRL hourly mean horizontal wind speed, January 2021 to November 2026 UTC.',
        'source_fields': {'wind_speed': SPEED, 'prevailing_wind_from': BEARING, 'sites': SITES,
                          'timestamps': 'Start of a one-hour interval, UTC, end exclusive.',
                          'validation': 'Tutti i dati; Valido = Sì. The provider documents automatic validation. '
                                        'Missing timestamps have no observed value. All valid nonnegative speeds '
                                        'count independently of the direction flag.'},
        'definitions': {'units': 'm/s', 'exact_tenths': 'Counts at x = 0.0, 0.1, …, 1.0 m/s, in this order.',
                        'speed_bands': 'Disjoint counts for [0,0.5), [0.5,1), [1,2), [2,4), [4,infinity).',
                        'all': 'Available hours for the individual station.',
                        'paired': 'Identical UTC intervals with accepted speed at both stations.',
                        'paired_all_years_common_clock': 'Same month, day and UTC hour observed at both stations in each of the six years. February 29 excluded by intersection.',
                        'july_2024_timing': 'Retrospective descriptive grouping around July 10; this is not an instrument intervention date.',
                        'scope': 'Archived station sheets establish location and elevation. The retrieved sheets and CSV expose no dated instrument, calibration, firmware or aggregation change history.'},
        'metadata_sources': metadata, 'station_sheets': {s: station_metadata(archive, s) for s in SITES},
        'provenance': sources, 'monthly': monthly,
        'seasonal_windows': seasonal_windows(speed, paired), 'july_2024_timing': transition(speed),
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path, help='OMIRL hourly CSV directory with acquisition receipts and station metadata')
    parser.add_argument('--out', type=Path, default=Path(__file__).resolve().parents[1] / 'data/raw-audit.json')
    args = parser.parse_args()
    args.out.write_text(json.dumps(build(args.archive), indent=2, ensure_ascii=False, allow_nan=False) + '\n', encoding='utf-8')
