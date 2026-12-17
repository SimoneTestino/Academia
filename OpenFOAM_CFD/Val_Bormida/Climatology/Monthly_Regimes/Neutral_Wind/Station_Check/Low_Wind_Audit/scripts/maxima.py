"""Reproduce the two-site comparison of archive hourly maximum and mean wind in summer."""
import argparse
import csv
import hashlib
import io
import json
import math
import re
import sys
import time
from collections import Counter, defaultdict
from datetime import datetime, timedelta
from pathlib import Path
from statistics import median
from urllib.request import urlopen

from raw_audit import SITES, read_export

HERE = Path(__file__).resolve().parent
YEARS = (2023, 2024, 2025)
FORM_CODE = 'VV00TACWAN'
MEAN_CODE = 'VVMDTACWAN'
PARAMETERS = {'VENTO - INTENSITÀ MASSIMA DEL VENTO (m/s)': 'maximum',
              'VENTO - INTENSITÀ MEDIA DEL VENTO (m/s)': 'mean'}
BANDS = ((0, .5), (.5, 1), (1, 2), (2, 4), (4, 8), (8, math.inf))


def capture(directory):
    # Reuse the same regional form and request helper as the climatology workflow.
    parent = next(p for p in HERE.parents if (p / 'acquire.py').is_file())
    sys.path.insert(0, str(parent))
    from acquire import STATIONS, get
    directory.mkdir(exist_ok=True, parents=True)
    for site, name in STATIONS.items():
        for year in YEARS:
            path = directory / f'{site}_{year}_06-08.csv'
            receipt = path.with_suffix('.json')
            if path.exists() or receipt.exists():
                if not (path.exists() and receipt.exists() and
                        hashlib.sha256(path.read_bytes()).hexdigest() == json.loads(receipt.read_bytes())['sha256']):
                    raise ValueError(f'Incomplete or changed capture at {path}')
                continue
            _, initial = get('PubAccessoDatiMeteo12.asp', dict(CodTema='STAZIONE', Frequenza='HH'))
            request_id = re.search(rb'NAME=IdRichiesta VALUE=(\d+)', initial)[1].decode()
            selection = dict(CodTema='STAZIONE', CodUbic=site, Frequenza='HH', IdRichiesta=request_id)
            get('PubAccessoDatiMeteo12.asp', form={**selection, 'Azione': 'INSERISCI_TEMA', 'Ubic': site})
            form_url, form = get('PubAccessoDatiMeteo13.asp', selection)
            choices = dict(re.findall(r'<OPTION VALUE="([^"]*)"[^>]*>([^<]*)', form.decode('cp1252'), re.I))
            if (choices.get(FORM_CODE, '').upper() != 'VENTO - INTENSITÀ MASSIMA DEL VENTO'
                    or choices.get(MEAN_CODE, '').upper() != 'VENTO - INTENSITÀ MEDIA DEL VENTO'):
                raise ValueError(f'Wind parameters missing from {site} form')
            parameters = dict(CodParam=FORM_CODE + ',' + MEAN_CODE, CodTema='STAZIONE', IdEstraz='DE',
                              Frequenza='HH', TipoOutput='XLS', Separatore=';', IdRichiesta=request_id,
                              IdRichiestaCarto='', DataIniz=f'01/06/{year}', InizOra='00:00',
                              DataFine=f'31/08/{year}', FineOra='23:00')
            query, report = get('PubAccessoDatiMeteoPost.asp', parameters)
            match = re.search(rb'NAME=UrlFileDat VALUE="(https://[^"]+?\.csv)"', report, re.I)
            if not match:
                raise RuntimeError(f'No regional CSV for {site} in {year}')
            distribution_url = match[1].decode()
            for attempt in range(3):
                body = urlopen(distribution_url, timeout=90).read()
                if name.encode() in body and all(p.encode('cp1252') in body for p in PARAMETERS):
                    break
                time.sleep(2)
            else:
                raise ValueError(f'Unexpected regional CSV for {site} in {year}')
            meta = {'station': site, 'name': name, 'year': year, 'query': query,
                    'parameter_form': form_url, 'parameters': {c: choices[c] for c in (FORM_CODE, MEAN_CODE)},
                    'temporary_distribution': distribution_url, 'bytes': len(body),
                    'sha256': hashlib.sha256(body).hexdigest()}
            part = path.with_suffix('.part')
            part.write_bytes(body)
            receipt.write_text(json.dumps(meta, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
            part.replace(path)
            print(f'Archived {path.name}: {len(body)} bytes.', flush=True)


def parse(path, site, year):
    body = path.read_bytes()
    receipt = json.loads(path.with_suffix('.json').read_bytes())
    if not (receipt['station'] == site and receipt['year'] == year and len(body) == receipt['bytes']
            and hashlib.sha256(body).hexdigest() == receipt['sha256']):
        raise ValueError(f'Changed provenance: {path.name}')
    values = {f: {} for f in PARAMETERS.values()}
    seen = {f: set() for f in values}
    footer = {f: {} for f in values}
    flags = {f: Counter() for f in values}
    empty = set()
    f = None
    for row in csv.reader(io.StringIO(body.decode('cp1252'))):
        if not row:
            continue
        if row[0] == 'Stazione':
            if row[1] != receipt['name']:
                raise ValueError(f'Unexpected name in {path.name}')
        elif row[0] == 'Parametro':
            f = PARAMETERS[row[1]]
        elif row == ['Nessun dato presente']:
            if f is None or f in empty:
                raise ValueError(f'Unexpected empty channel in {path.name}')
            empty.add(f)
        elif row[0] in ('Dati letti', 'Dati validi'):
            footer[f][row[0]] = int(row[1])
        elif len(row) == 5 and row[0] != 'Inizio rilevazione':
            start, end = [datetime.strptime(s, '%d/%m/%Y %H:%M') for s in row[:2]]
            if (end - start != timedelta(hours=1) or start.minute or start.year != year
                    or start.month not in (6, 7, 8) or start in seen[f] or row[3] != 'Tutti i dati'):
                raise ValueError(f'Invalid interval or dataset: {row}')
            seen[f].add(start)
            flags[f][row[4]] += 1
            if row[4] == 'Sì':
                value = float(row[2])
                if math.isfinite(value) and value >= 0:
                    values[f][start] = value
    for f in values:
        if f in empty:
            if seen[f] or footer[f]:
                raise ValueError(f'Inconsistent empty channel in {path.name}')
            footer[f] = {'Dati letti': 0, 'Dati validi': 0, 'explicitly_empty': True}
            continue
        if footer[f] != {'Dati letti': len(seen[f]), 'Dati validi': flags[f]['Sì']}:
            raise ValueError(f'CSV footer mismatch in {path.name}')
    return values, {'sha256': receipt['sha256'], 'bytes': receipt['bytes'], 'provider_rows': footer,
                    'validity_flags': flags, 'accepted_nonnegative': {f: len(v) for f, v in values.items()},
                    'station': site, 'window_utc': [f'{year}-06-01', f'{year}-08-31'], 'parameters': receipt['parameters']}


def stats(hours, observations):
    pairs = [observations[t] for t in hours]
    n = len(pairs)
    ratios = [mean / maximum for mean, maximum in pairs if maximum > 0]
    means = [v for v, _ in pairs]
    maxima = [v for _, v in pairs]
    return {'hours': n, 'calm_mean_lt_0_5': sum(v < .5 for v in means),
            'calm_mean_fraction': round(sum(v < .5 for v in means) / n, 8) if n else None,
            'maximum_lt_0_5': sum(v < .5 for v in maxima), 'maximum_zero': maxima.count(0),
            'maximum_below_mean': sum(m < a for a, m in pairs),
            'median_mean_m_s': round(median(means), 6) if n else None,
            'median_maximum_m_s': round(median(maxima), 6) if n else None,
            'ratio_hours': len(ratios), 'median_of_hourly_mean_over_maximum': round(median(ratios), 6) if ratios else None}


def table(hours, observations):
    return {'all': stats(hours, observations),
            'by_hourly_maximum': [
                {'from_m_s': lo, 'to_m_s_exclusive': hi if math.isfinite(hi) else None,
                 **stats((t for t in hours if lo <= observations[t][1] < hi), observations)}
                for lo, hi in BANDS]}


def standardize_august(matched, observations):
    """Use the same weights for the same exported maximum in each year's August."""
    strata = {year: defaultdict(list) for year in YEARS}
    for t in matched:
        if t.month == 8:
            mean, maximum = observations[t]
            strata[t.year][maximum].append(mean)
    common = set.intersection(*(set(group) for group in strata.values()))
    weights = {m: min(len(strata[y][m]) for y in YEARS) for m in sorted(common)}
    n = sum(weights.values())
    right = sum(w for m, w in weights.items() if m > 0)
    years = {}
    for year in YEARS:
        calm = ratio = 0.
        for maximum, weight in weights.items():
            means = strata[year][maximum]
            calm += weight * sum(v < .5 for v in means) / len(means)
            if maximum > 0:
                ratio += weight * sum(means) / (len(means) * maximum)
        years[str(year)] = {'standardised_calm_fraction': round(calm / n, 8),
                            'standardised_mean_of_hourly_ratios': round(ratio / right, 8) if right else None}
    return {'distinct_shared_maxima': len(weights), 'total_reference_weight_hours': n,
            'reference_weight_positive_maximum_hours': right, 'years': years}


def analyse(directory, archived_means):
    sources = {}
    observations = {site: {} for site in SITES}
    for site in SITES:
        for year in YEARS:
            path = directory / f'{site}_{year}_06-08.csv'
            values, provenance = parse(path, site, year)
            old, archived = read_export(archived_means / f'{site}_{year}.csv', site)
            retained = {t: v / 10 for t, v in old['speed'].items() if t.month in (6, 7, 8)}
            keys = retained.keys() & values['mean'].keys()
            provenance['previous_mean_export'] = {
                'sha256': archived['source_sha256'], 'common': len(keys),
                'changed_values': sum(retained[t] != values['mean'][t] for t in keys),
                'changed_examples': [{'utc': t.isoformat() + 'Z', 'archive_mean_m_s': retained[t],
                                      'coextracted_mean_m_s': values['mean'][t]}
                                     for t in sorted(keys) if retained[t] != values['mean'][t]][:10],
                'missing_from_new': len(retained.keys() - values['mean'].keys()),
                'only_in_new': len(values['mean'].keys() - retained.keys())}
            sources[path.name] = provenance
            same_hour = values['mean'].keys() & values['maximum'].keys()
            for t in same_hour:
                observations[site][t] = (values['mean'][t], values['maximum'][t])
    paired = sorted(set.intersection(*(set(series) for series in observations.values())))
    slots = set.intersection(*({(t.month, t.day, t.hour) for t in paired if t.year == y} for y in YEARS))
    matched = [t for t in paired if (t.month, t.day, t.hour) in slots]
    coverage = {site: {'all_available': stats(list(obs), obs), 'summer_2024_native': {label: stats([t for t in obs if t.year == 2024 and
                            (t < datetime(2024, 7, 10)) == prior], obs)
                            for label, prior in [('June_1_to_July_9', True), ('July_10_to_August_31', False)]},
                       'first_maximum_below_mean': [
                    (t.isoformat() + 'Z', a, m) for t, (a, m) in sorted(obs.items()) if m < a][:10]}
                for site, obs in observations.items()}
    blocks = {}
    for year in YEARS:
        for name, predicate in [
            ('June', lambda t: t.month == 6), ('July_1_9', lambda t: t.month == 7 and t.day <= 9),
            ('July_10_31', lambda t: t.month == 7 and t.day >= 10),
            ('July', lambda t: t.month == 7), ('August', lambda t: t.month == 8)]:
            times = [t for t in matched if t.year == year and predicate(t)]
            blocks[f'{year}_{name}'] = {site: table(times, series) for site, series in observations.items()}
    return {'description': 'Summer comparison of hourly maximum and mean speed. Wind speed units m/s.',
            'parameters': {'maximum': FORM_CODE, 'mean': MEAN_CODE}, 'years': list(YEARS),
            'definitions': {'native': 'All available finite, nonnegative hourly means paired with maxima at that station. Use coextracted products; earlier archived means checked separately.',
                            'blocks': 'Retain the same UTC month, day, hour observed for both variables at both sites in all three summers. July 10 is a retrospective grouping date.',
                            'maximum_bands': 'Bands are left-inclusive, right-exclusive. Within each band the weather and exact speed distributions may differ.',
                            'exact_maximum_standardisation': 'August shared UTC support. For each distinct maximum observed in all three years, weight its within-year frequency of calm by the smallest of the three hour counts at that maximum. Same reference distribution of maximum for each year. Standardised mean ratio excludes zero maxima.',
                            'ratios': 'Unweighted median of individual hourly mean divided by maximum on hours with positive maximum.',
                            'scope': 'Maximum and mean are two products at the same station. Neither an independent instrument check nor evidence for a specific cause.'},
            'sources': sources, 'native': coverage, 'summer_possible_hours_per_year': 92 * 24,
            'matched_summer_hours_per_year': len(slots), 'blocks': blocks,
            'august_standardised_exact_maximum': {site: standardize_august(matched, obs) for site, obs in observations.items()}}


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('maxima_archive', type=Path)
    cli.add_argument('mean_archive', type=Path)
    cli.add_argument('--fetch', action='store_true', help='Acquire missing public CSV exports and digest receipts')
    cli.add_argument('--out', type=Path, default=HERE.parent / 'data/maxima.json')
    args = cli.parse_args()
    if args.fetch:
        capture(args.maxima_archive)
    args.out.write_text(json.dumps(analyse(args.maxima_archive, args.mean_archive), ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
