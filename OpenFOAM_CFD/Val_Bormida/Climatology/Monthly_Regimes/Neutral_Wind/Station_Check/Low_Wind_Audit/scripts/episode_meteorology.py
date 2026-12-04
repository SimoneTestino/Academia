"""Reproduce hourly meteorological context for the preselected Dego episode nights."""
import argparse
import calendar
import csv
import hashlib
import io
import json
import math
import re
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta
from html import unescape
from pathlib import Path
from time import sleep
from urllib.request import urlopen

from neighbors import capture, write_json
from acquire import get

SITES = {'ME00214': ('MONTE SETTEPANI', 'MSETT'), 'ME00288': ('VALZEMOLA', 'VALZE'),
         'ME00325': ('FERRANIA', 'FERRA'), 'ME00338': ('DEGO - GIRINI', 'DEGIR')}
LABELS = {'RADIAZIONE SOLARE - RADIAZIONE SOLARE MEDIA (POTENZA)': 'solar_irradiance',
          'UMIDITA RELATIVA - UMIDITÀ RELATIVA MEDIA DELL\'ARIA': 'relative_humidity',
          'PRECIPITAZIONE - PRECIPITAZIONE CUMULATA': 'precipitation',
          'PRESSIONE ATMOSFERICA - PRESSIONE ATMOSFERICA MEDIA ALLA STAZIONE': 'station_pressure'}
MONTHS = [(2024, 1), (2026, 11)]
STEP = timedelta(hours=1)


def sha(body):
    return hashlib.sha256(body).hexdigest()


def form_for(site):
    _, initial = get('PubAccessoDatiMeteo12.asp', dict(CodTema='STAZIONE', Frequenza='HH'))
    request = re.search(rb'NAME=IdRichiesta VALUE=(\d+)', initial)[1].decode()
    base = dict(CodTema='STAZIONE', CodUbic=site, Frequenza='HH', IdRichiesta=request)
    get('PubAccessoDatiMeteo12.asp', form={**base, 'Azione': 'INSERISCI_TEMA', 'Ubic': site})
    url, html = get('PubAccessoDatiMeteo13.asp', base)
    options = {code: unescape(title).strip().upper() for code, title in
               re.findall(r'<OPTION VALUE="([^"]*)"[^>]*>([^<]*)', html.decode('cp1252'), re.I)}
    selected = {code: title for code, title in options.items() if title in LABELS}
    if not selected or len(set(selected.values())) != len(selected):
        raise ValueError(f'No eligible parameters or duplicate titles at {site}')
    return request, url, html, selected


def export(site, year, month, cache):
    request, url, form, selected = form_for(site)
    name = f'{site}_{year}-{month:02d}-form.html'
    target = cache / name
    target.write_bytes(form)
    days = calendar.monthrange(year, month)[1]
    query = dict(CodParam=','.join(selected), CodTema='STAZIONE', IdEstraz='DE', Frequenza='HH',
                 TipoOutput='XLS', Separatore=';', IdRichiesta=request, IdRichiestaCarto='',
                 DataIniz=f'01/{month:02d}/{year}', InizOra='00:00',
                 DataFine=f'{days}/{month:02d}/{year}', FineOra='23:00')
    uri, report = get('PubAccessoDatiMeteoPost.asp', query)
    match = re.search(rb'NAME=UrlFileDat VALUE="(https://[^"]+?\.csv)"', report, re.I)
    if not match:
        raise ValueError(f'Missing CSV link for {site} {year}-{month}')
    temporary = match[1].decode()
    for attempt in range(3):
        data = urlopen(temporary, timeout=90).read()
        if SITES[site][0].encode() in data:
            break
        sleep(1 + attempt)
    else:
        raise ValueError(f'Wrong site in {uri}')
    return data, {'query': uri, 'selection_form': url, 'selection_html_sha256': sha(form),
                  'selection_html': name, 'available_selected_parameters': selected,
                  'temporary_csv': temporary, 'name': SITES[site][0], 'bytes': len(data), 'sha256': sha(data)}


def read_month(site, year, month, cache, acquire):
    path = cache / f'{site}_{year}-{month:02d}.csv'
    if acquire:
        capture(path, lambda: export(site, year, month, cache))
    data = path.read_bytes()
    receipt = json.loads(path.with_suffix('.json').read_bytes())
    if (sha(data) != receipt['sha256'] or len(data) != receipt['bytes'] or
            sha((cache / receipt['selection_html']).read_bytes()) != receipt['selection_html_sha256']):
        raise ValueError(f'Changed source {path.name}')
    by_field, flags, footers, headers = {}, {}, {}, {}
    field = None
    rows = iter(csv.reader(io.StringIO(data.decode('cp1252'))))
    for row in rows:
        if not row:
            continue
        if row[0] == 'Stazione':
            if row[1] != SITES[site][0]:
                raise ValueError(f'Wrong site: {row}')
        elif row[0] == 'Parametro':
            label_unit = row[1].strip()
            if label_unit.upper() in LABELS:
                title = label_unit
                tail = next(rows)
                if len(tail) != 1 or not re.fullmatch(r'\s*\([^)]+\)\s*', tail[0]):
                    raise ValueError(f'No unit following regional header: {tail}')
                unit = tail[0].strip()[1:]
            else:
                title, unit = label_unit.rsplit(' (', 1)
            field = LABELS[title.upper()]
            if field in by_field:
                raise ValueError(f'Duplicate field: {row}')
            by_field[field], flags[field], footers[field] = {}, Counter(), {}
            headers[field] = {'unit': unit.removesuffix(')'), 'label': title}
        elif row == ['Nessun dato presente']:
            footers[field] = {'Dati letti': 0, 'Dati validi': 0}
        elif row[0] in ('Dati letti', 'Dati validi'):
            footers[field][row[0]] = int(row[1])
        elif len(row) == 5 and row[0] != 'Inizio rilevazione':
            start, end = [datetime.strptime(s, '%d/%m/%Y %H:%M') for s in row[:2]]
            if (start in by_field[field] or start.minute or start.year != year or start.month != month
                    or end-start != STEP or row[3] != 'Tutti i dati'):
                raise ValueError(f'Wrong or repeated interval: {row}')
            flags[field][row[4]] += 1
            v = float(row[2]) if row[4] == 'Sì' else None
            if v is not None and not math.isfinite(v):
                v = None
            by_field[field][start] = v
    if set(by_field) != {LABELS[t] for t in receipt['available_selected_parameters'].values()}:
        raise ValueError(f'Requested and exported fields differ: {path.name}, {headers}')
    report = {}
    for field, values in by_field.items():
        counts = footers[field]
        if counts != {'Dati letti': len(values), 'Dati validi': flags[field]['Sì']}:
            raise ValueError(f'Footer mismatch: {path.name} {field} {counts}')
        accepted = [x for x in values.values() if x is not None]
        report[field] = {**headers[field], 'expected_hours': 24*calendar.monthrange(year, month)[1],
                         'flag_counts': dict(flags[field]), 'accepted_hours': len(accepted),
                         'minimum': min(accepted, default=None), 'maximum': max(accepted, default=None)}
    return by_field, {'csv': path.name, **receipt, 'fields': report}


def station_metadata(catalogue, fetch):
    manifest_path = catalogue / 'manifest.json'
    if fetch and not manifest_path.exists():
        catalogue.mkdir(parents=True, exist_ok=True)
        urls = {'ligmeteo': 'https://geoservizi.regione.liguria.it/geoserver/ows?service=WFS&version=1.0.0&'
                            'request=GetFeature&typeName=M1042%3AL2590&srsName=EPSG%3A4326&outputFormat=application%2Fjson'}
        for channel in ('Igro', 'Pluvio', 'Radio', 'Press'):
            urls['omirl-' + channel + '.json'] = 'https://omirl.regione.liguria.it/Omirl/rest/stations/' + channel
        captures = []
        for name, url in urls.items():
            dest = catalogue / name
            if dest.exists():
                raise ValueError(f'Uncatalogued station file already exists at {dest}; use a fresh directory or the archived manifest')
            body = urlopen(url, timeout=90).read()
            json.loads(body)
            captures.append((name, url, body))
        for name, _, body in captures:
            (catalogue/name).write_bytes(body)
        write_json(manifest_path, [{'file': name, 'url': url, 'sha256': sha(body), 'bytes': len(body)}
                                  for name, url, body in captures])
    manifest = {r['file']: r for r in json.loads(manifest_path.read_bytes())}
    result = {}
    for name in ['ligmeteo', 'omirl-Igro.json', 'omirl-Pluvio.json', 'omirl-Radio.json', 'omirl-Press.json']:
        data = (catalogue/name).read_bytes()
        if sha(data) != manifest[name]['sha256']:
            raise ValueError(f'Changed station registry {name}')
        rows = json.loads(data)
        for site, (fullname, short) in SITES.items():
            obj = result.setdefault(site, {'name': fullname, 'short_code': short, 'registry': {}})
            if name == 'ligmeteo':
                matches = [f['properties'] for f in rows['features'] if f['properties']['codice_sira'] == site]
                if len(matches) != 1 or matches[0]['codice_cmirl'] != short:
                    raise ValueError(f'Registry ID mismatch at {site}')
            else:
                matches = [r for r in rows if r['shortCode'] == short]
                if not matches:
                    continue
                xyz = [matches[0][key] for key in ('lon','lat','alt')]
                if obj.setdefault('longitude_latitude_elevation_m', xyz) != xyz:
                    raise ValueError(f'Conflicting station coordinates for {site}')
            obj['registry'][name] = {k: manifest[name][k] for k in ('url','sha256')}
    return result


def night_stats(values, start, field):
    vals = [values.get(start+i*STEP) for i in range(10)]
    observed = [v for v in vals if v is not None]
    result = {'accepted_hours': len(observed)}
    if len(observed) != 10:
        return result
    if field == 'precipitation':
        result.update(total=round(sum(observed), 4), wet_hours=sum(v > 0 for v in observed))
    elif field == 'station_pressure':
        result.update(mean=round(sum(observed)/10, 4), last_minus_first=round(vals[-1]-vals[0], 4))
    else:
        result.update(mean=round(sum(observed)/10, 4), maximum=max(observed))
    return result


def analyse(cache, catalogue, nights, fetch):
    if fetch:
        cache.mkdir(exist_ok=True, parents=True)
    metadata = station_metadata(catalogue, fetch)
    night_table = json.loads(nights.read_bytes())['months']
    night_selection = [(row['start_utc'], row['partition'], row['observed_class'])
                       for month in sorted(night_table) for row in night_table[month]['nights']]
    night_digest = sha(json.dumps(sorted(night_selection), separators=(',', ':'), ensure_ascii=False).encode())
    output = {'methods': 'Provider-valid finite hourly observations, using UTC interval starts. '
              'Complete ten-hour windows 20:00–06:00 UTC use the preassigned night classes from nights.json. '
              'Atmospheric pressure is measured at station elevation. Cumulative precipitation in each hourly interval '
              'is summed over complete nights. Solar irradiance is incident shortwave power, not net radiation or sensible '
              'heat flux. At Dego the new channels share a site with the wind target. Cross-site differences and this '
              'retrospective sample do not establish the cause of the wind discontinuity.',
              'night_selection_sha256': night_digest, 'stations': metadata, 'sources': {}, 'nights': {}}
    def per_site(site):
        return site, [(y, m, read_month(site, y, m, cache, fetch)) for y, m in MONTHS]
    with ThreadPoolExecutor(max_workers=2) as pool:
        for site, months in pool.map(per_site, SITES):
            for year, month, (values, details) in months:
                key = f'{year}-{month:02d}'
                output['sources'][details['csv']] = {k: v for k,v in details.items()
                                                  if k not in ('temporary_csv', 'query', 'selection_form')}
                output['sources'][details['csv']]['parameter_form'] = details['selection_form'].split('?')[0]
                output['sources'][details['csv']]['export_form'] = details['query'].split('?')[0]
                for night in night_table[key]['nights']:
                    start = datetime.strptime(night['start_utc'], '%Y-%m-%dT%H:%M:%SZ')
                    entry = output['nights'].setdefault(night['start_utc'], {
                        'dego_wind_class': night['observed_class'], 'partition':night['partition'], 'stations': {}})
                    entry['stations'][site] = {f: night_stats(series, start, f) for f, series in values.items()}
    return output


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('cache','catalogue','nights','output'):
        p.add_argument(name, type=Path)
    p.add_argument('--acquire', action='store_true')
    a = p.parse_args()
    write_json(a.output, analyse(a.cache, a.catalogue, a.nights, a.acquire))
