"""Reconcile observed coverage at Carcare, Cengio and Saliceto using the source archive.

See README.md for regional archive input and the independently acquired Piemonte extracts.
"""
import argparse
import csv
import hashlib
import io
import json
import math
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path
from urllib.request import Request, urlopen
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
PORTAL = 'https://aria.ambiente.piemonte.it/ariaweb/'
MEASURES = PORTAL + 'ariaws/rest/getRilevamenti?offset=0&limit=1000'
ANNUAL = PORTAL + 'awws/airdbService/reports/yearly/{}/004201.800'
OPAS = 'https://opas.isprambiente.it'
LIGURIA = {'S180001': ('1045', 'SV-CARCARE', 'Carcare'), 'S230009': ('1047', 'SV-PARASACCO-CENGIO', 'Cengio–Rio Parasacco')}
FIELDS = ('NO', 'NO2', 'NOx', 'CO', 'SO2', 'O3', 'PM10', 'PM25', 'BENZENE', 'VEL. VENTO')
REPORT = 'https://www.arpa.piemonte.it/media/10087'
MOIZO = 'https://webgis.arpa.piemonte.it/qualita_aria_webapp/dati_anagrafici/index.php?NUMCODICE=004201-800'


def load_json(path):
    return json.loads(path.read_bytes())


def checksum(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path, data):
    part = path.with_suffix(path.suffix + '.tmp')
    part.write_bytes(data)
    part.replace(path)


def measurement_request(year, gases=False):
    return {'periodo_da': f'0101{year}', 'periodo_a': f'0101{year}' if gases else f'3112{year}',
            'stazioni': [{'id_stazione': '004201.800', 'parametri': ['04', '05'] if gases else ['PM10_GBV', 'M3_034']}],
            'flag_validato': False, 'formato': 'json'}


def piedmont_sources(archive, acquire):
    leads = {}
    captures = {}
    for year in range(2023, 2026):
        queries = {'annual': (ANNUAL.format(year), None),
                   'filter': (MEASURES, measurement_request(year)),
                   'gases-jan01': (MEASURES, measurement_request(year, gases=True))}
        for kind, (url, body) in queries.items():
            filename = f'moizo-{year}-{kind}.json'
            path = archive / filename
            receipt = path.with_suffix('.receipt.json')
            if not path.exists() and acquire:
                archive.mkdir(parents=True, exist_ok=True)
                payload = json.dumps(body).encode() if body else None
                with urlopen(Request(url, data=payload, headers={'Content-Type': 'application/json'}), timeout=45) as response:
                    raw = response.read()
                result = json.loads(raw)
                if body and (result['resultTotalCount'] != len(result['risultati']) or not result['risultati']):
                    raise ValueError(f'Incomplete returned page: {filename}')
                save(receipt, (json.dumps({'url': url, 'request': body, 'sha256': hashlib.sha256(raw).hexdigest()},
                                          indent=2) + '\n').encode())
                save(path, raw)
            meta = load_json(receipt)
            if meta != {'url': url, 'request': body, 'sha256': checksum(path)}:
                raise ValueError(f'Source receipt mismatch: {path.name}')
            leads[filename] = meta
            captures[year, kind] = load_json(path)
    return captures, leads


def annual_coverage(station, catalogue):
    result = defaultdict(list)
    with catalogue.open() as f:
        for row in csv.DictReader(f):
            if row['station'] == station and row['metric'] == 'annual_mean':
                result[row['pollutant']].append(int(row['year']))
    return dict(result)


def liguria_daily(archive, code):
    stats = {}
    with ZipFile(archive) as z:
        for name in sorted(n for n in z.namelist() if n.startswith('rqa_indicatori_gg_') and n.endswith('.csv')):
            values = defaultdict(list)
            with z.open(name) as f:
                for row in csv.DictReader(io.TextIOWrapper(f, encoding='utf-8-sig')):
                    label = row['nome_indicatore']
                    if row['cod_ubic'] != code or not row['valore_format'].strip():
                        continue
                    if label.split(':')[-1].strip() not in ('valore media giornaliera', 'media giornaliera', 'valore massima media mobile su 8 ore', 'valore massima media 8 oraria'):
                        continue
                    values[label].append(row)
            per_indicator = {}
            for label, rows in sorted(values.items()):
                days = sorted({r['giorno'] for r in rows})
                if len(days) != len(rows):
                    raise ValueError(f'Duplicate day {name} {code} {label}')
                per_indicator[label] = {'observed_days': len(days), 'first_day': days[0], 'last_day': days[-1],
                                        'provider_validation_codes': dict(Counter(r['cod_liv_validazione'] for r in rows))}
            stats[name[-8:-4]] = per_indicator
    return stats


def liguria_record(code, site, catalogue, rqa):
    identity, alias, local_name = site
    project = HERE.parents[1]
    key = f'data/raw_data/{identity}.json'
    source = project / key
    receipt = load_json(project / 'data/manifest.json')['inputs'][key]
    if checksum(source) != receipt['sha256']:
        raise ValueError(f'OPAS snapshot digest: {code}')
    snapshot = load_json(source)
    record = snapshot['station']
    if record['COD_STAZIONE'] != identity or record['NOME_STAZIONE'] != alias:
        raise ValueError(f'Unexpected network identity: {code}')
    rows = [dict(zip(snapshot['columns'], row, strict=True)) for row in snapshot['records']]
    slots = [datetime.strptime(r['STR_DATA_OSSERVAZIONE'], '%d-%m-%Y %H') for r in rows]
    if len(set(slots)) != len(rows):
        raise ValueError(f'Duplicate hour: {code}')
    observed = {}
    for key in FIELDS:
        fields = [float(r[key]) for r in rows if r[key] is not None and r['VALIDAZIONE'] == 'OPERATORE_PRIMO_LIVELLO']
        if not all(map(math.isfinite, fields)):
            raise ValueError(f'Non-finite OPAS value: {code}, {key}')
        observed[key] = {'non_null_first_level_hours': len(fields), 'negative_values': sum(v < 0 for v in fields)}
    return {'name': local_name, 'regional_id': code, 'opas_id': identity, 'area': record['TIPO_ZONA'],
            'station_type': record['TIPO_STAZIONE'], 'displayed_parameters': ['NO2', 'CO', 'SO2'] if code == 'S180001' else ['NO2','O3','PM2.5','PM10'],
            'hourly': {'snapshot': source.name, 'sha256': receipt['original_response_sha256'], 'first_label': min(slots).isoformat(),
                       'last_label': max(slots).isoformat(), 'rows': len(rows), 'channels': observed, 'url': receipt['source_url']},
            'daily': liguria_daily(rqa, code),
            'annual_mean_years_in_existing_catalogue': annual_coverage(local_name, catalogue),
            'sources': [OPAS + '/str_dataview_station/' + identity, OPAS + '/ws/rete_monitoraggio.json',
                        'https://dati.regione.liguria.it/dataset/ds-659', 'https://servizi.regione.liguria.it/page/welcome/QUALITA_ARIA']}


def moizo_record(captures):
    by_year = {}
    for year in range(2023, 2026):
        summary = {}
        for kind in ('filter', 'gases-jan01'):
            payload = captures[year, kind]
            if len(payload['risultati']) != payload['resultTotalCount']:
                raise ValueError('Partial download')
            groups = defaultdict(list)
            for row in payload['risultati']:
                if row['id_stazione'] != '22-004201-800' or not row['data'].endswith(str(year)):
                    raise ValueError('Unexpected Piemonte station/date')
                groups[row['id_parametro']].append(row)
            for key, rows in groups.items():
                samples = [r for r in rows if r['stato'] == 'V' and r.get('valore') is not None]
                if len(rows) != len({(r['data'],r['ora']) for r in rows}):
                    raise ValueError('Duplicate Piemonte timestamp')
                if kind == 'filter' and any(r['ora'] != '23:59' for r in rows):
                    raise ValueError('Filter extract clock labels changed')
                monthly = defaultdict(set)
                for r in samples:
                    monthly[r['data'][-7:]].add(r['valore'])
                summary[key] = {'window': 'calendar year' if kind == 'filter' else 'January 1 only',
                                'provider_status_counts': dict(Counter(r['stato'] for r in rows)),
                                'valid_number_records': len(samples), 'native_unit': rows[0]['desc_unita_misura']}
                if key == 'M3_034':
                    summary[key]['distinct_valid_values_by_month'] = {k: len(v) for k,v in sorted(monthly.items())}
        mean_rows = []
        for r in captures[year, 'annual']:
            if r['anno'] != year or r['codice_istat_comune'] != '004201' or r['progr_punto_com'] != 800:
                raise ValueError('Unexpected yearly Piemonte identity')
            if r['id_parametro'] in ('PM10_GBV', 'M3_034') and r['id_aggregazione'] == 711:
                mean_rows.append({'parameter': r['id_parametro'], 'value': r['valore'],
                                  'unit': 'ng/m³' if r['id_parametro'] == 'M3_034' else 'µg/m³'})
        by_year[str(year)] = {'sample_coverage': summary, 'annual_means': mean_rows}
    return {'name': 'Saliceto – Moizo', 'eoi': 'IT1519A', 'regional_key': '004201.800',
            'type': 'Fondo rurale', 'elevation_m_asl': 388, 'station_start': '1999-12-01',
            'inventory_start': {'NO, NO2, NOx, O3': '2000-07-01', 'PM10 (gravimetrico), benzo(a)pirene su PM10': '2002-01-01',
                                'benzo(a)antracene, benzo(b+j+k)fluorantene, indeno(1,2,3-cd)pirene su PM10': '2007-01-01'},
            'by_year': by_year, 'sources': [MOIZO, 'https://servizi.regione.piemonte.it/catalogo/qualita-dellaria-piemonte',
                                            REPORT + '#page=25', REPORT + '#page=55', REPORT + '#page=116'],
            'timing': 'NO2 and O3 hourly data sampled on January 1 of each year to check cadence. Daily PM10 filter records. ARPA reports monthly BaP determination; dated portal entries can repeat that result on several valid filter days. They are not independent daily PAH assays.'}


def build(rqa, catalogue, archive, acquire):
    if checksum(rqa) != load_json(HERE / 'annual-inputs.json')['rqa.zip']['sha256']:
        raise ValueError('Changed regional daily-indicator archive')
    captures, receipts = piedmont_sources(archive, acquire)
    return {'scope': 'Ambient chemical observations at three additional sites; rainfall availability reported separately.',
            'definitions': 'A listed channel or non-null first-level value does not establish a final validated concentration. Negative values are counted, never clipped. Daily regional indicators include daily means and maxima of rolling 8-hour averages, distinguished by source label. Annual means are indexed from annual-measurements.csv.',
            'liguria': {code: liguria_record(code, site, catalogue, rqa) for code,site in LIGURIA.items()},
            'piemonte': moizo_record(captures), 'piemonte_source_receipts': receipts,
            'rainfall': {'site': 'Altare, upper Bormida di Mallare basin', 'network': 'RICREA – Contratto di Fiume, SRS',
                         'spatial_domain_km2_approx': 50, 'mapped_rain_field_resolution_m': 100, 'map_step_minutes': 1,
                         'evidence': 'Installed network observed September 2025 rainfall. Public event animation for September 21–22, 2025. Continuous numerical archive, gauge coordinates and co-located pollutant or wind measurements not established by these sources.',
                         'sources': ['https://interreg-marittimo.eu/documents/d/smart-twin-transition/it-marittimo-news-projects_1-pdf#page=18','https://www.cdf-liguria.net/cdf-comune-di-altare-sv/','https://www.cdf-liguria.net/wp-content/uploads/2025/11/Evento_20250921-22.mp4']}}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('rqa_zip', type=Path)
    parser.add_argument('annual_catalogue', type=Path)
    parser.add_argument('piemonte_cache', type=Path)
    parser.add_argument('--acquire', action='store_true')
    parser.add_argument('--output', type=Path, default=HERE / 'external-stations.json')
    args = parser.parse_args()
    save(args.output, (json.dumps(build(args.rqa_zip, args.annual_catalogue, args.piemonte_cache, args.acquire), ensure_ascii=False, indent=2, allow_nan=False) + '\n').encode())
