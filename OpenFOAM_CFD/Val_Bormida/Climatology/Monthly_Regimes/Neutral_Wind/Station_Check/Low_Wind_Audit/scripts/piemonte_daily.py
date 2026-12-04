"""Audit daily wind from the nine public anemometer sites in the extended map."""
import argparse
import calendar
import hashlib
import json
import math
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import date
from pathlib import Path
from statistics import median
from time import sleep
from urllib.error import URLError
from urllib.parse import urlencode, urlsplit

from neighbors import BERGALLI, PIEMONTE, capture, remote_json, verified_json, write_json

YEARS = range(2021, 2027)
SENSORS = {'004003900', '004095901', '004124900', '004201900', '005005901',
           '005074900', '006003900', '006012900', '006136900'}


def sites(catalogue):
    features = json.loads(catalogue.read_bytes())['features']
    result = {}
    for feature in features:
        lon, lat, _ = feature['geometry']['coordinates']
        p = feature['properties']
        if 7.99 <= lon <= 8.76 and 44.12 <= lat <= 44.96:
            sensor = p['sensor']
            key = f'PIE-{sensor[:6]}-{sensor[6:]}'
            if key in result:
                raise ValueError(f'Duplicate catalogue station {key}')
            result[key] = {k: p[k] for k in ('name', 'locality', 'municipality', 'quote', 'sensor')}
            result[key].update(longitude=lon, latitude=lat)
    if {r['sensor'] for r in result.values()} != SENSORS:
        raise ValueError('The extended-map catalogue differs from the nine audited anemometers')
    return result


def period_end(y):
    return date(y, 11, 30) if y == 2026 else date(y, 12, 31)


def inventory(directory, old, station, y, acquire):
    url = PIEMONTE + 'dati_giornalieri_meteo/?' + urlencode({
        'fk_id_punto_misura_meteo': station, 'data_min': f'{y}-01-01', 'data_max': str(period_end(y))})
    page, expected_rows = 1, None
    archive = old if station == BERGALLI and 2023 <= y <= 2025 else directory
    name = 'bergalli' if archive == old else station
    sources, rows, visited = {}, {}, set()
    while url:
        if url in visited or urlsplit(url).netloc != 'utility.arpa.piemonte.it':
            raise ValueError(f'Unexpected pagination {url}')
        visited.add(url)
        path = archive / f'{name}-{y}-{page}.json'
        if acquire:
            for attempt in range(3):
                try:
                    capture(path, lambda: remote_json(url))
                    break
                except (URLError, TimeoutError):
                    if attempt == 2:
                        raise
                    sleep(2 * (attempt + 1))
        obj, receipt = verified_json(path)
        if receipt['url'] != url or (expected_rows is not None and expected_rows != obj['count']):
            raise ValueError(f'Wrong acquisition receipt or changed page count at {path.name}')
        expected_rows = obj['count']
        sources[path.name] = receipt
        for row in obj['results']:
            dt = date.fromisoformat(row['data'])
            if (not row['fk_id_punto_misura_meteo'].endswith('/' + station + '/') or
                    dt.year != y or dt > period_end(y) or dt in rows):
                raise ValueError(f'Wrong site, date or duplicate in {path.name}: {dt}')
            rows[dt] = row
        page += 1
        url = obj['next']
    if len(rows) != expected_rows:
        raise ValueError(f'Provider row count mismatch for {station}, {y}')
    return rows, sources


def valid(row, field, index, high=math.inf):
    flag = row['vclasse'] or ''
    value = row[field]
    if len(flag) != 6 or flag[0] not in ('A', 'M') or flag[index] not in 'Z0' or value is None:
        return None
    if not math.isfinite(value) or not 0 <= value <= high:
        raise ValueError(f'Unexpected accepted value {row["data"]} {field}={value}')
    return value


def summarize(rows, n):
    mean = [(r, x) for r in rows if (x := valid(r, 'vmedia', 1)) is not None]
    speed = [v for _, v in mean]
    calm = [v for r in rows if (v := valid(r, 'durata_calma', 5, 1440)) is not None]
    gust = [v for r in rows if (v := valid(r, 'vraffica', 2)) is not None]
    sectors = Counter(r['settore_prevalente'] for r in rows if r['settore_prevalente']
                      and len(r['vclasse'] or '') == 6 and r['vclasse'][0] in ('A', 'M') and r['vclasse'][3] in 'Z0')
    if set(sectors) - set('N NNE NE ENE E ESE SE SSE S SSW SW WSW W WNW NW NNW'.split()):
        raise ValueError(f'Unexpected daily prevailing wind sector: {sectors}')
    # Each daily quantity carries its own quality flag.
    return {'calendar_days': n, 'provider_rows': len(rows), 'accepted_days': len(speed),
            'coverage': round(len(speed) / n, 5), 'manually_validated_speed_days': sum(r['vclasse'][0] == 'M' for r, _ in mean),
            'mean_of_daily_mean_m_s': round(sum(speed) / len(speed), 4) if speed else None,
            'median_daily_mean_m_s': round(median(speed), 4) if speed else None,
            'accepted_gust_days': len(gust), 'largest_daily_gust_m_s': max(gust) if gust else None,
            'days_by_prevailing_wind_from_sector': dict(sorted(sectors.items())),
            'days_mean_below_0p5_m_s': sum(x < .5 for x in speed),
            'accepted_calm_duration_days': len(calm),
            'mean_calm_minutes_per_valid_day': round(sum(calm) / len(calm), 2) if calm else None,
            'wind_quality_codes': dict(sorted(Counter((r['vclasse'] or '') for r in rows).items()))}


def run(catalogue, directory, old, fetch):
    stations = sites(catalogue)
    if fetch:
        directory.mkdir(parents=True, exist_ok=True)
        old.mkdir(parents=True, exist_ok=True)
    jobs = [(site, y) for site in stations for y in YEARS]
    def get(job):
        site, y = job
        return job, inventory(directory, old, site, y, fetch)
    sources, obs = {}, {site: {} for site in stations}
    # Two independent station/period requests at a time; honor provider pagination.
    with ThreadPoolExecutor(max_workers=2) as pool:
        for (site, y), (rows, refs) in pool.map(get, jobs):
            sources.update(refs)
            obs[site].update(rows)
    for site, station in stations.items():
        by_year, by_month = {}, {}
        grouped = defaultdict(list)
        for dt, row in obs[site].items():
            grouped[dt.year, dt.month].append(row)
        for y in YEARS:
            months = range(1, period_end(y).month + 1)
            annual = []
            for m in months:
                values = grouped[y, m]
                annual.extend(values)
                by_month[f'{y}-{m:02}'] = summarize(values, calendar.monthrange(y,m)[1])
            by_year[str(y)] = summarize(annual, (period_end(y) - date(y,1,1)).days + 1)
        full = summarize(list(obs[site].values()), (period_end(2026) - date(2021,1,1)).days + 1)
        valid_days = sorted(t for t, r in obs[site].items() if valid(r, 'vmedia', 1) is not None)
        station.update(full_period=full, first_valid_day=str(valid_days[0]) if valid_days else None,
                       last_valid_day=str(valid_days[-1]) if valid_days else None, by_year=by_year, by_month=by_month)
    return {'coverage_period': ['2021-01-01', '2026-11-30'], 'bounds_wgs84': [7.99,44.12,8.76,44.96],
            'inventory_url': 'https://www.arpa.piemonte.it/rischi_naturali/data/tr/velv/velv.geojson',
            'inventory_sha256': hashlib.sha256(catalogue.read_bytes()).hexdigest(),
            'description': 'Daily observations from ARPA Piemonte; 2026 ends on 30 November. Nine VELV stations inside the study rectangle. Daily mean speeds in m/s; four fields use the quality class in positions 1 (mean), 2 (gust), 3 (daily prevailing sector) and 5 (calm duration) after the validation character. Retain regional A/M validation and 0/Z class per variable. Duration below 0.3 m/s from the provider. The daily mean cannot recover individual calm hours, within-day wind direction or transport; days with missing data are excluded from means.',
            'provider_guide': 'https://www.arpa.piemonte.it/rischi_naturali/document/Guida_alla_lettura_dei_dati.pdf',
            'api': PIEMONTE + 'dati_giornalieri_meteo/', 'stations': stations, 'receipts': sources}


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('velv', type=Path)
    cli.add_argument('archive', type=Path)
    cli.add_argument('bergalli_archive', type=Path)
    cli.add_argument('--acquire', action='store_true')
    cli.add_argument('--out', type=Path, default=Path(__file__).resolve().parents[1] / 'data/piemonte-daily.json')
    args = cli.parse_args()
    write_json(args.out, run(args.velv, args.archive, args.bergalli_archive, args.acquire))
