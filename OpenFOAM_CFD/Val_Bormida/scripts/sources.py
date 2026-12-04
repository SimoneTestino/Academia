"""Rebuild a local SQLite wind catalogue or capture current public services in a new directory."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import sqlite3
import ssl
from tempfile import TemporaryDirectory
import certifi
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]
OPAS = 'https://opas.isprambiente.it/ws/val/SV-MAZZUCCA-MONTENOTTE.json'
PI = 'https://utility.arpa.piemonte.it/api_realtime/data_pie?station_code={}&page_size=2000'
OMIRL = 'https://omirl.regione.liguria.it/Omirl/rest/stations/Vento'
PI_CODES = ('116', '127', '325')

def catalogue(target):
    if target.exists():
        raise FileExistsError(target)
    db = sqlite3.connect(':memory:')
    db.executescript((ROOT / 'data/catalogue.sql').read_text())
    db.executemany('INSERT INTO provider VALUES (?,?,?,?,?)', [
        ('opas', 'ARPAL via OPAS/ISPRA', OPAS, 'IODL 2.0', 'Provider hour label; offset unconfirmed'),
        ('pi', 'Arpa Piemonte', PI, 'CC BY 4.0', 'ISO 8601 with explicit offset'),
        ('omirl', 'Regione Liguria / ARPAL OMIRL', OMIRL, None, 'Read refDate and provider metadata')
    ])
    registry = json.loads((ROOT / 'data/processed_data/stations.json').read_text())
    for name, lon, lat, code, network in registry:
        if code in PI_CODES or code == '1043':
            provider = 'pi' if code in PI_CODES else 'opas'
            db.execute('INSERT INTO station VALUES (?,?,?,?,?)', (provider, code, name, lon, lat))
    for obs in json.loads((ROOT / 'data/raw_data/1043.json').read_text()):
        db.execute('INSERT INTO wind VALUES (?,?,?,?,?,?)', ('opas','1043',obs['STR_DATA_OSSERVAZIONE'],
                   obs['VEL. VENTO'],obs['DIR. VENTO'],obs['VALIDAZIONE']))
    for code in PI_CODES:
        rows = json.loads((ROOT / 'data/raw_data' / f'wind-{code}.json').read_text())['data']
        for obs in rows:
            native_speed = obs['wind']
            db.execute('INSERT INTO wind VALUES (?,?,?,?,?,?)', ('pi',code,obs['date'],
                       None if native_speed is None else native_speed/3.6,obs['wind_direction'],'real-time'))
    db.commit()
    with target.open('xb'):
        pass
    try:
        with sqlite3.connect(target) as saved:
            db.backup(saved)
    except Exception:
        target.unlink()
        raise
    finally:
        db.close()

def capture(target):
    if target.exists():
        raise FileExistsError(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix='.capture-',dir=target.parent) as temp_dir:
        stage=Path(temp_dir)/'snapshot'
        stage.mkdir()
        _capture_into(stage)
        stage.rename(target)

def _capture_into(target):
    verified_tls=ssl.create_default_context(cafile=certifi.where())
    endpoints = {'opas-1043':OPAS, 'omirl-wind':OMIRL, **{f'pi-{code}':PI.format(code) for code in PI_CODES}}
    manifest = []
    for key, url in endpoints.items():
        with urlopen(url, timeout=30, context=verified_tls) as response:
            data = response.read()
        content = json.loads(data)
        rows = content['data'] if key.startswith('pi-') else content
        if not isinstance(rows, list) or not rows:
            raise ValueError(f'Empty or incompatible {key} response')
        if key == 'omirl-wind':
            required = {'shortCode','stationId','refDate','lat','lon'}
            if not all(required <= set(r) for r in rows):
                raise ValueError('OMIRL wind schema changed')
        name = f'{key}.json'
        (target/name).write_bytes(data)
        manifest.append({'file':name,'endpoint':url,'retrieved_utc':datetime.now(timezone.utc).isoformat(),
                         'rows':len(rows),'sha256':hashlib.sha256(data).hexdigest()})
    (target/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=['catalogue','capture'])
    parser.add_argument('destination',type=Path)
    args = parser.parse_args()
    {'catalogue':catalogue,'capture':capture}[args.action](args.destination)
