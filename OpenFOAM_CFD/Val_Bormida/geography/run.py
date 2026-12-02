"""Reproduce the Bormida territorial catalogue and geographic inputs from public services."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import shutil
import ssl
import tempfile
from urllib.request import Request, urlopen

import certifi
from catalogue import compile_catalogue, config
from river import polygons
from water import triangulate
from satellite import mosaic
from terrain_inputs import export_geometry

def digest(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()

def dump(file, data):
    file.write_text(json.dumps(data,ensure_ascii=False,allow_nan=False,separators=(',',':'))+'\n')

def new_output(path, writer):
    if path.exists():
        raise FileExistsError(f'Choose a new output directory: {path}')
    path.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.bormida-',dir=path.parent) as temp:
        stage=Path(temp)/'result'
        stage.mkdir()
        writer(stage)
        stage.rename(path)

def capture(out):
    def fetch(item):
        name,spec=item
        req=Request(spec['url'],headers={'User-Agent':'Bormida-geography/1.0'})
        ctx=ssl.create_default_context(cafile=certifi.where())
        with urlopen(req,context=ctx,timeout=60) as response, (out/name).open('xb') as f:
            shutil.copyfileobj(response,f)
        if name.endswith(('.json','.geojson')) or name not in ['LocalitaPuntuali_21.zip','comuni']:
            doc=json.loads((out/name).read_bytes())
            if not doc or (isinstance(doc,dict) and 'error' in doc):
                raise ValueError(f'Provider returned an error for {name}')
        return {'file':name,'sha256':digest(out/name),'url':spec['url'],
                'captured_utc':datetime.now(timezone.utc).isoformat()}
    with ThreadPoolExecutor(max_workers=4) as pool:
        results=list(pool.map(fetch,config['files'].items()))
    dump(out/'capture.json',results)

def build(raw, out, frozen):
    if frozen:
        records={k:dict(file=k,sha256=v['sha256']) for k,v in config['files'].items()}
        asof=config['freeze_date']
        air_date='2026-12-01'
    else:
        captures=json.loads((raw/'capture.json').read_bytes())
        records={r['file']:r for r in captures}
        if len(records)!=len(captures) or set(records)!=set(config['files']):
            raise ValueError('Snapshot does not have the full, unique set of declared inputs')
        asof=max(r['captured_utc'][:10] for r in captures)
        air_date=records['pi-air.json']['captured_utc'][:10]
    for name in config['files']:
        if digest(raw/name)!=records[name]['sha256']:
            raise ValueError(f'Input checksum mismatch for {name}')
    geography=compile_catalogue(raw,asof,air_date)
    dump(out/'territory.json',geography)
    polygons(raw,out)
    triangulate(out)
    export_geometry(out)
    report={'mode':'verified original hashes' if frozen else 'new live snapshot',
            'territory_date':asof,'historical_liguria_air_series':'November 2026',
            'study':geography['study'],'rivers':len(geography['rivers']),
            'river_area_polygons':len(json.loads((out/'Bormida_water_UTM32.geojson').read_bytes())['features']),
            'outputs':{p.name:digest(p) for p in sorted(out.iterdir())}}
    dump(out/'receipt.json',report)
    print(report['mode'],geography['study']['stationRecords'],'station entries,',
          geography['study']['settlementCount'],'centres/nuclei,',report['rivers'],'WFD records,',
          report['river_area_polygons'],'water polygons.')

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    sub=cli.add_subparsers(dest='operation',required=True)
    get=sub.add_parser('capture');get.add_argument('destination',type=Path)
    assemble=sub.add_parser('build');assemble.add_argument('snapshot',type=Path);assemble.add_argument('destination',type=Path)
    assemble.add_argument('--frozen',action='store_true',help='Require every original SHA-256 from the historical capture')
    texture=sub.add_parser('satellite');texture.add_argument('tile_cache',type=Path);texture.add_argument('destination',type=Path)
    args=cli.parse_args()
    action={'capture':lambda out:capture(out),
            'build':lambda out:build(args.snapshot,out,args.frozen),
            'satellite':lambda out:mosaic(args.tile_cache,out)}[args.operation]
    new_output(args.destination,action)
