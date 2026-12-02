"""Rebuild the station, settlement and river catalogue from archived public inputs."""
import csv
import hashlib
import io
import json
import zipfile
from collections import Counter
from shapely import contains_xy, prepare
from shapely.geometry import shape, Point
from pyproj import Transformer
from pathlib import Path
HERE=Path(__file__).resolve().parent
config=json.loads((HERE/'sources.json').read_bytes())
PARAMS=config['pi_params']
OM_PARAMETERS=config['omirl_parameters']
SOURCES={k:v['url'] for k,v in config['files'].items()} | config['links']
API='https://utility.arpa.piemonte.it/api_realtime/'
ARPA_AIR=SOURCES['pi-air.json'].split('/query?')[0]
ARPA_WATER=SOURCES['piwq'].split('/query?')[0]

def read(path):
    return json.loads(path.read_bytes())

WGS=Transformer.from_crs(32632,4326,always_xy=True)
UTM=Transformer.from_crs(4326,32632,always_xy=True)

def compile_catalogue(raw, asof, air_date):
    polygon=shape(read(raw/'basin.geojson')['features'][0]['geometry'])
    prepare(polygon)
    def in_basin(lon,lat):return bool(contains_xy(polygon,lon,lat) or polygon.touches(Point(lon,lat)))
    stations={}
    def add(id,name,network,kind,lon,lat,parameters,source,period,unit,quality,**kw):
        if not (7<lon<10 and 43<lat<46):return
        inside=in_basin(lon,lat)
        if not inside and not kw.pop('context',False):return
        e,n=UTM.transform(lon,lat)
        record=dict(id=id,name=name,network=network,kind=kind,lon=round(lon,7),lat=round(lat,7),
                    easting=round(e,2),northing=round(n,2),insideBasin=inside,parameters=parameters,
                    source=source,period=period,unit=unit,quality=quality,**kw)
        if id in stations:raise ValueError(id)
        stations[id]=record
    for r in read(HERE/'liguria-no2-nov2026.json'):
        if 'valid' not in r:continue
        add('opas-'+r['id'],r['name'],'ARPAL / ISPRA OPAS','air',r['longitude'],r['latitude'],['NO₂'],r['stationUrl'],'2026-11-01 / 2026-11-30','µg/m³','validated-hours',validHours=r['valid'],expectedHours=r['expectedHours'])
    for f in read(raw/'pi-air.json')['features']:
        a=f['attributes'];g=f['geometry']
        add('pi-air-'+a['CODICE_EOI'],a['DENOMINAZIONE'],'Arpa Piemonte SRRQA','air',g['x'],g['y'],[],ARPA_AIR,air_date,'','station-metadata')
    piem={}
    for k,(param,unit) in PARAMS.items():
        for f in read(raw/k)['features']:
            a=f['properties'];lon,lat,*_=f['geometry']['coordinates']
            p=piem.setdefault(a['sensor'],dict(a=a,lon=lon,lat=lat,measures={}))
            p['measures'][param]=unit
    for code,p in piem.items():
        a=p['a'];u=p['measures']
        add('pi-mh-'+code,a['name'],'Arpa Piemonte','hydrometric' if 'water level' in u else 'meteo',
            p['lon'],p['lat'],list(u),API+'docs',asof,' · '.join(x for x in u.values() if x),
            'sensor-inventory',units=u,municipality=a['municipality'],context=a['name']=='PONZONE BRIC BERTON')
    om={}
    for k,(param,unit) in OM_PARAMETERS.items():
        for a in read(raw/('omirl-'+k+'.json')):
            code=a['shortCode']; p=om.setdefault(code,dict(a=a,measures={}))
            if abs(a['lat']-p['a']['lat'])>0.0002 or abs(a['lon']-p['a']['lon'])>0.0002:raise ValueError(code)
            p['measures'][param]=unit
    for code,p in om.items():
        a=p['a'];u=p['measures']
        add('omirl-'+code,a['name'],'ARPAL / OMIRL','hydrometric' if 'water level' in u else 'meteo',
            a['lon'],a['lat'],list(u),'https://omirl.regione.liguria.it/',asof,
            ' · '.join(x for x in u.values() if x),'sensor-inventory',units=u,municipality=a['municipality'],
            context=a.get('name','').casefold()=='altare')
    for f in read(raw/'ligwater')['features']:
        a=f['properties']; code=a['sigla_stazione']
        add('lig-wq-'+code+'-'+str(a['id']),code,'Regione Liguria','river-quality',*f['geometry']['coordinates'][:2],
            ['surface water'],SOURCES['meta-1726.xml'],asof,'','sampling-site',mode=a['tipo_monit'])
    for f in read(raw/'piwq')['features']:
        a=f['properties']
        add('pi-wq-'+str(a['CODICE_PUNTO']),a['NOME_PUNTO'],'Arpa Piemonte','river-quality',*f['geometry']['coordinates'][:2],
            ['surface water'],ARPA_WATER,asof,'','sampling-site',municipality=a['COMUNE'])
    localities=[]
    with (raw/'comuni').open(encoding='cp1252',newline='') as c:
        municipalities={int(r['Codice Comune formato alfanumerico']):r['Denominazione in italiano'] for r in csv.DictReader(c,delimiter=';')}
    with zipfile.ZipFile(raw/'LocalitaPuntuali_21.zip') as archive:
        with archive.open(next(n for n in archive.namelist() if n.endswith('.csv'))) as stream:
            for r in csv.DictReader(io.TextIOWrapper(stream,encoding='cp1252'),delimiter='\t'):
                if r['COD_REG'] not in ('1','7') or r['TIPO_LOC'] not in ('1','2'):continue
                e,n=[float(r[k].replace(',','.')) for k in ('POINT_X','POINT_Y')]
                lon,lat=WGS.transform(e,n)
                if not in_basin(lon,lat):continue
                localities.append(dict(id=r['LOC_ID'],name=r['NOME'],municipality=municipalities[int(r['PRO_COM'])],
                                  municipalityId=r['PRO_COM'].zfill(6),kind='centre' if r['TIPO_LOC']=='1' else 'nucleus',
                                  municipalSeat=r['CENTRO_CL']=='1',population=int(r['POP21']),year=2021,
                                  easting=round(e,2),northing=round(n,2),lon=round(lon,7),lat=round(lat,7)))
    rivers=[]
    for files,name_key,euid_key,url in [(raw/'ligriver','NOME','COD_EU',SOURCES['meta-2326.xml']),
               (raw/'pi-rivers.geojson','NOME','WISE','https://webgis.arpa.piemonte.it/ags/rest/services/acqua/Reticolo_idrografico_WFD_2000_60_CE/FeatureServer/1')]:
        for f in read(files)['features']:
            a=f['properties']; name=a[name_key]
            if 'bormida' not in name.casefold():continue
            g=shape(f['geometry']).simplify(.00006,preserve_topology=True)
            parts=[g] if g.geom_type=='LineString' else list(g.geoms)
            paths=[[[round(x,6),round(y,6)] for x,y,*_ in path.coords] for path in parts]
            rivers.append(dict(id=a[euid_key],name=name,paths=paths,source=url))
    if len(set(r['id'] for r in localities))!=len(localities):raise ValueError('Duplicate settlement')
    groups=Counter(s['kind'] for s in stations.values())
    study=dict(stationClasses=dict(groups),stationRecords=len(stations),settlementCount=len(localities),
               municipalityCount=len({x['municipalityId'] for x in localities}),settlementPopulation=sum(x['population'] for x in localities),
               selection='Centres and nuclei whose ISTAT representative point falls inside the ARPA Bormida basin. Scattered dwellings and production areas are outside this extract. The count is attached to the whole locality. Municipal seats are distinct from listed historic districts.',
               water='Two regional WFD line inventories, visual simplification only. Independent provider identifiers retained near the regional boundary.',
               riverContract='Altare / ADAPT: published report describes monitoring planned for Bormida di Mallare and Rio Fossato hydraulic work. Project instrument coordinates and commissioning not established by this report.')
    return dict(study=study,stations=sorted(stations.values(),key=lambda x:x['id']),settlements=sorted(localities,key=lambda x:x['id']),
                rivers=rivers,sources={'settlements':SOURCES['LocalitaPuntuali_21.zip'],'populationLicence':'https://www.istat.it/note-legali/',
                'riverContract':SOURCES['contratto.pdf'],'regionHydrology':SOURCES['meta-2326.xml'],'meteorology':'https://omirl.regione.liguria.it/'})
