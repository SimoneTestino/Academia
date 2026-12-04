"""Reproject the EOX Sentinel-2 2016 mosaic to the context terrain's exact UTM footprint."""
import hashlib
import json
import ssl
import os
import tempfile
import certifi
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

import numpy as np
from PIL import Image
import rasterio
from rasterio.transform import from_bounds
from rasterio.warp import reproject, transform_bounds, Resampling

HERE = Path(__file__).resolve().parent
DEM = HERE.parent / 'data/processed_data/overview_100m.tif'
URL = 'https://tiles.maps.eox.at/wms?'
STEP = 25
TILE = 1024


def tile(task):
    cache, key, bounds, w, h = task
    p = cache / (key + '.jpg')
    url = URL + urlencode(dict(SERVICE='WMS', VERSION='1.1.1', REQUEST='GetMap',
                              LAYERS='s2cloudless_3857', STYLES='', SRS='EPSG:3857',
                              BBOX=','.join(map(str, bounds)), WIDTH=w, HEIGHT=h, FORMAT='image/jpeg'))
    if not p.exists():
        with urlopen(url, timeout=100, context=ssl.create_default_context(cafile=certifi.where())) as response:
            payload = response.read()
        im = Image.open(BytesIO(payload))
        if im.size != (w, h) or im.format != 'JPEG':
            raise ValueError(f'Unexpected WMS tile {key}')
        with tempfile.NamedTemporaryFile(dir=cache,delete=False) as temp:
            temp.write(payload)
        os.replace(temp.name,p)
    with Image.open(p) as im:
        rgb = np.asarray(im.convert('RGB'))
    if rgb.shape != (h,w,3) or rgb.max() == rgb.min():
        raise ValueError(f'Empty WMS tile {key}')
    return rgb, dict(tile=key, bounds=bounds, url=url, sha256=hashlib.sha256(p.read_bytes()).hexdigest())


def mosaic(cache,out_dir):
    cache.mkdir(parents=True, exist_ok=True)
    with rasterio.open(DEM) as dem:
        bounds = tuple(dem.bounds)
    west, south, east, north = transform_bounds('EPSG:32632', 'EPSG:3857', *bounds, densify_pts=41)
    width = round((bounds[2]-bounds[0])/STEP)
    height = round((bounds[3]-bounds[1])/STEP)
    dx,dy=(east-west)/width,(north-south)/height
    source = np.empty((height,width,3), 'uint8')
    offsets = [(x,y) for y in range(0,height,TILE) for x in range(0,width,TILE)]
    tasks=[]
    for x,y in offsets:
        w,h=min(TILE,width-x),min(TILE,height-y)
        tasks.append((cache, f'{x}-{y}', (west+x*dx,north-(y+h)*dy,west+(x+w)*dx,north-y*dy),w,h))
    receipt=[]
    with ThreadPoolExecutor(4) as pool:
        for (x,y),(rgb, record) in zip(offsets,pool.map(tile,tasks)):
            h,w=rgb.shape[:2]
            source[y:y+h,x:x+w]=rgb
            receipt.append(record)
    result=np.zeros_like(source)
    for i in range(3):
        reproject(source[:,:,i],result[:,:,i],
                  src_crs='EPSG:3857',src_transform=from_bounds(west,south,east,north,width,height),
                  dst_crs='EPSG:32632',dst_transform=from_bounds(*bounds,width,height),
                  resampling=Resampling.bilinear)
    out=out_dir/'Bormida_Sentinel2_2016.jpg'
    Image.fromarray(result).save(out,quality=94,subsampling=0)
    meta=dict(bounds=bounds,crs='EPSG:32632',pixel_m=STEP,width=width,height=height,
              rows='north to south',sha256=hashlib.sha256(out.read_bytes()).hexdigest(),tiles=receipt,
              attribution='Sentinel-2 cloudless – https://s2maps.eu by EOX IT Services GmbH (Contains modified Copernicus Sentinel data 2016 & 2017)',
              licence='CC BY 4.0',licence_source='https://eox.at/2024/08/sentinel-2-cloudless-2023/',
              qualification='Composited historical imagery. 25 m output sampling, separate from terrain elevation.')
    (out_dir/'satellite.json').write_text(json.dumps(meta,indent=2,ensure_ascii=False)+'\n')
