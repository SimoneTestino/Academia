"""Extract mapped water polygons near the WFD centreline in the upper-valley survey window."""
import hashlib
import json
from pathlib import Path
import sys
from shapely.geometry import shape, mapping
from shapely.ops import transform, unary_union
from pyproj import Transformer

to_grid=Transformer.from_crs(4326,32632,always_xy=True).transform
def polygons(raw,out):
    atlas=json.loads((raw/'ligriver').read_bytes())['features']
    axis=unary_union([transform(to_grid,shape(f['geometry'])) for f in atlas if 'bormida' in f['properties']['NOME'].lower()])
    selected=[]
    for f in json.loads((raw/'wetland-liguria').read_bytes())['features']:
        geom=transform(to_grid,shape(f['geometry']))
        if not geom.is_valid: geom=geom.buffer(0)
        if geom.is_empty or not geom.intersects(axis):continue
        # A polygon belongs here only where the regional river axis passes through it.
        if geom.intersection(axis).length<10:continue
        selected.append(dict(type='Feature',id=f['id'],properties={'classid':f['properties']['classid']},
                             geometry=mapping(geom.simplify(1,preserve_topology=True))))
    if not selected:raise ValueError('No water polygons')
    obj=dict(type='FeatureCollection',crs={'type':'name','properties':{'name':'urn:ogc:def:crs:EPSG::32632'}},
             features=selected)
    path=out/'Bormida_water_UTM32.geojson'
    path.write_text(json.dumps(obj,separators=(',',':'))+'\n')
    print(len(selected),'mapped water features',path.stat().st_size,'bytes',hashlib.sha256(path.read_bytes()).hexdigest())
