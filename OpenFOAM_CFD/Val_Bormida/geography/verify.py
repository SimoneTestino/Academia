"""Audit generated GIS outputs. --historical additionally enforces the project freeze."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from PIL import Image
from shapely.geometry import shape

def read(path):return json.loads(path.read_bytes())
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('build',type=Path)
    cli.add_argument('--imagery',type=Path)
    cli.add_argument('--historical',action='store_true')
    args=cli.parse_args();out=args.build
    ref=read(Path(__file__).with_name('reference.json'))
    catalogue=read(out/'territory.json');study=catalogue['study']
    assert len({point['id'] for point in catalogue['settlements']})==study['settlementCount']
    assert sum(point['population'] for point in catalogue['settlements'])==study['settlementPopulation']
    assert sum(study['stationClasses'].values())==len(catalogue['stations'])
    assert all(point['kind'] in {'nucleus','centre'} for point in catalogue['settlements'])
    polygons=read(out/'Bormida_water_UTM32.geojson')['features']
    area=sum(shape(feature['geometry']).area for feature in polygons)
    with np.load(out/'water_mesh.npz') as mesh:
        triangles=mesh['xy_m'][mesh['triangles']]
        ab=triangles[:,1]-triangles[:,0];ac=triangles[:,2]-triangles[:,0]
        tri_area=.5*abs(ab[:,0]*ac[:,1]-ab[:,1]*ac[:,0]).sum()
        assert abs(area-tri_area)/area<.00001
    with np.load(out/'context_mesh.npz') as context:
        vertices=context['xyz_local_m'];faces=context['quad_indices'];uv=context['uv']
        assert np.isfinite(vertices).all() and len(uv)==len(vertices) and ((uv>=0)&(uv<=1)).all()
        assert faces.min()>=0 and faces.max()<len(vertices)
    if args.historical:
        assert read(out/'receipt.json')['mode']=='verified original hashes'
        assert sha(out/'territory.json')==ref['original_territory_sha256']
        assert sha(out/'Bormida_water_UTM32.geojson')==ref['water_geojson_sha256']
        assert len(triangles)==ref['water_projected_triangles']
    if args.imagery:
        m=read(args.imagery/'satellite.json');imfile=args.imagery/'Bormida_Sentinel2_2016.jpg'
        with Image.open(imfile) as image: assert image.size==(m['width'],m['height'])
        assert m['crs']=='EPSG:32632' and len(m['tiles'])==12 and sha(imfile)==m['sha256']
        if args.historical:assert m['sha256']==ref['satellite']['sha256']
    print(f"Audited {len(polygons)} mapped polygons, {len(triangles)} water triangles and {len(faces)} terrain quadrilaterals.")
