"""Reconstruct native velocities, clip only the publication surface to the ARPA water divides."""
from pathlib import Path
import argparse
import hashlib
import json
import re
import numpy as np
from pyproj import Transformer
import shapely
from shapely.geometry import shape, box, Point
from shapely.ops import transform, unary_union
from scipy.interpolate import RegularGridInterpolator
from solve import FRACTIONS,TOP
from terrain import HERE, WEST,SOUTH,EAST,NORTH,STEP

LAYER_CENTRES = (FRACTIONS[:-1] + FRACTIONS[1:]) / 2

def native_field(case):
    """Read the same cell-centred terrain-following field for all publication views."""
    ground=np.load(HERE/'terrain.npz')['ground_m']
    gy=np.arange(SOUTH,NORTH+STEP,STEP);gx=np.arange(WEST,EAST+STEP,STEP)
    terrain=RegularGridInterpolator((gy,gx),ground,bounds_error=False,fill_value=np.nan)
    raw=(case/'0/U').read_bytes()
    body=re.search(rb'internalField\s+nonuniform\s+List<vector>\s+\d+\s*\((.*?)\)\s*;',raw,re.S)[1]
    a=np.fromstring(body.translate(None,b'()'),sep=' ').reshape(len(FRACTIONS)-1,len(gy)-1,len(gx)-1,3)
    y=gy[:-1]+STEP/2;x=gx[:-1]+STEP/2
    interp=RegularGridInterpolator((LAYER_CENTRES,y,x),a,bounds_error=False,fill_value=np.nan)
    def sample(points):
        zz=terrain(points[:,[1,0]])
        sig=(points[:,2]-zz)/(TOP-zz)
        return interp(np.column_stack([sig,points[:,1],points[:,0]]))
    return terrain,sample,raw

def export(case,outline_file):
    origin=np.array([445000,4910000])
    convert=Transformer.from_crs(4326,32632,always_xy=True).transform
    shapes=[transform(convert,shape(x['geometry'])) for x in json.loads(outline_file.read_text())['features']]
    domain=unary_union(shapes);extent=box(WEST,SOUTH,EAST,NORTH)
    assert extent.covers(domain)
    terrain,sample,raw=native_field(case)
    geometry=domain.simplify(100,preserve_topology=True)
    lo,so,hi,no=geometry.bounds
    verts=[];indices={};faces=[]
    def index(px,py):
        pt=(round(px,2),round(py,2))
        if pt not in indices:indices[pt]=len(verts);verts.append(pt)
        return indices[pt]
    for j in np.arange(np.floor(so/1000)*1000,no,1000):
        for i in np.arange(np.floor(lo/1000)*1000,hi,1000):
            square=box(i,j,i+1000,j+1000)
            if not geometry.intersects(square):continue
            if geometry.covers(square):
                p,q,r,s=[index(*v) for v in [(i,j),(i+1000,j),(i+1000,j+1000),(i,j+1000)]]
                faces.extend([[p,q,r],[p,r,s]])
            else:
                for t in shapely.constrained_delaunay_triangles(geometry.intersection(square)).geoms:
                    faces.append([index(*v) for v in list(t.exterior.coords)[:3]])
    xy=np.array(verts);vertices=np.column_stack(((xy-origin)/1000,terrain(xy[:,::-1])/1000)).round(5)
    outline=[]
    for g in [geometry] if geometry.geom_type=='Polygon' else geometry.geoms:
        outline.append(((np.array(g.exterior.coords)-origin)/1000).round(4).tolist())
    pxy=np.array([(i,j) for j in np.arange(so+1700,no,3400) for i in np.arange(lo+1700,hi,3400) if domain.contains(Point(i,j))])
    paths=[];speeds=[]
    for height in (100,450):
        seeds=np.column_stack((pxy,terrain(pxy[:,::-1])+height))
        steps=[[] for _ in seeds]
        for direction in [-1,1]:
            pos=seeds.copy(); alive=np.arange(len(pos))
            traces=[[] for _ in seeds]
            for t in range(52):
                field=sample(pos);norm=np.linalg.norm(field,axis=1)
                show=shapely.contains_xy(domain,pos[:,0],pos[:,1])&np.isfinite(norm)&(norm>.2)
                for k,idx in enumerate(alive):
                    if show[k]:
                        v=pos[k];traces[idx].append([round((v[0]-origin[0])/1000,3),round((v[1]-origin[1])/1000,3),round(v[2]/1000,4),round(norm[k],3)])
                if not show.any():break
                alive=alive[show];pos=pos[show];ut=field[show];dt=direction*350/norm[show]
                mid=sample(pos+.5*dt[:,None]*ut)
                good=np.isfinite(mid).all(axis=1)
                alive=alive[good];pos=pos[good]+dt[good,None]*mid[good]
            for idx,tr in enumerate(traces):steps[idx]=tr[::-1] if direction<0 else steps[idx]+tr[1:]
        paths.extend(path for path in steps if len(path)>4)
    receipt=json.loads((HERE/'result.json').read_text());sh=hashlib.sha256(raw).hexdigest()
    station=convert(8.33939,44.45176);h=terrain([[station[1],station[0]]])[0]
    # The lowest model velocity is at its native vertical cell centre, not at a mast.
    v=sample(np.array([[*station,h+(TOP-h)*LAYER_CENTRES[0]+1e-4]]))[0]
    check=dict(domain_area_km2=extent.area/1e6,hydrographic_area_km2=domain.area/1e6,
        hydrographic_units_km2=[g.area/1e6 for g in shapes],fraction_covered=[extent.intersection(g).area/g.area for g in shapes],
        visible_triangles=len(faces),paths=len(paths),hydrographic_simplification_m=100,display_ground_step_m=1000,
        near_ground_at_dego={'native_first_layer_agl_m':round((TOP-h)*LAYER_CENTRES[0],2),'horizontal_speed_m_s':round(float(np.hypot(*v[:2])),4)},
        station_wind_takeoff_height='Uniform inflow uses the Cadibona wind; Dego sampling is above the local surface, at a different height from an unverified mast.',
        velocity_sha256=sh,outline_sha256=hashlib.sha256(outline_file.read_bytes()).hexdigest())
    # Input points geometrically defined in the first two 2km DTM diagnostic tiles, not stacks.
    test_crs=Transformer.from_crs(3003,32632,always_xy=True)
    for name,e,n in [('ferrania',1445919.19189,4912209.40548),('cengio',1437024.19189,4915624.40548)]:
        centre=Point(*test_crs.transform(e,n));old=box(425000,4906000,455000,4936000)
        check[name]={'point_role':'centre of 2 km terrain diagnostic tile in EPSG:3003, not an actual or proposed stack',
            'minimum_extended_domain_clearance_km':centre.distance(extent.boundary)/1000,
            'minimum_inner_domain_clearance_km':centre.distance(old.boundary)/1000,
            'geometric_circle_coverage':{str(d):{'old':old.intersection(centre.buffer(d*1000,quad_segs=720)).area/centre.buffer(d*1000,quad_segs=720).area,
                                              'extended':extent.intersection(centre.buffer(d*1000,quad_segs=720)).area/centre.buffer(d*1000,quad_segs=720).area} for d in (1,5,20,30,50)}}
    doc=dict(vertices=vertices.tolist(),faces=faces,paths=paths,outline=outline,units='kilometres relative to UTM32N origin (445000,4910000); z in km EGM2008, speed m/s',result=receipt,verification=check)
    (HERE/'view.json').write_text(json.dumps(doc,separators=(',',':'),allow_nan=False)+'\n')
    (HERE/'verification.json').write_text(json.dumps(check,indent=2)+'\n')
    print(len(vertices),len(faces),len(paths),check['fraction_covered'])
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('case',type=Path);p.add_argument('outline',type=Path)
    opt=p.parse_args();export(opt.case,opt.outline)
