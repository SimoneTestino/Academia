"""Triangulate actual wetted polygons in projected coordinates with holes retained."""
from pathlib import Path
import math,json
import numpy as np
from shapely import box,constrained_delaunay_triangles,segmentize
from shapely.geometry import shape
ROOT=Path(__file__).resolve().parent
def triangulate(out):
    infile=out/"Bormida_water_UTM32.geojson"
    doc=json.loads(infile.read_text())
    points=[];faces=[];seen={}
    ref_area=0.
    for feature in doc["features"]:
        poly=shape(feature["geometry"])
        ref_area+=poly.area
        x0,y0,x1,y1=poly.bounds
        for x in range(math.floor(x0/120)*120,math.ceil(x1/120)*120,120):
            for y in range(math.floor(y0/120)*120,math.ceil(y1/120)*120,120):
                clip=poly.intersection(box(x,y,x+120,y+120))
                if clip.area==0: continue
                tris=constrained_delaunay_triangles(segmentize(clip,40))
                for tri in tris.geoms:
                    face=[]
                    for xy in list(tri.exterior.coords)[:3]:
                        key=tuple(round(float(c),4) for c in xy[:2])
                        if key not in seen:
                            seen[key]=len(points)
                            points.append(key)
                        face.append(seen[key])
                    if len(set(face))==3:faces.append(face)
    pts=np.array(points);f=np.array(faces)
    q=pts[f]
    aa,bb=q[:,1]-q[:,0],q[:,2]-q[:,0]
    area=.5*abs(aa[:,0]*bb[:,1]-aa[:,1]*bb[:,0]).sum()
    assert abs(area-ref_area)/ref_area < .00001
    np.savez_compressed(out/"water_mesh.npz",xy_m=pts,triangles=f.astype("int32"))
    print("mapped area m²",ref_area,"retained",area,"features",len(doc["features"]),"triangles",len(f))
