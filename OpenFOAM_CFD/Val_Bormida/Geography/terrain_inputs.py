"""Export a lightweight georeferenced review mesh and map UVs without filling terrain gaps."""
from pathlib import Path
import json
import numpy as np
import rasterio

def export_geometry(output):
    dem=Path(__file__).resolve().parents[1]/'data/processed_data/overview_100m.tif'
    stride=4
    with rasterio.open(dem) as ds:
        if ds.crs.to_epsg()!=32632 or ds.res!=(100,100):
            raise ValueError('Unexpected terrain grid')
        heights=ds.read(1,masked=True)[::stride,::stride]
        rows,cols=heights.shape
        ri,ci=np.indices((rows,cols))
        x=ds.transform.c + ds.transform.a*(stride*ci+.5)
        y=ds.transform.f + ds.transform.e*(stride*ri+.5)
        valid=~np.ma.getmaskarray(heights)
        west,south,east,north=ds.bounds
        ids=np.full((rows,cols),-1,dtype=np.int32)
        ids[valid]=np.arange(np.count_nonzero(valid))
        vertices=np.column_stack((x[valid]-west,y[valid]-south,heights.data[valid]))
        uv=np.column_stack(((x[valid]-west)/(east-west),(y[valid]-south)/(north-south)))
        # North-up raster rows decrease in northing. Counterclockwise faces point upwards.
        ids4=np.stack((ids[:-1,:-1],ids[1:,:-1],ids[1:,1:],ids[:-1,1:]),axis=-1).reshape(-1,4)
        quads=ids4[(ids4>=0).all(axis=1)]
        assert len(quads)>0 and np.isfinite(vertices).all() and (uv>=0).all() and (uv<=1).all()
        np.savez_compressed(output/'context_mesh.npz',xyz_local_m=vertices,quad_indices=quads,uv=uv)
        meta={'crs':'EPSG:32632','origin_easting_northing_m':[west,south],
              'source_pixel_m':100,'mesh_spacing_m':stride*100,'up':'Z','height_scale':1,
              'vertices':len(vertices),'quads':len(quads),'display':'coarse regional context, not a local survey',
              'texture_extent_m':[west,south,east,north],'missing_policy':'omit samples and incomplete faces',
              'water_mesh':'xy_m contains absolute projected coordinates; triangles refer to native polygon vertices; no water heights assigned'}
        (output/'context_mesh.json').write_text(json.dumps(meta,indent=2)+'\n')
