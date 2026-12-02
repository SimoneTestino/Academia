"""One vertical reference for the extended wind domain, aggregated from GLO-90."""
from pathlib import Path
import hashlib
import json
import math
import subprocess
import sys
import numpy as np
from pyproj import Transformer
import rasterio
from rasterio.transform import from_origin
from rasterio.warp import reproject, Resampling
from scipy.ndimage import gaussian_filter

HERE=Path(__file__).resolve().parent
WEST,SOUTH,EAST,NORTH=380000,4855000,501000,4985000
STEP=500
AFFINE=from_origin(WEST-STEP/2,NORTH+STEP/2,STEP,STEP)
def acquire(cache):
    cache.mkdir(parents=True,exist_ok=True)
    tf=Transformer.from_crs(32632,4326,always_xy=True)
    extent=tf.transform_bounds(WEST-2000,SOUTH-2000,EAST+2000,NORTH+2000,densify_pts=51)
    ny,nx=int((NORTH-SOUTH)/STEP)+1,int((EAST-WEST)/STEP)+1
    grid=np.full((ny,nx),-9999,dtype='float32')
    sources=[]
    for lat in range(math.floor(extent[1]),math.floor(extent[3])+1):
        for lon in range(math.floor(extent[0]),math.floor(extent[2])+1):
            tile=f'Copernicus_DSM_COG_30_N{lat:02d}_00_E{lon:03d}_00_DEM'
            url=f'https://copernicus-dem-90m.s3.amazonaws.com/{tile}/{tile}.tif'
            path=cache/(tile+'.tif')
            if not path.exists():
                tmp=path.with_suffix('.part')
                subprocess.run(['curl','-fsSL','--max-time','90','--retry','3','-o',str(tmp),url],check=True)
                tmp.replace(path)
            with rasterio.open(path) as ds:
                a=np.full_like(grid,-9999)
                reproject(rasterio.band(ds,1),a,dst_transform=AFFINE,dst_crs=32632,dst_nodata=-9999,resampling=Resampling.average)
                valid=a!=-9999
                # Tile-edge overlap has little spatial support; choose the cell-centre tile at joins.
                rows,cols=np.nonzero(valid)
                xx,yy=AFFINE*(cols+.5,rows+.5)
                llx,lly=tf.transform(xx,yy)
                own=(np.floor(llx)==lon)&(np.floor(lly)==lat)
                use=own|(grid[rows,cols]==-9999)
                grid[rows[use],cols[use]]=a[rows[use],cols[use]]
            sources.append({'url':url,'sha256':hashlib.sha256(path.read_bytes()).hexdigest()})
    if np.min(grid)<-100:raise ValueError(f'Missing source coverage in {np.sum(grid==-9999)} vertices')
    z=gaussian_filter(grid.astype(float),.8,mode='nearest')[::-1]
    np.savez_compressed(HERE/'terrain.npz',ground_m=z.astype('float32'))
    info=dict(bounds_utm32_m=[WEST,SOUTH,EAST,NORTH],step_m=STEP,grid_vertices=[nx,ny],
        input='Copernicus DEM GLO-90, DSM, EGM2008 orthometric heights',method='Reprojected mean elevation followed by Gaussian filter, sigma 400 m. Single vertical reference used throughout.',
        terrain_height_range_m=[float(z.min()),float(z.max())],sources=sources,
        terrain_sha256=hashlib.sha256((HERE/'terrain.npz').read_bytes()).hexdigest())
    (HERE/'terrain.json').write_text(json.dumps(info,indent=2)+'\n')
    print(info['grid_vertices'],info['terrain_height_range_m'])
if __name__=='__main__':acquire(Path(sys.argv[1]))
