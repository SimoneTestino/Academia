"""Audit native finite-volume fields against fully integrated theoretical cell averages."""
from pathlib import Path
import gzip
import json
import hashlib
import re
import sys
import numpy as np
from skimage.measure import marching_cubes
from solve import exact, GRIDS, U, YMAX, ZMAX

HERE=Path(__file__).resolve().parent
DISTANCES=(1,5,20,30,50)
def field(path,shape):
    with (gzip.open(path,'rt') if path.suffix=='.gz' else path.open()) as handle:
        raw=handle.read()
    found=re.search(r'internalField\s+nonuniform\s+List<scalar>\s+(\d+)\s*\(([^()]*)\)',raw,re.S)
    values=np.fromstring(found[2],sep=' ')
    if len(values)!=int(found[1]) or len(values)!=np.prod(shape):raise ValueError(path)
    return values.reshape(shape)
def extract(solutions):
    report={'equation':'U dS/dx = K(d2S/dy2+d2S/dz2)','quantity':'S=UC/Q [m^-2], section integral unity','grids':{},'sections_km':DISTANCES}
    for key,(dy,dz,_) in GRIDS.items():
        case=solutions/key
        if not (case/'log.laplacianFoam').read_text().rstrip().endswith('End'):raise ValueError(case)
        row=json.loads((case/'parameters.json').read_text());store=[]; sections={};n=int(2*YMAX/dy);nz=int(ZMAX/dz)
        errors=[]; volume=[]; vertical=[]; surface=[]
        for x in range(51):
            path=case/str(round(x*1000/U))/('T.gz' if x else 'T')
            a=field(path,(nz,n))
            ref=exact(dy,dz,1000*x)
            assert np.isfinite(a).all() and a.min()>-1e-12
            mass=a.sum()*dy*dz
            l1=float(np.abs(a-ref).sum()*dy*dz)
            errors.append((abs(mass-1),l1))
            if x in DISTANCES:
                sections[x]=dict(section_integral=float(mass),relative_L1=l1,near_ground_axis_m_minus2=float(a[0,n//2-1:n//2+1].mean()),sha256=hashlib.sha256(path.read_bytes()).hexdigest())
            if key=='fine':
                volume.append(a.reshape(nz//4,4,n//4,4).mean(axis=(1,3)).astype('float32'))
                vertical.append(a[:,n//2-1:n//2+1].mean(axis=1).astype('float32'))
                surface.append(a[0,:].astype('float32'))
        abs_mass,err=np.max(errors,axis=0)
        row.update(cross_sections=sections,max_abs_mass_error=float(abs_mass),max_L1_over_51_planes=float(err))
        report['grids'][key]=row
        assert abs_mass<2e-6
    for x in DISTANCES:
        e=[report['grids'][key]['cross_sections'][x]['relative_L1'] for key in GRIDS]
        assert e[0]>e[1]>e[2] and e[2]<.008,(x,e)
    v=np.asarray(volume)
    np.savez_compressed(HERE/'review-fields.npz',volume=v,vertical=np.asarray(vertical),ground=np.asarray(surface))
    return report,v
def surfaces(a):
    # Half-volume ghost cells hold mirror values at z=0. Outer array axes are x,z,y.
    # Display coordinates in kilometres preserve the native extent and symmetry.
    out=[]
    for level in [1e-7,1e-6,1e-5]:
        with_ground=np.concatenate((a[:,:1,:],a),axis=1)
        p,triangles,_,_=marching_cubes(with_ground,level,spacing=(1,.02,.04),allow_degenerate=False)
        vertices=np.column_stack((p[:,0],p[:,2]-YMAX/1000+.02,np.maximum(0,p[:,1]-.01)))
        out.append(dict(level=level,vertices=np.rint(vertices*1000).astype('int32').tolist(),triangles=triangles.tolist()))
    return out
if __name__=='__main__':
    report,a=extract(Path(sys.argv[1]))
    report['view']={'shape_x_z_y':list(a.shape),'grid_m':[1000,20,40],'method':'Cell-average 4 x 4 blocks of the fine native plane; 51 stored sections. Linear drawing between saved sections. The transport solver advanced 25 m per integration step.'}
    (HERE/'verification.json').write_text(json.dumps(report,indent=2)+'\n')
    with gzip.GzipFile(filename=str(HERE/'surfaces.json.gz'),mode='wb',mtime=0) as f:f.write(json.dumps(surfaces(a),separators=(',',':')).encode())
    print([(key,r['max_L1_over_51_planes'],r['max_abs_mass_error']) for key,r in report['grids'].items()])
