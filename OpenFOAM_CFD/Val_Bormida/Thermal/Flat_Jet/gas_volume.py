"""Write native-resolution marker, speed and thermal fields for each gas experiment."""
import numpy as np
import openvdb as vdb
from explorer import CASE_LIST, HERE, field

def build():
    h=.15
    tr=vdb.createLinearTransform(h)
    tr.postTranslate((.5*h,-3+.5*h,.5*h))
    for name,_,_ in CASE_LIST:
        case=HERE/'gas-cases'/name
        dest=HERE/'gas-vdb'/name
        dest.mkdir(exist_ok=True,parents=True)
        n=191808
        addr=tuple(np.rint((field(case/'0/C',n,3)-[0,-3,0])/h-.5).astype(int).T)
        for j,t in enumerate(range(3,31,3),1):
            p=case/str(t)
            scalar=field(p/'marker',n,1)
            temp=field(p/'T',n,1)
            speed=np.linalg.norm(field(p/'U',n,3),axis=1)
            f=dest/f'jet_{j:04d}.vdb'
            grids=[]
            for key,vals in [('marker',scalar),('thermal_fraction',(temp-300.)/12.),('air_speed_m_s',speed)]:
                dense=np.zeros((120,40,40),np.float32)
                dense[addr]=vals
                g=vdb.FloatGrid();g.name=key;g.transform=tr;g.gridClass=vdb.GridClass.FOG_VOLUME
                g.copyFromArray(dense);grids.append(g)
            # Blender's solid viewport expects this grid. Exact alias of the tracer.
            viewgrid=grids[0].deepCopy();viewgrid.name='density';grids.append(viewgrid)
            vdb.write(str(f),grids=grids)
            for reference,g in zip([scalar,(temp-300.)/12.,speed,scalar],grids):
                buf=np.empty_like(dense)
                vdb.read(str(f),g.name).copyToArray(buf)
                assert np.array_equal(buf[addr],reference.astype(np.float32))
        print(name,flush=True)
if __name__=='__main__':build()
