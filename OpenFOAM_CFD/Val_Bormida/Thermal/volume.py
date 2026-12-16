"""Convert physically solved cell temperatures to a sparse OpenVDB sequence for Blender."""
import argparse
import gzip
import hashlib
import json
import re
from pathlib import Path
import numpy as np

def field_text(path):
    """Read the OpenFOAM plain or gzip representation of a solver field."""
    plain=Path(path)
    if plain.exists():
        return plain.read_text()
    with gzip.open(plain.with_name(plain.name+'.gz'),'rt',encoding='utf-8') as stream:
        return stream.read()


def field(path,n,components):
    text=field_text(path)
    m=re.search(r'internalField\s+nonuniform\s+List<\w+>\s+(\d+)\s*\(\s*([\s\S]*?)\n\)\s*;',text)
    if not m or int(m.group(1))!=n: raise ValueError(f'Unsupported field {path.name}')
    v=np.fromstring(m.group(2).replace('(',' ').replace(')',' '),sep=' ').reshape(n,components)
    if not np.all(np.isfinite(v)):raise ValueError(path)
    return v[:,0] if components==1 else v

def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('case',type=Path);cli.add_argument('out',type=Path);cli.add_argument('--vdb',action='store_true')
    a=cli.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    marker=(a.case/'log.checkMesh').read_text();log=(a.case/'log.solve').read_text()
    if 'Mesh OK.' not in marker or not log.rstrip().endswith('End'):raise ValueError('Incomplete run')
    count=int(re.search(r'^\s*cells:\s+(\d+)',marker,re.M)[1]);n=round((count*2)**(1/3))
    step=10/n
    centres=field(a.case/'0/C',count,3)
    ix,iy,iz=np.rint(centres/step-.5).astype(int).T
    if len(set(zip(ix,iy,iz)))!=count:raise ValueError('Cell-centre index collision')
    if a.vdb:
        import openvdb as vdb
        tr=vdb.createLinearTransform(step);tr.postTranslate((step/2,step/2,step/2))
    stats=[]
    for frame,sec in enumerate(range(2,41,2),1):
        p=a.case/str(sec)
        t=field(p/'T',count,1);u=field(p/'U',count,3)
        excess=t-300.
        if t.min()<299.99 or t.max()>312.01:raise ValueError('Thermal bounds failed')
        w=np.maximum(0,excess)
        if w.sum()<=0:raise ValueError('No heating')
        def top(threshold):
            above=w>=threshold
            return float(centres[above,1].max()) if above.any() else None
        stats.append(dict(time_s=sec,temperature_min_K=float(t.min()),temperature_max_K=float(t.max()),
                          warm_anomaly_centroid_m=float(np.average(centres[:,1],weights=w)),top_0_1K_m=top(.1),
                          top_0_5K_m=top(.5),max_updraft_m_s=float(u[:,1].max()),min_vertical_m_s=float(u[:,1].min()),
                          volume_integral_K_m3=float(w.sum()*step**3)))
        if a.vdb:
            # Blender XYZ = Foam X, 10-Z, Y, a right-handed coordinate mapping.
            data=np.zeros((n,n,n//2),dtype=np.float32);data[ix,n-1-iz,iy]=w
            grids=[]
            for name,arr in [('delta_T_K',data),('density',data/12.)]:
                g=vdb.FloatGrid();g.name=name;g.transform=tr;g.gridClass=vdb.GridClass.FOG_VOLUME
                g.copyFromArray(np.ascontiguousarray(arr)); grids.append(g)
            vdb.write(str(a.out/f'thermal_{frame:04d}.vdb'),grids=grids)
    courant=[float(x) for x in re.findall(r'Courant Number mean:\s*\S+ max:\s*([+\-.\deE]+)',log)]
    report=dict(cells=count,grid=[n,n//2,n],cell_m=step,domain_m=[10,5,10],gravity_Foam='negative y',
                warm_patch_m2=6.25,temperature_walls_K=[300,312],Boussinesq_beta_deltaT=.036,
                max_observed_courant=max(courant),solver_sha256=hashlib.sha256(log.encode()).hexdigest(),series=stats)
    (a.out/f'checks-{n}.json').write_text(json.dumps(report,indent=2)+'\n')
    print(n,report['max_observed_courant'],stats[-1])
if __name__=='__main__':main()
