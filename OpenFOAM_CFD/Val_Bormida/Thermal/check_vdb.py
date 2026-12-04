"""Read back every 3D sample and validate field values, placement and time ordering."""
from pathlib import Path
import hashlib,json
import openvdb as vdb
import numpy as np
from volume import field
import argparse
cli=argparse.ArgumentParser(description=__doc__)
cli.add_argument('--root',type=Path,default=Path(__file__).resolve().parent)
here=cli.parse_args().root
case=here/'runs/cavity64'
step=10/64;count=64*64*32
c=field(case/'0/C',count,3);indices=np.rint(c/step-.5).astype(int);ix,iy,iz=indices.T
checks=[]
for i in range(1,21):
    file=here/'volume'/f'thermal_{i:04d}.vdb'
    fields=vdb.readAll(str(file))[0]
    grids={g.name:g for g in fields}
    assert set(grids)=={'density','delta_T_K'}
    expected=field(case/str(2*i)/'T',count,1)-300.
    for name,scale in [('delta_T_K',1),('density',12)]:
        g=grids[name];arr=np.zeros((64,64,32),dtype=np.float32);g.copyToArray(arr)
        origin=np.asarray(g.transform.indexToWorld((0,0,0)))
        assert np.allclose(origin,[step/2]*3,atol=1e-8)
        error=float(abs(arr[ix,63-iz,iy]*scale-expected).max())
        if error>2e-6:raise ValueError((i,name,error))
        checks.append(dict(frame=i,seconds=2*i,grid=name,max_abs_error_K=error,active_voxels=g.activeVoxelCount()))
    checks[-1]['sha256']=hashlib.sha256(file.read_bytes()).hexdigest()
(here/'checks').mkdir(exist_ok=True)
(here/'checks/vdb-roundtrip.json').write_text(json.dumps(checks,indent=2)+'\n')
print(f'Verified {len(checks)*count:,} cell-grid values across {len(checks)//2} frames; maximum error {max(q["max_abs_error_K"] for q in checks):.3g} K')
