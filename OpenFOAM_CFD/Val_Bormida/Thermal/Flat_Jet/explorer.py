"""Export audited OpenFOAM cell averages for the interactive gas and heat study."""
from pathlib import Path
import base64
import gzip
import hashlib
import json
import re
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from volume import field
from export import boundary_flux

CASE_LIST=[('W04-T312',.4,312),('W07-T312',.7,312),('W12-T312',1.2,312),('W07-T300',.7,300)]
NATIVE_SHAPE=(40,40,120)
BLOCK_SHAPE=(20,2,20,2,60,2)
FIELDS={'temperature':{'unit':'K','min':300,'max':312},'tracer':{'unit':'c/c0','min':0,'max':1},
        'speed':{'unit':'m/s','min':0,'max':2.5}}
TIMES=(6,15,30)

def downsample(v,z,y,x,counts,spec):
    grid=np.zeros(NATIVE_SHAPE)
    grid[z,y,x]=v
    total=grid.reshape(BLOCK_SHAPE).sum(axis=(1,3,5))
    valid=counts>0
    values=total[valid]/counts[valid]
    if values.min()<spec['min']-1e-5 or values.max()>spec['max']+1e-5:
        raise ValueError(f'Field exceeds common range: {values.min()}, {values.max()}, {spec}')
    quant=np.full(counts.shape,255,'uint8')
    span=spec['max']-spec['min']
    quant[valid]=np.rint((np.clip(values,spec['min'],spec['max'])-spec['min'])*254/span).astype('uint8')
    # Read the payload with the exact transform used by the viewer.
    encoded=base64.b64encode(quant.tobytes()).decode()
    decoded=np.frombuffer(base64.b64decode(encoded),dtype='uint8').reshape(counts.shape)
    error=np.abs(values-(spec['min']+decoded[valid].astype(float)*span/254.)).max()
    assert error <= span/508.+1e-12
    return encoded,float(error)

def read_case(name,wind,source_K):
    case=HERE/'gas-cases'/name
    marker=(case/'log.checkMesh').read_text()
    log=gzip.decompress((case/'log.solve.gz').read_bytes()).decode()
    assert 'Mesh OK.' in marker and log.rstrip().endswith('End')
    assert re.search(r'Solving for marker',log), 'Passive scalar solver did not run'
    n=int(re.search(r'^\s*cells:\s+(\d+)',marker,re.M)[1]); assert n==191808
    pts=field(case/'0/C',n,3)
    x,y,z=np.rint((pts-[0,-3,0])/.15-.5).astype(int).T
    mask=np.zeros(NATIVE_SHAPE,dtype='uint8')
    mask[z,y,x]=1
    counts=mask.reshape(BLOCK_SHAPE).sum(axis=(1,3,5))
    assert mask.sum()==n and np.all(np.isin(counts,[0,8]))
    frames=[];qa=[]
    for t in range(3,31,3):
        instant=case/str(t)
        temp=field(instant/'T',n,1)
        tracer=field(instant/'marker',n,1)
        velocity=field(instant/'U',n,3)
        speed=np.linalg.norm(velocity,axis=1)
        assert temp.min()>=299.9999 and temp.max()<=source_K+.0001
        assert tracer.min()>=-1e-7 and tracer.max()<=1.0000001 and tracer.sum()>0
        flux=boundary_flux(instant,case)
        assert abs(sum(flux.values()))<1e-4*.54
        record=dict(t_s=t,min_T_K=float(temp.min()),max_T_K=float(temp.max()),
                    min_c=float(tracer.min()),max_c=float(tracer.max()),max_speed=float(speed.max()),
                    tracer_volume_integral_m3=float(tracer.sum()*.15**3),net_phi_m3_s=float(sum(flux.values())))
        if t in TIMES:
            product={'t_s':t}
            for key,vals in [('temperature',temp),('tracer',tracer),('speed',speed)]:
                product[key],err=downsample(vals,z,y,x,counts,FIELDS[key])
                record[key+'_max_quant_error']=err
            frames.append(product)
        qa.append(record)
    courant=[float(v) for v in re.findall(r'Courant Number mean:\s*\S+ max:\s*([\d.eE+\-]+)',log)]
    return dict(id=name,wind_m_s=wind,source_temperature_K=source_K,beta_mode='active',
                source_density_kg_m3=101325/(287.05*source_K),frames=frames),dict(id=name,cells=n,
                max_Courant=max(courant),frames=qa,final_scalar_sha256=hashlib.sha256((case/'30/marker').read_bytes()).hexdigest())

def main():
    cases=[];reports=[]
    for name,wind,T in CASE_LIST:
        c,r=read_case(name,wind,T);cases.append(c);reports.append(r)
    isothermal=reports[-1]['frames'][-1]
    assert isothermal['max_T_K']-isothermal['min_T_K']<1e-4 and isothermal['max_c']>.5
    scale=.3
    axes={k:np.round(start+(np.arange(n)+.5)*scale,3).tolist() for k,start,n in [('x_m',0,60),('y_m',-3,20),('z_m',0,20)]}
    payload=dict(schema=1,axes=axes,fields=FIELDS,cases=cases,wind_speeds_m_s=[.4,.7,1.2],
                 source=dict(solver='OpenFOAM v2512 buoyantBoussinesqPimpleFoam + scalarTransport',domain_m=[18,6,6],
                      duct_bounds_m=[[4.8,-.3,0],[5.4,.3,1.8]],mouth_xy_m=[5.1,0],mouth_area_m2=.36,
                      exit_speed_m_s=1.5,volume_flow_m3_s=.54,ambient_temperature_K=300,reference_pressure_Pa=101325,
                      mol_Schmidt=1.,turb_Schmidt=.7,scalar_model='Independent passive, non-reactive, dilute gas marker C/C0',
                      native_cell_m=.15,web_cell_m=.3,order='zyx',solver_times_s=TIMES))
    web=HERE/'assets';web.mkdir(exist_ok=True)
    dest=web/'explorer.json'
    tmp=dest.with_suffix('.tmp');tmp.write_text(json.dumps(payload,separators=(',',':'),allow_nan=False)+'\n');tmp.replace(dest)
    (web/'audit.json').write_text(json.dumps({'cases':reports,'explorer_sha256':hashlib.sha256(dest.read_bytes()).hexdigest()},indent=2)+'\n')
    print(dest, dest.stat().st_size, [(r['id'],r['max_Courant']) for r in reports])
if __name__=='__main__':main()
