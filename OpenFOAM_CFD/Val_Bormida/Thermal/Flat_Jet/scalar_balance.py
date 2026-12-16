"""Estimate marker recovery from cell inventory and the measured outlet face values."""
import json,re
from pathlib import Path
import numpy as np
from explorer import CASE_LIST, HERE, field
from volume import field_text

def patch_values(time,name,patch,count):
    content=field_text(time/name).split('boundaryField',1)[1]
    part=re.search(r'\b'+patch+r'\s*\{([^{}]+)\}',content)[1]
    values=re.search(r'\bvalue\s+nonuniform List<scalar>\s+(\d+)\s*\(([^()]*)\)',part)
    if values:
        arr=np.fromstring(values[2],sep=' ')
        assert len(arr)==int(values[1])==count
        return arr
    return np.full(count,float(re.search(r'\bvalue\s+uniform\s+(\S+);',part)[1]))

def main():
    report=[]
    for name,_,_ in CASE_LIST:
        case=HERE/'gas-cases'/name
        ts=np.arange(0,31,3)
        out=[0.0]
        for t in ts[1:]:
            p=case/str(t)
            c=patch_values(p,'marker','outlet',1600)
            phi=patch_values(p,'phi','outlet',1600)
            out.append(float(np.dot(phi,c)))
        total=float(np.trapezoid(out,ts))
        stock=float(field(case/'30/marker',191808,1).sum()*.15**3)
        advected_in=.54*30
        report.append(dict(id=name,advected_in_m3=advected_in,tracer_inventory_m3=stock,
                           integrated_advective_out_m3=total,
                           unclosed_fraction=(advected_in-stock-total)/advected_in,
                           outlet_m3_s=out))
    (HERE/'assets/scalar-budget.json').write_text(json.dumps({'method':'C/C0; net outward advective marker flux from outlet faces. Trapezoidal quadrature of 3-s snapshots. Inlet molecular and turbulent diffusion and any net flux through the fixed-value mouth by diffusion are not included. This is a recovery diagnostic, not machine-precision scalar closure.','cases':report},indent=2)+'\n')
    print([(r['id'],round(r['unclosed_fraction']*100,3)) for r in report])
if __name__=='__main__':main()
