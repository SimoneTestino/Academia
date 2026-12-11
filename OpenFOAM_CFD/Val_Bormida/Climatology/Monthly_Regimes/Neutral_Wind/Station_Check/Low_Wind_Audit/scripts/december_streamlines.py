"""Pack RK2 streamlines from the two native Mazzucca OpenFOAM solutions."""
import argparse
import base64
import hashlib
import json
from pathlib import Path
import struct
import sys

import numpy as np
from pyproj import Transformer


def pack(runs, report, solver, integration):
    sys.path.insert(0, str(solver.resolve()))
    sys.path.insert(0, str(integration.resolve()))
    from analyse import field
    from streamlines import integrate

    records = json.loads(report.read_bytes())
    cases = {}
    transform = Transformer.from_crs(4326, 32632, always_xy=True)
    for row in records['rows']:
        key = row['day']
        case_dir = runs / f'{key}-mazzucca'
        cfg, centres, velocity, ground, qa = field(case_dir)
        expected = row['mazzucca_diagnostics']['U_sha256']
        digest = hashlib.sha256((case_dir / '1300/U').read_bytes()).hexdigest()
        if (qa['U_sha256'] != expected or digest != expected or cfg['grid'] != [60,60,13] or
            cfg['bounds_m'] != [425000,4906000,455000,4936000] or cfg['cell_m'] != 500 or
            cfg['forcing']['station'] != '1043' or cfg['forcing']['utc'] != row['interval_start_utc'] or
            cfg['lid_absolute_m'] != 2400 or qa['end_iteration'] != 1300):
            raise ValueError(f'Native field, time or domain mismatch for {case_dir}')
        paths = integrate(centres, velocity, ground)
        raw, lengths = bytearray(), []
        for line in paths:
            points = np.asarray(line['points'], dtype=float)
            if (not np.isfinite(points).all() or len(points)<2 or
                    (points[:,:2]<0).any() or (points[:,:2]>30000).any() or
                    (points[:,2]>2400).any() or (points[:,3]<0).any()):
                raise ValueError(f'Invalid path in {key}-mazzucca')
            for x,y,z,speed in points:
                raw.extend(struct.pack('<HHhH',round(x),round(y),round(z),round(1000*speed)))
            lengths.append(len(points))
        if not lengths or len(lengths)>44:
            raise ValueError(f'Invalid number of accepted paths in {key}-mazzucca')
        cases[key] = dict(time=row['interval_start_utc'], observed=row['observed'], inlet=row['mazzucca_raw'],
            model=row['mazzucca_CFD'], pressure_residual=qa['final_initial_residual']['p'],
            net_flux_relative=qa['net_flux_relative'], velocity_sha256=expected, counts=lengths,
            vertices=base64.b64encode(raw).decode('ascii'))
    if set(cases) != {'5','8'}:
        raise ValueError('Both December times are required')
    stations=[]
    for name,lon,lat in [('Dego–Girini',8.33939,44.45176),('Mazzucca',8.28381,44.38325)]:
        e,n=transform.transform(lon,lat)
        x,y=e-425000,n-4906000
        # A map marker sits on the model topography. Its Z is not a measured mast height.
        i,j=int(x//500),int(y//500)
        u,v=(x/500-i),(y/500-j)
        z=(1-v)*((1-u)*ground[j,i]+u*ground[j,i+1])+v*((1-u)*ground[j+1,i]+u*ground[j+1,i+1])
        stations.append(dict(name=name,point=[round(x,1),round(y,1),round(float(z),1)]))
    return dict(schema=1,crs='EPSG:32632',bounds_m=[425000,4906000,455000,4936000],cell_m=500,
                grid=[60,60,13],lid_absolute_m=2400,terrain_filter_sigma_m=100,seeds=44,
                description='3D RK2 streamlines of native U, 10 s step in either direction, stored every fourth step. Each <HHhH vertex stores local E and N in m, elevation in m, and 3D speed in mm/s. Station markers use model-ground heights.',cases=cases,stations=stations)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ('runs','report','solver','integration','output'):
        cli.add_argument(key,type=Path)
    args = cli.parse_args()
    result=pack(args.runs,args.report,args.solver,args.integration)
    args.output.write_text(json.dumps(result,ensure_ascii=False,separators=(',',':'),allow_nan=False)+'\n')
    print([(k,len(v['counts']),sum(v['counts'])) for k,v in result['cases'].items()])
