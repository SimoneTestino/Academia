"""Audit OpenFOAM v2512 air-jet fields and export full 3D temperature anomalies for Blender."""
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys

import numpy as np
import openvdb as vdb

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent))
from volume import field, field_text


def boundary_flux(time_dir, case):
    mesh_boundary = (case / 'constant/polyMesh/boundary').read_text()
    boundary = field_text(time_dir / 'phi').split('boundaryField', 1)[1]
    result = {}
    for patch, body in re.findall(r'(\w+)\s*\{([^{}]+)\}', boundary):
        count = int(re.search(r'\b' + patch + r'\s*\{[^}]*nFaces\s+(\d+)', mesh_boundary)[1])
        values = re.search(r'\bvalue\s+nonuniform List<scalar>\s+(\d+)\s*\(([^()]*)\)', body)
        if values:
            flux = np.fromstring(values[2], sep=' ')
            assert int(values[1]) == count == len(flux)
            result[patch] = float(flux.sum())
        else:
            result[patch] = count * float(re.search(r'\bvalue\s+uniform\s+(\S+);', body)[1])
    assert len(result) == 7 and abs(result['mouth'] + .54) < 1e-8
    return result


def process(case_name, step, write_vdb, lid_m=6.):
    case = ROOT / 'cases' / case_name
    compressed = case / 'log.solve.gz'
    log = gzip.decompress(compressed.read_bytes()).decode() if compressed.exists() else (case / 'log.solve').read_text()
    check = (case / 'log.checkMesh').read_text()
    centre_log = (case / 'log.centres').read_text()
    final_time = (case / '30/uniform/time').read_text()
    if not centre_log.rstrip().endswith('End') or not re.search(r'\bvalue\s+30;',final_time) or 'Mesh OK.' not in check or (log and not log.rstrip().endswith('End')):
        raise RuntimeError(f'Incomplete solver or mesh check in {case}')
    n = int(re.search(r'^\s*cells:\s+(\d+)', check, re.M)[1])
    centers = field(case / '0/C', n, 3)
    start = np.array([0., -3., 0.])
    shape = np.rint(np.array([18., 6., lid_m]) / step).astype(int)
    ijk = np.rint((centers - start) / step - .5).astype(int)
    addr = tuple(ijk.T)
    linear = np.ravel_multi_index(addr, shape)
    assert len(np.unique(linear)) == n
    assert np.allclose(start + (ijk + .5) * step, centers, atol=1e-6, rtol=0)
    transform = vdb.createLinearTransform(step)
    transform.postTranslate(tuple(start + step / 2))
    dest = ROOT / 'vdb' / case_name.removeprefix('fine-')
    if write_vdb:
        dest.mkdir(exist_ok=True, parents=True)
    records = []
    for frame, sec in enumerate(range(3, 31, 3), 1):
        instant = case / str(sec)
        temp = field(instant / 'T', n, 1)
        velocity = field(instant / 'U', n, 3)
        if temp.min() < 299.999 or temp.max() > 312.001:
            raise ValueError(f'Thermal bounds at {case_name} {sec}: {temp.min()}, {temp.max()}')
        excess = np.clip(temp - 300., 0, None)
        sections = []
        for x in (7.5, 10.5, 13.5, 16.5):
            # Average both cell planes bracketing the reported x for symmetric sampling.
            block = abs(centers[:, 0] - x) <= step * .501
            heights = centers[block, 2]
            signal = excess[block]
            strength = signal.sum()
            sections.append(dict(x_m=x, mean_z_weighted_by_deltaT_m=float(np.average(heights, weights=signal)) if strength > 1e-7 else None,
                                 max_deltaT_K=float(signal.max()), heat_fraction_above_5_4m=float(signal[heights > 5.4].sum()/strength) if strength > 1e-7 else None))
        flux = boundary_flux(instant, case)
        residual = sum(flux.values())
        if abs(residual) > 1e-4 * abs(flux['mouth']):
            raise ValueError(f'Boundary mass balance {case_name} {sec}: {flux}')
        records.append(dict(time_s=sec, min_T_K=float(temp.min()), max_T_K=float(temp.max()),
                            peak_speed_m_s=float(np.linalg.norm(velocity, axis=1).max()),
                            peak_vertical_velocity_m_s=float(velocity[:, 2].max()),
                            integrated_excess_K_m3=float(excess.sum() * step**3), boundary_phi_m3_s=flux,
                            net_phi_m3_s=residual, sections=sections))
        if write_vdb:
            data = np.zeros(shape, dtype=np.float32)
            data[addr] = excess.astype('float32')
            grids = []
            for name, a in [('delta_T_K', data), ('density', data / 12.)]:
                grid = vdb.FloatGrid()
                grid.name = name
                grid.gridClass = vdb.GridClass.FOG_VOLUME
                grid.transform = transform
                grid.copyFromArray(np.ascontiguousarray(a))
                grids.append(grid)
            destfile = dest / f'jet_{frame:04d}.vdb'
            vdb.write(str(destfile), grids=grids)
            for name, target in [('delta_T_K', data), ('density', data / 12.)]:
                reread = vdb.read(str(destfile), name)
                check_grid = np.empty_like(target)
                reread.copyToArray(check_grid)
                assert np.array_equal(check_grid, target)
                assert np.allclose(reread.transform.indexToWorld((0,0,0)), start + step / 2)
    courant = [float(v) for v in re.findall(r'Courant Number mean:\s*\S+ max:\s*([\d.eE+\-]+)', log)]
    return dict(name=case_name, cells=n, cell_m=step, lid_m=lid_m, max_Courant=max(courant,default=None),
                solver_sha256=hashlib.sha256(log.encode()).hexdigest() if log else None,
                final_T_sha256=hashlib.sha256((case/'30/T').read_bytes()).hexdigest(), series=records)


if __name__ == '__main__':
    cases = [process('coarse-active', .3, False), process('fine-active', .15, True), process('fine-passive', .15, True),
             process('coarse-tall', .3, False, 12.)]
    report = dict(solver='OpenCFD OpenFOAM v2512 buoyantBoussinesqPimpleFoam', domain_m=[18, 6, 6],
                  inlet_m_s=.7, jet_m_s=1.5, ambient_K=300, mouth_K=312, deltat_K=12,
                  times_s=list(range(3, 31, 3)), cases=cases)
    (ROOT / 'checks.json').write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
    for c in cases:
        print(c['name'], c['cells'], c['max_Courant'], c['series'][-1]['sections'])
