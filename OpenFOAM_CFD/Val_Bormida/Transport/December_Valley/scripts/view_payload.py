"""Export the four central scalar fields for the technical handbook's terrain and vertical views."""
import argparse
import base64
import hashlib
import json
from pathlib import Path
import re

import numpy as np

from diagnostics import field, native_centres

NX, NY, NZ = 60, 60, 13
N = NX * NY * NZ
BOUNDS = [425000, 4906000, 455000, 4936000]


def pack(values):
    return base64.b64encode(np.asarray(values, dtype='<f4').tobytes()).decode('ascii')


def points(path):
    match = re.search(r'\n52094\s*\(\s*((?:\([^()]+\)\s*)+)\)\s*', path.read_text())
    if not match:
        raise ValueError(f'Expected native terrain-following mesh in {path}')
    coords = np.fromstring(match[1].replace('(', ' ').replace(')', ' '), sep=' ').reshape(-1, 3)
    ix, iy = np.rint(coords[:, :2] / 500).astype(int).T
    ids = np.lexsort((coords[:, 2], ix, iy)).reshape(NY + 1, NX + 1, NZ + 1)
    if not (np.all(ix[ids] == np.arange(NX + 1)[None, :, None]) and
            np.all(iy[ids] == np.arange(NY + 1)[:, None, None])):
        raise ValueError('Mesh vertices do not tile the horizontal plane')
    elevations = coords[ids, 2]
    if np.min(np.diff(elevations, axis=2)) <= 0:
        raise ValueError('Inverted layer in transport mesh')
    return elevations


def view(root):
    cases = {}
    transfer_file = root / 'results/stack-transfer.json'
    transfer = json.loads(transfer_file.read_bytes())['records'][-1]
    receptors = json.loads((root / 'results/receptors.json').read_bytes())
    if receptors['horizontal_m'] != 500 or receptors['layer_agl_m'] != [0,20]:
        raise ValueError('Station sampling geometry mismatch')
    shells = json.loads((root / 'results/plume-mesh.json').read_bytes())
    geometry = None
    hmax = vmax = 0.
    for day in [5, 8]:
        for site in ['ferrania', 'cengio']:
            key = f'{day}-{site}'
            solved = key + '-thermal'
            run = root / 'runs' / solved
            meta = json.loads((run / 'input.json').read_bytes())
            qa = json.loads((root / 'results' / (solved + '.json')).read_bytes())
            if qa['bounds_m'] != BOUNDS or qa['site'] != site or qa['columns_info']['units'] != 's/m²':
                raise ValueError(f'Metadata mismatch in {key}')
            final = qa['snapshots'][-1]
            path = run / str(int(final['time_label'])) / 'T'
            if hashlib.sha256(path.read_bytes()).hexdigest() != final['field_sha256']:
                raise ValueError(f'Final solution hash mismatch in {key}')
            values = field(path.read_text(), 'internalField', N)
            centres = native_centres(run / '0/C', N)
            ix, iy = np.floor(centres[:, :2] / 500).astype(int).T
            order = np.lexsort((centres[:, 2], ix, iy)).reshape(NY, NX, NZ)
            if not (np.all(ix[order] == np.arange(NX)[None, :, None]) and
                    np.all(iy[order] == np.arange(NY)[:, None, None])):
                raise ValueError('Cell addressing mismatch')
            if geometry is None:
                geometry = points(run / 'constant/polyMesh/points')
                points_digest = hashlib.sha256((run / 'constant/polyMesh/points').read_bytes()).hexdigest()
            elif hashlib.sha256((run / 'constant/polyMesh/points').read_bytes()).hexdigest() != points_digest:
                raise ValueError('Geometry differs between cases')
            volumes = field((run / '0/V').read_text(), 'internalField', N)
            column = np.asarray(qa['columns']).reshape(NY, NX)
            if not np.allclose((values * volumes)[order].sum(axis=2) / 250000, column,
                               rtol=6e-10, atol=1e-35):
                raise ValueError('Column display differs from native volume integral')
            if qa.get('radial_origin') != 'reference stack position in all variants':
                raise ValueError(f'Radial distance origin differs from the stack in {key}')
            local = np.asarray(meta['source_xy_m']) - BOUNDS[:2]
            heat = meta['heat_transfer']
            if (heat['reference_sha256'] != hashlib.sha256(transfer_file.read_bytes()).hexdigest()
                    or abs(heat['reference_flux_mean_height_agl_m'] - transfer['mean_agl_m']) > 1e-8):
                raise ValueError(f'Thermal handoff mismatch in {key}')
            injection = np.asarray(meta['injection_xy_m']) - BOUNDS[:2]
            i, j = np.floor(injection/500).astype(int)
            scalar = values[order]
            # Each sampled native row is a curtain through the centres of its columns.
            # Intersect the actual sloping cell faces halfway across the row.
            cuts = {
                'ew': {'q': pack(scalar[j, :, :]), 'z': pack((geometry[j, :, :] + geometry[j+1, :, :]) / 2),
                       'offset': float(local[0]), 'cross_track_m': float((j+.5)*500-injection[1])},
                'ns': {'q': pack(scalar[:, i, :]), 'z': pack((geometry[:, i, :] + geometry[:, i+1, :]) / 2),
                       'offset': float(local[1]), 'cross_track_m': float((i+.5)*500-injection[0])},
            }
            initial = np.asarray(json.loads((root / 'results' / (key + '.json')).read_bytes())['columns'])
            change = float(np.abs(column.ravel() - initial).sum() / initial.sum())
            station_check = receptors['cases'][solved]
            if station_check['field_sha256'] != final['field_sha256']:
                raise ValueError(f'Station sampling hash mismatch in {solved}')
            for row in station_check['stations']:
                x, y = row['cell_xy']
                if not np.isclose(row['value_s_m3'], scalar[y, x, 0], rtol=2e-10, atol=1e-35):
                    raise ValueError(f'Station sampling differs at {key} {row["name"]}')
            cases[key] = {'utc': qa['interval_utc'], 'site': site, 'local': local.tolist(),
                          'injection': injection.tolist(), 'thermal_height_m': transfer['mean_agl_m'],
                          'base_column_change': change, 'columns': pack(column),
                          'slices': cuts, 'stations': station_check['stations'], 'radial': [v['fraction_of_domain_inventory'] for v in qa['radial_inventory']],
                          'shells': shells[solved], 'field_sha256': final['field_sha256']}
            hmax = max(hmax, float(column.max()))
            vmax = max(vmax, float(scalar.max()))
    return {'version': 1, 'bounds_m': BOUNDS, 'grid': [NX, NY, NZ], 'step_m': 500,
            'column_ceiling': int(np.ceil(np.log10(hmax))), 'cell_ceiling': int(np.ceil(np.log10(vmax))),
            'cases': cases, 'transfer': {'mass_flow_kg_s': transfer['plane_kg_s'], 'heights': len(transfer['height_m']),
                'plane_m': transfer['plane_m'], 'mean_height_m': transfer['mean_agl_m']}}


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('case_root', type=Path)
    cli.add_argument('output', type=Path)
    args = cli.parse_args()
    args.output.write_text(json.dumps(view(args.case_root), separators=(',', ':'), allow_nan=False) + '\n')
