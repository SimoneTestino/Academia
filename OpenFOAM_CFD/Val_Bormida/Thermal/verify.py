"""Check the shape, temporal coverage and basic physical bounds of a thermal diagnostics file."""
import json
from pathlib import Path
import sys
root = Path(__file__).resolve().parent
paths = [Path(p) for p in sys.argv[1:]] or sorted((root/'references').glob('checks-*.json'))
if not paths:
    raise ValueError('Provide a checks file')
for path in paths:
    run = json.loads(path.read_bytes())
    nx, ny, nz = run['grid']
    assert nx in (32,48,64) and ny == nx//2 and nz == nx
    assert run['cells'] == nx*ny*nz
    assert run['domain_m'] == [10,5,10] and run['warm_patch_m2'] == 6.25
    assert run['temperature_walls_K'] == [300,312]
    assert 0 < run['max_observed_courant'] <= .4
    assert [row['time_s'] for row in run['series']] == list(range(2,41,2))
    for row in run['series']:
        assert 299.99 <= row['temperature_min_K'] <= row['temperature_max_K'] <= 312.01
        assert 0 <= row['warm_anomaly_centroid_m'] <= 5
    print(f"{path.name}: {run['cells']} cells, 20 snapshots through 40 s.")
