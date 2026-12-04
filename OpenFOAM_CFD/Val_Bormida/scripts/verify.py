"""Offline baseline and provider checks. A numerical run remains a separate operation."""
import hashlib
import json
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory
import numpy as np
from independent import main as independent_comparison
from solve import heights
from sources import catalogue
from weather import ROOT, weather

def main():
    manifest=json.loads((ROOT/'data/manifest.json').read_bytes())['inputs']
    for name,source in manifest.items():
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==source['sha256'],name
    obs=weather()
    assert obs['observations']==720 and obs['hours_below_0p5']==85
    assert (obs['sectors']['NW']['n'],obs['sectors']['SE']['n'])==(393,50)
    assert (obs['sectors']['NW']['speed_median'],obs['sectors']['SE']['speed_median'])==(1.7,1.8)
    z,meta=heights(60,False)
    assert z.shape==(61,61) and np.isfinite(z).all() and meta['missing_100m_cells_in_halo']==65
    with TemporaryDirectory() as temp_dir:
        dbfile=Path(temp_dir)/'wind.sqlite'
        catalogue(dbfile)
        with sqlite3.connect(dbfile) as db:
            assert db.execute('SELECT COUNT(*) FROM wind').fetchone()==(957,)
            assert db.execute("SELECT calm_without_bearing FROM station_coverage WHERE code='325'").fetchone()==(13,)
    independent_comparison(ROOT/"data/processed_data/Baseline/wind-checks.json")
    current=json.loads((ROOT/'derived/independent.json').read_bytes())
    original=json.loads((ROOT/'data/processed_data/Baseline/independent.json').read_bytes())
    for new,ref in zip(current['stations'],original['stations'],strict=True):
        assert new['station']==ref['station'] and new['comparison']==ref['comparison']
    vectors=json.loads((ROOT/'data/processed_data/Baseline/wind-vectors.json').read_bytes())
    for case in vectors['scenarios']:
        assert [len(layer['vectors']) for layer in case['levels']]==[225,225,225]
        assert case['qa']['grid']==[60,60,13] and case['qa']['checkMesh']
    print('Input hashes, 957 observations, 13 calms, DTM, two conditional clock alignments and 1,350 vectors verified.')

if __name__=='__main__':main()
