"""Independent comparison of the annual CSV against the supplier's GeoPackage."""
import csv
import json
import sqlite3
import sys
import hashlib
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile
from shutil import copyfileobj

inputs, output = map(Path, sys.argv[1:3])
with TemporaryDirectory() as work, ZipFile(inputs/'rqa.zip') as archive:
    gpkg=Path(work)/'regional.gpkg'
    with archive.open('rqa.gpkg') as src, gpkg.open('wb') as dst:
        copyfileobj(src,dst)
    with sqlite3.connect(gpkg) as db:
        records=list(db.execute("""select cod_ubic,descr_ubic,anno,nome_indicatore,valore_format,sigla_mis
          from rqa_indicatori_aa where substr(cod_ubic,1,3) in ('S15','S18','S23','S26')
          and anno between 2017 and 2025"""))
export=list(csv.DictReader((output/'regional-indicators-verbatim.csv').open()))
def tup(r):
    return r['cod_ubic'],r['descr_ubic'],int(r['anno']),r['nome_indicatore'],float(r['valore_format']),r['sigla_mis'] or None
assert Counter(records)==Counter(tup(r) for r in export)
data=json.loads((output/'annual-measurements.json').read_text())
keys={(r['station'],r['year'],r['pollutant'],r['metric']):(r['value'],r['unit']) for r in data['rows']}
assert len(keys)==len(data['rows'])
assert all(y!=2026 for s,y,p,m in keys)
reference={'Bragno':2.4,'Mazzucca':1.4,'Villa Sanguinetti':0.8,'Carcare–Cornareto':0.3}
for site, val in reference.items():
    assert keys[(site,2025,'BaP','annual_mean')]==(val,'ng/m³')
assert ('Carcare',2025,'BaP','annual_mean') not in keys
assert ('Villa Sanguinetti',2020,'BaP','annual_mean') not in keys
assert all(r['unit']=='µg/m³' for r in data['rows'] if r['pollutant']=='C6H6')
assert len(data['conflicting_numeric_cells'])==3
print(f'{len(records)} provider records agree across GeoPackage and CSV; {len(keys)} nonduplicated harmonised values.')
