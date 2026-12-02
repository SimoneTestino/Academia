#!/bin/bash
# Thermal visualisation test using the installed OpenCFD v2512 tutorial.
set -e
: "${FOAM_BASHRC:?Set FOAM_BASHRC to the OpenFOAM v2512 etc/bashrc}"
case_root=${1:?Pass a new case directory}
resolution=${2:-48}
source "$FOAM_BASHRC" >/dev/null
set -eu
test "$WM_PROJECT_VERSION" = v2512
case "$resolution" in 32|48|64) ;; *) exit 2 ;; esac
mkdir -p "$(dirname "$case_root")"
mkdir "$case_root"
case_root=$(cd "$case_root" && pwd)
tutorial="$FOAM_TUTORIALS/heatTransfer/buoyantBoussinesqPimpleFoam/hotRoom"
cp -R "$tutorial/0.orig" "$case_root/0"
cp -R "$tutorial/constant" "$tutorial/system" "$case_root/"
cd "$case_root"
python3 - "$resolution" <<'PY'
from pathlib import Path
import re,sys
def edit(path,pattern,replacement):
    p=Path(path);s,n=re.subn(pattern,replacement,p.read_text(),count=1)
    if n!=1: raise ValueError(pattern)
    p.write_text(s)
n=int(sys.argv[1])
edit('system/blockMeshDict',r'\(20 10 20\)',f'({n} {n//2} {n})')
# Same 2.5 × 2.5 m heated patch on all grids. Physical faces aligned on each.
edit('system/setFieldsDict',r'box \(4.5 -1000 4.5\) \(5.5 1e-5 5.5\)', 'box (3.75 -1000 3.75) (6.25 1e-5 6.25)')
edit('system/setFieldsDict',r'volScalarFieldValue T 600', 'volScalarFieldValue T 312')
for key,v in dict(endTime='40',deltaT='0.1',writeControl='adjustableRunTime',writeInterval='2',adjustTimeStep='yes',maxCo='0.4').items():
    edit('system/controlDict',rf'(?m)^({key}\s+)[^;]+;',rf'\g<1>{v};')
with Path('system/controlDict').open('a') as f:f.write('\nmaxDeltaT 0.30;\n')
PY
blockMesh > log.blockMesh 2>&1
checkMesh > log.checkMesh 2>&1
setFields > log.setFields 2>&1
buoyantBoussinesqPimpleFoam > log.solve 2>&1
postProcess -func writeCellCentres -time 0 > log.centres 2>&1
