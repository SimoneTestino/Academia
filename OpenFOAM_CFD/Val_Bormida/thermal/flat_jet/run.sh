#!/bin/bash
set -e
: "${FOAM_BASHRC:?Set the OpenCFD v2512 environment path}"
source "$FOAM_BASHRC" >/dev/null
set -euo pipefail
test "$WM_PROJECT_VERSION" = v2512
here=$(cd "$(dirname "$0")" && pwd)
case_dir=$1; cell_size=$2; coupling=$3; lid_m=${4:-6}
if [ "$#" -ge 4 ]; then shift 4; else shift 3; fi
python3 "$here/case.py" "$case_dir" "$cell_size" "$coupling" "$WM_PROJECT_DIR" --lid-m "$lid_m" "$@"
cd "$case_dir"
blockMesh > log.blockMesh 2>&1
checkMesh > log.checkMesh 2>&1
buoyantBoussinesqPimpleFoam 2>&1 | gzip -c > log.solve.gz
postProcess -func writeCellCentres -time 0 > log.centres 2>&1
