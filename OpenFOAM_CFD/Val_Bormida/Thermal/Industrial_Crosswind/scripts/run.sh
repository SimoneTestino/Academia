#!/usr/bin/env bash
# Run after sourcing the OpenCFD v2512 environment.
set -eu
case_dir=$(cd "$1" && pwd)
scripts_dir=$(cd "$(dirname "$0")" && pwd)
cd "$case_dir"
blockMesh > log.blockMesh 2>&1
checkMesh > log.checkMesh 2>&1
grep -q 'Mesh OK.' log.checkMesh
postProcess -func writeCellCentres -time 0 > log.centres 2>&1
python3 "$scripts_dir/case.py" initialise "$case_dir"
buoyantSimpleFoam > log.buoyantSimpleFoam 2>&1
cp "$scripts_dir/sample" system/thermalShells
postProcess -func thermalShells -noZero -fields '(T)' > log.thermalShells 2>&1
