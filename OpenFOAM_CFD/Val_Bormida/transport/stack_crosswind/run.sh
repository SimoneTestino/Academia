#!/usr/bin/env bash
case_path=$1
resolution=${2:-base}
iterations=${3:-800}
terrain=${4:-}
script_dir=$(cd "$(dirname "$0")" && pwd)
python3 "$script_dir/generate.py" "$case_path" --resolution "$resolution" --iterations "$iterations" || exit 1
if [ -n "$terrain" ]; then
    terrain=$(cd "$(dirname "$terrain")" && pwd)/$(basename "$terrain")
fi
set --
source "${FOAM_BASHRC:?Set the OpenCFD v2512 environment}" >/dev/null
set -e
cd "$case_path"
blockMesh > mesh.log
if [ -n "$terrain" ]; then
    env -u DYLD_LIBRARY_PATH "${NUMPY_PYTHON:?Set the NumPy interpreter}" "$script_dir/terrain_mesh.py" . "$terrain"
fi
checkMesh > mesh-check.log
grep -q 'Mesh OK.' mesh-check.log
simpleFoam > solve.log
postProcess -func writeCellCentres -latestTime > centres.log
postProcess -func writeCellVolumes -latestTime > volumes.log
