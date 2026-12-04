#!/usr/bin/env bash
set -e
: "${FOAM_BASHRC:?Set the path to the OpenCFD v2512 bashrc}"
: "${WIND_PYTHON:?Set the path to Python with NumPy, SciPy, Rasterio and PyProj}"
base=$(cd "$(dirname "$0")" && pwd)
source "$FOAM_BASHRC" >/dev/null
set -e
export WIND_FOAM_LIBRARY_PATH="$DYLD_LIBRARY_PATH"
unset DYLD_LIBRARY_PATH
exec "$WIND_PYTHON" "$base/run.py"
