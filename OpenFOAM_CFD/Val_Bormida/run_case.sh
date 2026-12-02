#!/bin/bash
set -e
: "${FOAM_BASHRC:?Set FOAM_BASHRC to the installed v2512 etc/bashrc}"
: "${WIND_PYTHON:?Set WIND_PYTHON to the rasterio/scipy/pyproj environment Python}"
set +e
source "$FOAM_BASHRC" >/dev/null
set -e
export WIND_FOAM_LIBRARY_PATH="${DYLD_LIBRARY_PATH:-}"
unset DYLD_LIBRARY_PATH
exec "$WIND_PYTHON" "$(dirname "$0")/solve.py" "$@"
