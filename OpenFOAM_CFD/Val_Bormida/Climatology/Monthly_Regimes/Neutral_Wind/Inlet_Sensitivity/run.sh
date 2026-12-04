#!/usr/bin/env bash
: "${FOAM_BASHRC:?Set the OpenCFD v2512 bashrc path}"
: "${WIND_PYTHON:?Set the project GIS Python interpreter}"
script_dir=$(cd "$(dirname "$0")" && pwd)
args=("$@")
set --
source "$FOAM_BASHRC" >/dev/null
set -e
export WIND_FOAM_LIBRARY_PATH="${DYLD_LIBRARY_PATH:-}"
unset DYLD_LIBRARY_PATH
exec "$WIND_PYTHON" "$script_dir/matched.py" "${args[@]}"
