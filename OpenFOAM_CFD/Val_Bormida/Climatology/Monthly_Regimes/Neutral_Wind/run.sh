#!/usr/bin/env bash
set -e
: "${FOAM_BASHRC:?Set the OpenCFD v2512 environment path}"
: "${WIND_PYTHON:?Set the Python executable for the research backend}"
base=$(cd "$(dirname "$0")" && pwd)
args=("$@")
set --
source "$FOAM_BASHRC" >/dev/null
set -e
export WIND_FOAM_LIBRARY_PATH="${DYLD_LIBRARY_PATH:-}"
unset DYLD_LIBRARY_PATH
set -- "${args[@]}"
case_root=$1
"$WIND_PYTHON" "$base/run_one.py" "$@"
exec "$WIND_PYTHON" "$base/../../../scripts/continue_case.py" "$case_root"
