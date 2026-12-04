#!/usr/bin/env bash
set -e
base=$(cd "$(dirname "$0")" && pwd)
args=("$@")
set --
source "${FOAM_BASHRC:?}" >/dev/null
export WIND_FOAM_LIBRARY_PATH="${DYLD_LIBRARY_PATH:-}"
unset DYLD_LIBRARY_PATH
set -- "${args[@]}"
exec "${WIND_PYTHON:?}" "$base/solve.py" "$@"
