#!/bin/bash
: "${FOAM_BASHRC:?Set to the installed v2512 etc/bashrc}"
: "${WIND_PYTHON:?Set to the Python executable for this project}"
source "$FOAM_BASHRC" >/dev/null
export WIND_FOAM_LIBRARY_PATH="${DYLD_LIBRARY_PATH:-}"
unset DYLD_LIBRARY_PATH
exec "$WIND_PYTHON" "$(dirname "$0")/continue_case.py" "$@"
