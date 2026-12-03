#!/usr/bin/env bash
set -e
base=$(cd "$(dirname "$0")" && pwd)
inputs=("$@")
set --
source "${FOAM_BASHRC:?}" >/dev/null
set -- "${inputs[@]}"
exec "${BTEX_PYTHON:?}" -B "$base/campaign.py" "$@"
