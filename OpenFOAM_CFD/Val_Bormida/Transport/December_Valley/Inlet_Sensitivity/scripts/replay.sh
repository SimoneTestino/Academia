#!/usr/bin/env bash
# Run in a sourced OpenCFD v2512 shell, in a fresh external working directory.
set -euo pipefail

if [[ $# != 4 ]]; then
    echo "Usage: $0 COARSE_REFERENCE DECEMBER_WIND_ROOT WIND_VERIFICATION NEW_WORK_DIR" >&2
    exit 2
fi
coarse=$(cd "$1" && pwd)
wind=$(cd "$2" && pwd)
checks=$(cd "$(dirname "$3")" && pwd)/$(basename "$3")
mkdir "$4"
work=$(cd "$4" && pwd)
local_scripts=$(cd "$(dirname "$0")" && pwd)
transport=$(cd "$local_scripts/../.." && pwd)
scripts="$transport/scripts"
py=${PYTHON:-python3}
solver=${VALLEY_TRANSPORT:-${FOAM_USER_APPBIN:?Source OpenFOAM v2512 first}/valleyTransport}
if [[ $(uname -s) == Darwin ]]; then
    export DYLD_LIBRARY_PATH="${FOAM_LIBBIN:?}:$FOAM_LIBBIN/dummy:${WM_PROJECT_DIR:?}/env/lib${DYLD_LIBRARY_PATH:+:$DYLD_LIBRARY_PATH}"
fi
mkdir "$work/runs" "$work/results"

for run in reference 5 8; do
    carrier="$coarse"
    if [[ $run != reference ]]; then
        carrier="$work/runs/heat-$run"
        "$py" "$local_scripts/matched_wind.py" "$coarse" "$transport/data/$run-ferrania-thermal.json" "$carrier"
        buoyantSimpleFoam -case "$carrier" > "$carrier/log.buoyantSimpleFoam" 2>&1
    fi
    tracer="$work/runs/tracer-$run"
    "$py" "$scripts/stack_transfer.py" setup "$carrier" "$tracer"
    "$solver" -case "$tracer" > "$tracer/log.transport" 2>&1
    early="$work/runs/tracer-$run-400"
    "$py" "$scripts/stack_transfer.py" setup "$carrier" "$early" --carrier-step 400
    "$solver" -case "$early" > "$early/log.transport" 2>&1
    "$py" "$local_scripts/profile_check.py" "$carrier" "$tracer" "$early" "$work/results/profile-$run.json"
done

for day in 5 8; do
    for run in reference matched; do
        profile=reference
        [[ $run != matched ]] || profile="$day"
        case_dir="$work/runs/$day-$run"
        "$py" "$scripts/prepare.py" "$wind/$day-mazzucca" "$checks" "$case_dir" ferrania \
            --profile "$work/results/profile-$profile.json"
        "$solver" -case "$case_dir" > "$case_dir/log.transport" 2>&1
        "$py" "$scripts/diagnostics.py" "$case_dir" "$work/results/$day-$run.json" --cells 46800 --rate 1
    done
done
"$py" "$local_scripts/compare.py" "$work/results" "$transport/data" "$work/results/comparison.json"
"$py" "$local_scripts/stations.py" "$work/runs" "$work/results" "$transport/data" "$work/results/stations.json"
