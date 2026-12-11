#!/usr/bin/env bash
# Run against a full Val_Bormida checkout and the extracted WRF snapshots.
set -euo pipefail
if [[ $# != 4 ]]; then
    echo "Usage: replay.sh VAL_BORMIDA_PROJECT WRF_NPZ_DIRECTORY NEW_WORK_DIRECTORY OUTPUT_DIRECTORY" >&2
    exit 2
fi
project=$(cd "$1" && pwd)
forcing=$(cd "$2" && pwd)
mkdir "$3"
work=$(cd "$3" && pwd)
mkdir -p "$4"
out=$(cd "$4" && pwd)
scripts=$(cd "$(dirname "$0")" && pwd)
python_bin=${PYTHON:-python3}

for command_name in simpleFoam postProcess valleyTransport terrainProject; do
    command -v "$command_name" >/dev/null
done
for day in 5 8; do
    test -s "$forcing/$day.npz"
done

# Passing the OpenFOAM libraries only to native processes allows a separately
# linked Python/GDAL installation on macOS. Linux inherits LD_LIBRARY_PATH.
foam() {
    if [[ -n ${WIND_FOAM_LIBRARY_PATH:-} ]]; then
        DYLD_LIBRARY_PATH="$WIND_FOAM_LIBRARY_PATH" "$@"
    else
        "$@"
    fi
}
regional() {
    "$python_bin" "$scripts/regional_results.py" "$project" "$work" "$out" "$@"
}
for day in 5 8; do
    "$python_bin" "$scripts/regional_grid.py" "$project" "$work" "$day"
done
for function_name in writeCellCentres writeCellVolumes; do
    foam postProcess -case "$work/wind-5" -func "$function_name" -time 0 > "$work/$function_name.log" 2>&1
done
regional mesh
for day in 5 8; do
    wind="$work/wind-$day"
    wrf="$work/wrf-$day"
    foam simpleFoam -case "$wind" > "$wind/log.simpleFoam" 2>&1
    "$python_bin" "$project/scripts/continue_case.py" "$wind"
    regional wind "$day" rans
    "$python_bin" "$scripts/project_wrf.py" "$project" "$work" "$forcing/$day.npz" "$day"
    foam terrainProject -case "$wrf" > "$wrf/log.projection" 2>&1
    regional wind "$day" wrf
    for method in wrf rans; do
        for site in ferrania cengio; do
            directory="$work/tracer-$day-$site-$method"
            regional prepare "$day" "$method" "$site"
            foam valleyTransport -case "$directory" > "$directory/log.transport" 2>&1
            regional summarise "$day" "$method" "$site"
        done
    done
done
"$python_bin" "$scripts/check_release.py" "$out" --summary "$out/summary.json"
