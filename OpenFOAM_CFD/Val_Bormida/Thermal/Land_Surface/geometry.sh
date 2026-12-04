#!/usr/bin/env bash
set -e
base=$(cd "$(dirname "$0")" && pwd)
flow="$base/../../wind/basin_flow/native"
if [ ! -d "$flow" ]; then flow="$base/../../Geography/Basin_Flow/native"; fi
test -f "$flow/0/phi"
mkdir -p "$base/geometry/0"
if [ ! -e "$base/geometry/constant" ]; then ln -s "$flow/constant" "$base/geometry/constant"; fi
if [ ! -d "$base/geometry/system" ]; then cp -R "$flow/system" "$base/geometry/system"; fi
: "${FOAM_BASHRC:?Set OpenCFD v2512 etc/bashrc}"
source "$FOAM_BASHRC" >/dev/null
set -e
postProcess -case "$base/geometry" -func writeCellVolumes -time 0
postProcess -case "$base/geometry" -func writeCellCentres -time 0
