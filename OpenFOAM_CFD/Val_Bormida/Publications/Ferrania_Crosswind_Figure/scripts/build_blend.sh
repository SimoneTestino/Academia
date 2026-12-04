#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
python_bin="${PYTHON:-python3}"
blender_bin="${BLENDER:-blender}"
CV_VOLUME_DIR="${CV_VOLUME_DIR:-$PWD/build/blender}"
export CV_VOLUME_DIR
mkdir -p "$CV_VOLUME_DIR"
"$python_bin" scripts/blender_volume.py ../../Transport/Stack_Crosswind/processed_data/ferrania/field.npz data/front-wide.json
CV_CORRIDOR_CAMERA=front-wide CV_PLANT_GEOMETRY_BLEND="$CV_VOLUME_DIR/geometry.blend" "$blender_bin" --factory-startup --disable-autoexec -b -t 3 --python-exit-code 1 -P scripts/render.py -P scripts/blender_volume.py
"$blender_bin" --factory-startup --disable-autoexec -b "$CV_VOLUME_DIR/Ferrania_OpenFOAM.blend" -t 2 --python-exit-code 1 -P scripts/check_blend.py
