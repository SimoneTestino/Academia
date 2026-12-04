#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
python_bin="${PYTHON:-python3}"
blender_bin="${BLENDER:-blender}"
field="../../Transport/Stack_Crosswind/processed_data/ferrania/field.npz"
"$python_bin" ../Ferrania_Stack_Figure/verify_inputs.py
"$python_bin" -m unittest discover -s scripts -p test_projection.py -q
for camera in balanced dilution front front-wide
do
  CV_CORRIDOR_CAMERA="$camera" "$blender_bin" --factory-startup --disable-autoexec -b -t 3 --python-exit-code 1 -P scripts/render.py
  if [ "$camera" = front ] || [ "$camera" = front-wide ]; then
    set -- --exit-edge top --shell .001 --core .055 --shell-gain .35 --core-gain 1.65
  elif [ "$camera" = balanced ]; then
    set -- --shell .001 --core .055 --shell-gain .35 --core-gain 1.65
  else
    set -- --shell .0015 --core .052 --shell-gain .43 --core-gain 2.1
  fi
  "$python_bin" scripts/dilution.py "$field" --scene "build/$camera" --out "build/$camera.jpg" "$@"
  if [ "$camera" = front ] || [ "$camera" = front-wide ]; then
    "$python_bin" scripts/check_front.py "build/$camera.jpg" "build/$camera" "$field" "build/$camera-readback.json"
  fi
done
