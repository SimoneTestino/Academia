"""Reopen the delivered scene and check its actual packed field and geometry-node graph."""

import hashlib
import json
import os
from pathlib import Path
import bpy
import numpy as np

base = Path(__file__).resolve().parents[1]
cache = Path(os.environ.get("CV_VOLUME_DIR", base / "build/blender")) / "resampled.npz"
with np.load(cache) as npz:
    expected = npz["tracer"].astype("f4", copy=False)
    label = json.loads(str(npz["optics"]))["field_sha256"]
obj = bpy.data.objects["Ferrania · OpenFOAM plume"]
if obj["field_sha256"] != label or tuple(obj["grid_shape_xyz"]) != expected.shape:
    raise ValueError("Packed volume source or shape differs from the verified field")
attribute = obj.data.attributes["C_over_Cin"]
values = np.empty(len(attribute.data), dtype="f4")
attribute.data.foreach_get("value", values)
if not np.array_equal(values, expected.ravel()):
    raise ValueError("The reopened native scalar attribute differs from the resampled CFD cache")
graph = obj.modifiers["CFD scalar to volume"].node_group
if not any(n.bl_idname == "GeometryNodeVolumeCube" for n in graph.nodes):
    raise ValueError("The editable field has no volume-cube node")
if bpy.context.scene.camera.name != "Front elevation · tipping hall" or not bpy.data.objects.get(
    "Valley panorama · crosswind"
):
    raise ValueError("Missing the requested front startup camera or secondary valley panorama")
cam = bpy.context.scene.camera
target = np.array([24.0, -11.0, 43.5])
span = np.linalg.norm(np.array(cam.location) - target) * cam.data.sensor_width / cam.data.lens
if abs(span - 247.0) > 0.02:
    raise ValueError("Startup camera does not use the wider front elevation")
images = [pic for pic in bpy.data.images if pic.source == "FILE"]
if not images or any(not pic.packed_file for pic in images):
    raise ValueError("Missing packed aerial material")
if any(not pic.filepath.startswith("//") for pic in images):
    raise ValueError("Found a non-portable source-image path")
aerial = (base.parent / "Ferrania_Stack_Figure" / "data" / "aerial.jpg").read_bytes()
if not any(pic.packed_file.data == aerial for pic in images):
    raise ValueError("Reopened aerial texture differs from the georeferenced input")
print("Reopened", int(values.size), "CFD samples in", bpy.data.filepath)
print("Embedded float32 SHA-256:", hashlib.sha256(values.tobytes()).hexdigest())
