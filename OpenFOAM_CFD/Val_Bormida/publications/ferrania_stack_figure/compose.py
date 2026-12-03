"""Render calibrated, depth-clipped optical density from the native temperature field."""

import hashlib
import json
from pathlib import Path

import numpy as np
from PIL import Image
from scipy.interpolate import RegularGridInterpolator

HERE = Path(__file__).resolve().parent
BUILD = HERE / "build"
camera = json.loads((BUILD / "camera.json").read_text())
source = HERE / "inputs/thermal-field.json"
field = json.loads(source.read_text())
meta = json.loads((HERE / "inputs.json").read_text())
assert hashlib.sha256(source.read_bytes()).hexdigest() == meta["thermal"]["sha256"]
assert field["integration_s"] == 100
ambient = float(field["ambient_C"])
exit_excess = field["exit_C"] - ambient
lip = field["stack_height_m"]
r = np.asarray(field["r_m"])
z = np.asarray(field["z_m"])
values = np.asarray(field["temperature_C"], dtype=float) - ambient
values = np.nan_to_num(values, nan=0.0)
air = z > lip
# The axis is a symmetry plane; the inlet is the physical exit boundary condition.
values = np.vstack((np.where(r <= field["radius_m"], exit_excess, 0), values[air]))
values = np.column_stack((values[:, 0], values))
temp = RegularGridInterpolator(
    (np.r_[lip, z[air]], np.r_[0, r]), values, bounds_error=False, fill_value=0
)
assert exit_excess == temp((lip, 0))
assert temp((90, 0)) > 30 and abs(temp((90, 10))) < 0.2
assert temp((90, 200)) == 0

w, h = camera["width_px"], camera["height_px"]
right, up, forward, target, origin = (
    np.array(camera[k]) for k in ("right", "up", "forward", "target", "origin_camera")
)
assert abs(np.dot(forward, right)) < 1e-6
assert abs(np.dot(forward, up)) < 1e-6
# Project the lip independently against Blender's calibrated camera.
lip_vec = np.array((0, 0, lip)) - origin
target_depth = np.linalg.norm(target - origin)
pixel_m = camera["width_m"] / w
lip_px = np.array(
    [
        w / 2 + np.dot(lip_vec, right) * target_depth / np.dot(lip_vec, forward) / pixel_m,
        h / 2 - np.dot(lip_vec, up) * target_depth / np.dot(lip_vec, forward) / pixel_m,
    ]
)
expected = np.array([camera["stack_lip_uv"][0] * w, (1 - camera["stack_lip_uv"][1]) * h])
assert np.linalg.norm(lip_px - expected) < 0.02

occlusion = np.load(BUILD / "occlusion.npz")
xx, yy = occlusion["x"], occlusion["y"]
gx, gy = np.meshgrid(np.arange(xx[0], xx[-1] + 1), np.arange(yy[0], yy[-1] + 1))
end = RegularGridInterpolator((yy, xx), occlusion["depth"], method="nearest")((gy, gx))
plane = (
    target[None, None, :]
    + (gx + 0.5 - w / 2)[:, :, None] * pixel_m * right
    + (h / 2 - gy - 0.5)[:, :, None] * pixel_m * up
)
ray = plane - origin
ray /= np.linalg.norm(ray, axis=2, keepdims=True)
closest = -(ray[:, :, 0] * origin[0] + ray[:, :, 1] * origin[1]) / (
    ray[:, :, 0] ** 2 + ray[:, :, 1] ** 2
)
# Optical density describes visibility of thermal excess in the illustration.
# It has no spectroscopic, emissions or concentration interpretation.
step = 0.32
gain = 0.95
optical_depth = np.zeros(gx.shape)
for s in np.arange(-18, 18 + step, step):
    distance = closest + s
    xyz = origin + distance[:, :, None] * ray
    radius = np.hypot(xyz[:, :, 0], xyz[:, :, 1])
    use = (xyz[:, :, 2] >= lip) & (xyz[:, :, 2] <= z[-1]) & (radius <= 17) & (distance < end)
    excess = temp((xyz[:, :, 2][use], radius[use]))
    optical_depth[use] += gain * step * np.maximum(0, (excess - 0.10) / exit_excess) ** 1.17
alpha = 1 - np.exp(-optical_depth)
alpha[alpha < 0.001] = 0

render = Image.open(BUILD / "architecture.png").convert("RGBA")
paper = Image.new("RGBA", render.size, "white")
im = Image.alpha_composite(paper, render).convert("L")
# Print tone curve preserves fine building contours while keeping the terrain light.
tone_from = [0, 48, 90, 120, 145, 165, 190, 213, 234, 255]
tone_to = [0, 34, 60, 83, 113, 145, 190, 223, 246, 255]
base = np.repeat(np.interp(np.asarray(im), tone_from, tone_to)[:, :, None], 3, axis=2)
thermal = np.array([134, 37, 57])
roi = base[yy[0] : yy[-1] + 1, xx[0] : xx[-1] + 1, :]
roi[:] = roi * (1 - alpha[:, :, None]) + thermal * alpha[:, :, None]
final = Image.fromarray(np.uint8(np.clip(base, 0, 255)))
out = BUILD / "val-bormida-industrial-study.jpg"
final.save(out, quality=95, subsampling=0, dpi=(450, 450), optimize=True)
assert alpha.max() > 0.85 and np.count_nonzero(alpha > 0.035) > 400
record = dict(
    width=w,
    height=h,
    source_sha256=meta["thermal"]["sha256"],
    image_sha256=hashlib.sha256(out.read_bytes()).hexdigest(),
    actual_source_radius_m=field["radius_m"],
    visualisation_coefficient_m_inv=gain,
    ray_step_m=step,
    orthographic=False,
    lip_registration_error_px=float(np.linalg.norm(lip_px - expected)),
    max_alpha=float(alpha.max()),
    visible_thermal_pixels_at_3_5pct=int(np.count_nonzero(alpha > 0.035)),
)
(BUILD / "figure-receipt.json").write_text(json.dumps(record, indent=2) + "\n")
print(json.dumps(record))
