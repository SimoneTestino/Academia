"""Render a finite-volume passive-tracer solution through the calibrated Ferrania perspective camera."""

import numpy as np
from scipy.interpolate import RegularGridInterpolator


def frame(camera, azimuth):
    # Positive x points downwind; positive y is to the left looking downwind.
    clockwise = np.deg2rad(azimuth)
    basis = np.array(
        [
            [np.sin(clockwise), np.cos(clockwise), 0],
            [-np.cos(clockwise), np.sin(clockwise), 0],
            [0, 0, 1],
        ]
    )
    assert np.isclose(np.linalg.det(basis), 1)
    camera_world = np.asarray(camera["origin_camera"])
    image_plane = np.asarray(camera["target"])
    forward = np.asarray(camera["forward"])
    right = np.asarray(camera["right"])
    up = np.asarray(camera["up"])
    width, height = camera["width_px"], camera["height_px"]
    pixel_size = camera["width_m"] / width
    distance = np.linalg.norm(image_plane - camera_world)

    def project(xyz):
        vec = np.asarray(xyz) @ basis - camera_world
        dx = (vec @ right) / (vec @ forward) * distance / pixel_size
        dy = (vec @ up) / (vec @ forward) * distance / pixel_size
        return np.stack((width / 2 + dx, height / 2 - dy), axis=-1)

    def rays(xx, yy):
        p = image_plane + (xx + 0.5 - width / 2)[:, :, None] * pixel_size * right
        p += (height / 2 - yy - 0.5)[:, :, None] * pixel_size * up
        v = p - camera_world
        return v @ basis.T / np.linalg.norm(v, axis=2, keepdims=True)

    return project, rays, camera_world @ basis.T


def intersections(origin, directions, low, high, stop):
    """First and last points on each ray inside the active field and before opaque surfaces."""
    safe = np.where(np.abs(directions) < 1e-12, 1e-12, directions)
    a, b = (low - origin) / safe, (high - origin) / safe
    near = np.maximum(0, np.min(np.stack([a, b]), axis=0).max(axis=-1))
    far = np.minimum(stop, np.max(np.stack([a, b]), axis=0).min(axis=-1))
    return near, far


def integrate(axes, concentration, camera, occlusion, cutoff, azimuth, step, gain, power=1.0):
    x, y, z = axes
    project, rays, origin = frame(camera, azimuth)
    width, height = camera["width_px"], camera["height_px"]
    outlet = np.asarray(
        [camera["stack_lip_uv"][0] * width, (1 - camera["stack_lip_uv"][1]) * height]
    )
    lip_error = float(np.linalg.norm(outlet - project([0, 0, 60])))
    if lip_error > 0.02:
        raise ValueError(f"Projection differs from Blender by {lip_error} pixels")
    # No interpolation or ray contribution outside the supplied model support.
    valid = np.isfinite(concentration)
    field = np.where(valid, concentration, 0)
    if field.max() > 1.005 or field.min() < -0.005:
        raise ValueError("Unexpected passive scalar range, expected normalised inlet")
    zi, yi, xi = np.nonzero(field > cutoff)
    if not len(zi):
        raise ValueError("No material exceeds the display threshold")
    # Include neighbouring cells around the threshold boundary for interpolation.
    low = np.array([axis[max(0, rows.min() - 1)] for axis, rows in zip(axes, (xi, yi, zi))])
    high = np.array(
        [axis[min(len(axis) - 1, rows.max() + 1)] for axis, rows in zip(axes, (xi, yi, zi))]
    )
    corners = np.array(
        [[a, b, c] for a in [low[0], high[0]] for b in [low[1], high[1]] for c in [low[2], high[2]]]
    )
    projected = project(corners)
    xmin, ymin = np.maximum(0, np.floor(projected.min(axis=0)).astype(int) - 3)
    xmax, ymax = np.minimum([width - 1, height - 1], np.ceil(projected.max(axis=0)).astype(int) + 3)
    xx, yy = np.meshgrid(np.arange(xmin, xmax + 1), np.arange(ymin, ymax + 1))
    opacity_stop = RegularGridInterpolator(
        (occlusion["y"], occlusion["x"]), occlusion["depth"], method="nearest"
    )
    stop = opacity_stop((yy, xx))
    direction = rays(xx, yy)
    near, far = intersections(origin, direction, low, high, stop)
    volume = RegularGridInterpolator((z, y, x), field, bounds_error=False, fill_value=0)
    fluid = RegularGridInterpolator(
        (z, y, x), valid.astype("u1"), method="nearest", bounds_error=False, fill_value=0
    )
    density_integral = np.zeros_like(near)
    # Integrate each ray on its actual segment, including the final fractional interval.
    for depth in np.arange(0, np.max(far - near), step):
        ds = np.minimum(far - near - depth, step)
        active = ds > 0
        if not active.any():
            break
        pos = origin + (near[active] + depth + ds[active] / 2)[:, None] * direction[active]
        query = pos[:, [2, 1, 0]]
        c = volume(query)
        density = np.maximum(0, c - cutoff) ** power
        density *= fluid(query)
        density_integral[active] += ds[active] * density
    alpha = 1 - np.exp(-gain * density_integral)
    full = np.zeros((height, width), np.float32)
    full[ymin : ymax + 1, xmin : xmax + 1] = alpha
    return full, {
        "native_visible_extent_m": {"minimum_xyz": low.tolist(), "maximum_xyz": high.tolist()},
        "registration_error_px": lip_error,
        "max_integrated_tracer_m": float(density_integral.max()),
    }
