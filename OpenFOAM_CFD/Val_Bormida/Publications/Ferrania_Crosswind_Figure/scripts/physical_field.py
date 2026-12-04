"""Read the tracer in local Cartesian metres, including terrain-following native layers."""

from pathlib import Path
import numpy as np


def cartesian_field(path: Path):
    with np.load(path) as arrays:
        axes = [np.asarray(arrays[key]) for key in ("x_m", "y_m", "z_m")]
        tracer = np.array(arrays["C"], dtype=float)
        if "solid" in arrays:
            tracer[np.asarray(arrays["solid"], dtype=bool)] = np.nan
        if "solid_mask" in arrays:
            tracer[np.asarray(arrays["solid_mask"], dtype=bool)] = np.nan
        height = np.array(arrays["z_physical_m"]) if "z_physical_m" in arrays else None
    if tracer.shape != tuple(len(axis) for axis in axes[::-1]):
        raise ValueError(f"Native scalar dimensions differ from coordinates: {tracer.shape}")
    if not all(np.all(np.diff(axis) > 0) for axis in axes):
        raise ValueError("Native cell coordinates must be strictly ordered")
    if height is None:
        return axes, tracer
    if height.shape != tracer.shape:
        raise ValueError("Each native cell requires its physical elevation")
    z = axes[2]
    result = np.full_like(tracer, np.nan)
    for j in range(len(axes[1])):
        for i in range(len(axes[0])):
            native_z = height[:, j, i]
            c = tracer[:, j, i]
            indices = np.flatnonzero(np.isfinite(native_z) & np.isfinite(c))
            for segment in np.split(indices, np.flatnonzero(np.diff(indices) > 1) + 1):
                if len(segment) < 2:
                    continue
                levels = native_z[segment]
                if not np.all(np.diff(levels) > 0):
                    raise ValueError("Non-monotone physical elevations in atmospheric column")
                # Clip against the physical heights at both ends of each fluid
                # interval. No interpolation through a building or below terrain.
                inside = (z >= levels[0] - 1e-5) & (z <= levels[-1] + 1e-5)
                result[inside, j, i] = np.interp(z[inside], levels, c[segment])
    if not np.any(np.isfinite(result)):
        raise ValueError("No atmospheric cells survived elevation registration")
    return axes, result
