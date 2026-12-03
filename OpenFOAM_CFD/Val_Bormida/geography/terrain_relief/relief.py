"""Compare triangular interpolation with the full 100 m input lattice."""

import numpy as np


def sampled_axis(count, step, first, last):
    values, i = [], 0
    while i < count - 1:
        values.append(i)
        distance = max(first - i * step, i * step - last, 0)
        i = min(
            count - 1, i + (1 if distance < 1800 else 3 if distance < 10000 else 10)
        )
    return values + [count - 1]


def evaluate(grid, xs, ys, x, y):
    """Interpolate on the same NE–SW diagonal as a,c,b and b,c,d in quality-wide-scene.ts."""
    ix = np.clip(np.searchsorted(xs, x, side="right") - 1, 0, len(xs) - 2)
    iy = np.clip(np.searchsorted(ys, y, side="right") - 1, 0, len(ys) - 2)
    left, right = xs[ix], xs[ix + 1]
    top, bottom = ys[iy], ys[iy + 1]
    u = (x - left) / (right - left)
    v = (y - top) / (bottom - top)
    a, b = grid[top, left], grid[top, right]
    c, d = grid[bottom, left], grid[bottom, right]
    return np.where(
        u + v <= 1,
        a * (1 - u - v) + b * u + c * v,
        b * (1 - v) + c * (1 - u) + d * (u + v - 1),
    )


def refined(axis, maximum):
    nodes = set(axis)
    for first, last in zip(axis[:-1], axis[1:]):
        nodes.update(range(first + maximum, last, maximum))
    return np.array(sorted(nodes))


def stats(values):
    return {
        "samples": int(values.size),
        "bias_m": float(np.mean(values, dtype="float64")),
        "rmse_m": float(np.sqrt(np.mean(np.square(values, dtype="float64")))),
        "absolute_p95_m": float(np.percentile(np.abs(values), 95)),
        "absolute_max_m": float(np.max(np.abs(values))),
    }


def audit(grid, xs, ys, bounds, step, points):
    rows, cols = grid.shape
    x = np.arange(cols)
    residual = np.empty(grid.shape, dtype=np.float32)
    for row in range(rows):
        residual[row] = evaluate(grid, xs, ys, x, row) - grid[row]
    assert np.abs(residual[np.ix_(ys, xs)]).max() < 1e-8
    west, _, _, north = bounds
    row, col = (int(i) for i in np.unravel_index(np.abs(residual).argmax(), grid.shape))
    controls = []
    for p in points:
        x = (p["easting_m"] - west) / step
        y = (north - p["northing_m"]) / step
        visual = float(evaluate(grid, xs, ys, x, y))
        i, j = int(x), int(y)
        native = float(evaluate(grid, np.array([i, i + 1]), np.array([j, j + 1]), x, y))
        controls.append(
            {
                "id": p["id"],
                "grid_triangle_m": native,
                "mesh_triangle_m": visual,
                "mesh_minus_grid_m": visual - native,
                "marker_minus_mesh_m": p["terrain_z_m"] - visual,
            }
        )
    return {
        "mesh_vertices": int(len(xs) * len(ys)),
        "mesh_triangles": int(2 * (len(xs) - 1) * (len(ys) - 1)),
        "domain": stats(residual),
        "positive_source_elevations_only": stats(residual[grid > 0]),
        "maximum": {
            "easting_m": west + col * step,
            "northing_m": north - row * step,
            "source_m": int(grid[row, col]),
            "surface_m": float(grid[row, col] + residual[row, col]),
            "signed_residual_m": float(residual[row, col]),
        },
        "points": controls,
    }
