"""Export the unmasked terrain and streamlines of the existing extended potentialFoam run."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from scipy.spatial import cKDTree
from pyproj import Transformer
from shapely.geometry import shape
from shapely import transform
from shapely.ops import unary_union

OUTPUT = Path(__file__).resolve().parent
PARENT = OUTPUT.parent
# Reuse the solver-specific reader in the parent directory when called as a script.
sys.path.insert(0, str(PARENT))
from view import LAYER_CENTRES, native_field  # noqa: E402
from solve import TOP  # noqa: E402
from terrain import EAST, NORTH, SOUTH, STEP, WEST  # noqa: E402
from overview_paths import overview  # noqa: E402

ORIGIN = np.array([445000.0, 4910000.0, 0.0])
LOW = np.array([WEST, SOUTH]) + STEP / 2
HIGH = np.array([EAST, NORTH]) - STEP / 2
DISPLAY_STRIDE = 2
ARC_STEP_M = 250.0
TRANSECTS = 64


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def dump(path, obj):
    dest = path.with_suffix(".tmp")
    dest.write_text(json.dumps(obj, separators=(",", ":"), allow_nan=False) + "\n")
    dest.replace(path)


def seeds_for(terrain, received_velocity):
    # One seed at the centre of each parallel chord, stratified across inflow width.
    direction = np.array(received_velocity[:2], dtype=float)
    direction /= np.linalg.norm(direction)
    cross = np.array([-direction[1], direction[0]])
    centre = (HIGH + LOW) / 2
    corners = np.array([[x, y] for x in (LOW[0], HIGH[0]) for y in (LOW[1], HIGH[1])])
    offsets = (corners - centre) @ cross
    step = (offsets.max() - offsets.min()) / TRANSECTS
    positions = []
    for i in range(TRANSECTS):
        base = centre + cross * (offsets.min() + (i + 0.5) * step)
        intersections = (np.array([LOW, HIGH]) - base) / direction
        t0 = intersections.min(axis=0).max()
        t1 = intersections.max(axis=0).min()
        assert t1 > t0
        positions.append(base + direction * (t0 + t1) / 2)
    xy = np.array(positions)
    height = terrain(xy[:, ::-1])
    seeds = []
    for agl in (100.0, 450.0):
        seeds.extend(np.column_stack([xy, height + agl]))
    return np.array(seeds)


def march(seeds, sign, sample):
    def rk2(p, velocity, dt):
        mid = sample(p + velocity * (0.5 * dt[:, None]))
        end = p + mid * dt[:, None]
        v = sample(end)
        return end, v, np.isfinite(mid).all(axis=1) & np.isfinite(v).all(axis=1)

    histories = [[] for _ in seeds]
    ids = np.arange(len(seeds))
    p = seeds.copy()
    v = sample(p)
    assert np.isfinite(v).all()
    for _ in range(1400):
        if not len(ids):
            break
        speed = np.linalg.norm(v, axis=1)
        assert np.all(speed > 0.05)
        for i, row in zip(ids, np.column_stack([p, speed])):
            histories[i].append(row)
        dt = sign * ARC_STEP_M / speed
        end, vnext, inside = rk2(p, v, dt)
        if (~inside).any():
            at = p[~inside]
            u = v[~inside]
            clock = dt[~inside]
            lo = np.zeros(len(clock))
            hi = np.ones(len(clock))
            stops = ids[~inside]
            # Locate the last admissible native interpolation point (< 0.1 m from the boundary).
            for _ in range(14):
                f = (lo + hi) / 2
                _, _, good = rk2(at, u, clock * f)
                lo = np.where(good, f, lo)
                hi = np.where(good, hi, f)
            terminal, uf, good = rk2(at, u, clock * lo)
            assert np.all(good)
            for i, row in zip(
                stops, np.column_stack([terminal, np.linalg.norm(uf, axis=1)])
            ):
                if np.linalg.norm(histories[i][-1][:3] - row[:3]) > 0.001:
                    histories[i].append(row)
        ids = ids[inside]
        p = end[inside]
        v = vnext[inside]
    else:
        raise RuntimeError(
            "A streamline reached the integration guard before the model boundary"
        )
    return histories


def water_divides(path):
    project = Transformer.from_crs(4326, 32632, always_xy=True).transform
    regions = [
        transform(shape(row["geometry"]), project, interleaved=False)
        for row in json.loads(path.read_text())["features"]
    ]
    merged = unary_union(regions).simplify(100, preserve_topology=True)
    polygons = [merged] if merged.geom_type == "Polygon" else list(merged.geoms)
    return [
        ((np.array(p.exterior.coords) - ORIGIN[:2]) / 1000).round(4).tolist()
        for p in polygons
    ]


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--case",
        type=Path,
        default=PARENT / "native",
        help="Directory from the existing potentialFoam run, containing 0/U",
    )
    cli.add_argument(
        "--output",
        type=Path,
        default=OUTPUT / "generated",
        help="Directory for generated JSON",
    )
    args = cli.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    run = json.loads((PARENT / "result.json").read_text())
    baseline = json.loads((PARENT / "verification.json").read_text())
    terrain, sample, raw = native_field(args.case)
    assert sha256(raw).hexdigest() == baseline["velocity_sha256"]
    seeds = seeds_for(terrain, run["velocity_vector_m_s"])
    back = march(seeds, -1, sample)
    forward = march(seeds, 1, sample)
    paths = []
    ends = Counter()
    travel = []
    xy_paths = []
    max_error = 0.0
    all_steps = 0
    for backtrack, foretrack in zip(back, forward):
        path = np.array(backtrack[::-1] + foretrack[1:])
        all_steps += len(path)
        # Every retained vertex is a physical integrator sample. Always retain both terminal samples.
        indices = list(range(0, len(path), DISPLAY_STRIDE))
        if indices[-1] != len(path) - 1:
            indices.append(len(path) - 1)
        shown = path[indices]
        assert np.isfinite(sample(shown[:, :3])).all()
        max_error = max(
            max_error,
            float(
                np.max(
                    np.abs(np.linalg.norm(sample(shown[:, :3]), axis=1) - shown[:, 3])
                )
            ),
        )
        for e, n, z, v in shown[[0, -1]]:
            margins = np.array([e - LOW[0], HIGH[0] - e, n - LOW[1], HIGH[1] - n])
            k = int(np.argmin(margins))
            edge = ("west", "east", "south", "north")[k]
            if margins[k] > 1:
                ground = float(terrain([[n, e]])[0])
                f = (z - ground) / (TOP - ground)
                assert (
                    min(abs(f - LAYER_CENTRES[0]), abs(f - LAYER_CENTRES[-1]))
                    * (TOP - ground)
                    < 0.3
                )
                edge = (
                    "lower_interpolation_surface"
                    if f < 0.5
                    else "upper_interpolation_surface"
                )
            ends[edge] += 1
        travel.append(
            float(np.linalg.norm(np.diff(path[:, :3], axis=0), axis=1).sum() / 1000)
        )
        xy_paths.extend(shown[:, :2])
        local = (shown[:, :3] - ORIGIN) / 1000
        paths.append(np.column_stack([local.round(5), shown[:, 3].round(4)]).tolist())
    speed = np.array([p[3] for path in paths for p in path])
    xy = np.asarray(xy_paths)
    gx = np.arange(WEST, EAST + 1, 2 * STEP)
    gy = np.arange(SOUTH, NORTH + 1, 2 * STEP)
    xx, yy = np.meshgrid(gx, gy)
    vertices = np.column_stack(
        [
            (xx.ravel() - ORIGIN[0]) / 1000,
            (yy.ravel() - ORIGIN[1]) / 1000,
            terrain(np.column_stack([yy.ravel(), xx.ravel()])) / 1000,
        ]
    ).round(5)
    ii, jj = np.meshgrid(np.arange(len(gx) - 1), np.arange(len(gy) - 1))
    bl = (jj * len(gx) + ii).ravel()
    faces = np.concatenate(
        [
            np.stack([bl, bl + 1, bl + 1 + len(gx)], axis=1),
            np.stack([bl, bl + 1 + len(gx), bl + len(gx)], axis=1),
        ]
    )
    controls_path = OUTPUT / "geographic_controls.json"
    locations = {
        p["name"]: np.array(p["utm32_m"])
        for p in json.loads(controls_path.read_text())["points"]
    }
    dividers_path = PARENT / "ARPA_Bormida_Orba.geojson"
    dividers = water_divides(dividers_path)
    measurements = {}
    tree = cKDTree(xy)
    for name, position in locations.items():
        h = float(terrain([position[::-1]])[0])
        u = sample(np.array([[*position, h + 100.0]]))[0]
        assert np.isfinite(u).all()
        distance = float(tree.query(position)[0])
        measurements[name] = {
            "utm32_m": position.round(2).tolist(),
            "model_ground_m_egm2008": round(h, 2),
            "speed_at_100m_agl_m_s": round(float(np.linalg.norm(u)), 4),
            "nearest_display_sample_plan_m": round(distance),
        }
    assert set(["west", "east", "south", "north"]) <= set(ends)
    assert measurements["offshore"]["model_ground_m_egm2008"] < 1
    assert max(r["nearest_display_sample_plan_m"] for r in measurements.values()) < 3500
    corners = [
        [(x - ORIGIN[0]) / 1000, (y - ORIGIN[1]) / 1000]
        for x, y in [
            (WEST, SOUTH),
            (EAST, SOUTH),
            (EAST, NORTH),
            (WEST, NORTH),
            (WEST, SOUTH),
        ]
    ]
    selected = overview(paths, count=44, cell_km=4)
    cells = {(int((p[0] - WEST) // 5000), int((p[1] - SOUTH) // 5000)) for p in xy}
    ny = int(np.ceil((NORTH - SOUTH) / 5000))
    nx = int(np.ceil((EAST - WEST) / 5000))
    proof = {
        "grid_bounds_utm32_m": [WEST, SOUTH, EAST, NORTH],
        "interpolable_horizontal_bounds_utm32_m": [*LOW.tolist(), *HIGH.tolist()],
        "native_grid": run["grid"],
        "forcing_utc": run["forcing"]["utc"],
        "velocity_sha256": baseline["velocity_sha256"],
        "terrain_sha256": digest(PARENT / "terrain.npz"),
        "forcing_sha256": digest(PARENT / "forcing.json"),
        "exporter_sha256": digest(Path(__file__)),
        "terrain_step_m": STEP,
        "display_ground_step_m": 2 * STEP,
        "visible_triangles": len(faces),
        "paths": len(paths),
        "physical_vertices_integrated": all_steps,
        "retained_path_vertices": sum(map(len, paths)),
        "traced_speed_range_m_s": [float(speed.min()), float(speed.max())],
        "length_range_km": np.round([min(travel), max(travel)], 3).tolist(),
        "boundary_terminations": dict(ends),
        "directions": "RK2 in both directions, 250 m nominal arc step. Every second sample retained, endpoints included. Stops at horizontal or terrain-following native cell-centre interpolation bounds. No extrapolation.",
        "seed_heights_agl_m": [100, 450],
        "transects_per_height": TRANSECTS,
        "sampling_bounds": "Finite output of the existing cell-centre trilinear interpolation verified for every public trajectory vertex, before coordinate rounding.",
        "comparison_max_speed_resampling_error_m_s": max_error,
        "overview_count": len(selected["indices"]),
        "spatial_bins_5km": {
            "represented": len(cells),
            "total": nx * ny,
            "partial_edge_bins_included": True,
        },
        "controls": measurements,
        "source_sha256": {
            k: digest(f)
            for k, f in {
                "native_field_interpolator": PARENT / "view.py",
                "native_result": PARENT / "result.json",
                "geographic_controls": controls_path,
                "hydrographic_reference": dividers_path,
            }.items()
        },
    }
    out = dict(
        vertices=vertices.tolist(),
        faces=faces.tolist(),
        paths=paths,
        outline=[corners],
        hydrographic_outline=dividers,
        units="kilometres relative to UTM32N origin (445000,4910000); z in km EGM2008, speed m/s",
        result=run,
        verification=proof,
        overview=selected,
    )
    dump(args.output / "view.json", out)
    dump(
        args.output / "verification.json",
        dict(
            proof,
            output_sha256=digest(args.output / "view.json"),
            output_bytes=(args.output / "view.json").stat().st_size,
        ),
    )
    print(
        len(vertices),
        len(faces),
        len(paths),
        sum(map(len, paths)),
        proof["traced_speed_range_m_s"],
        ends,
        proof["spatial_bins_5km"],
        flush=True,
    )


if __name__ == "__main__":
    main()
