"""Wind trajectories seeded at one height above the model ground for each selectable level."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from pyproj import Transformer
from trajectories import BASIN, HERE, export, replay

LEVELS = [30, 50, 100, 200, 300, 450, 700, 1000]


def levels(folder, native):
    terrain, sample, raw = export.native_field(native)
    run = json.loads((folder / "result.json").read_bytes())
    proof = sha256(raw).hexdigest()
    xy = export.seeds_for(terrain, run["velocity_vector_m_s"])[: export.TRANSECTS, :2]
    base = terrain(xy[:, ::-1])
    seeds = np.concatenate([np.column_stack([xy, base + agl]) for agl in LEVELS])
    assert np.isfinite(sample(seeds)).all()
    back = export.march(seeds, -1, sample)
    forward = export.march(seeds, 1, sample)
    result = {}
    metrics = {}
    for i, agl in enumerate(LEVELS):
        paths = []
        for j in range(export.TRANSECTS):
            sid = i * export.TRANSECTS + j
            a = np.asarray(back[sid][::-1] + forward[sid][1:])
            start = len(back[sid]) - 1
            keep = sorted(set(range(0, len(a), 2)) | {start, len(a) - 1})
            v = a[keep]
            assert abs(a[start, 2] - base[j] - agl) < 1e-6
            assert np.isfinite(sample(v[:, :3])).all()
            paths.append(
                np.column_stack(
                    [((v[:, :3] - export.ORIGIN) / 1000).round(5), v[:, 3].round(4)]
                ).tolist()
            )
        result[str(agl)] = {
            "paths": paths,
            "overview": export.overview(paths, count=24, cell_km=4),
            "velocity_sha256": proof,
        }
        metrics[str(agl)] = {
            **replay(paths, sample),
            "seed_count": len(paths),
            "display_vertices": sum(map(len, paths)),
        }
    return result, metrics, terrain


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-run", type=Path, default=BASIN / "native")
    parser.add_argument("--alternative-run", type=Path, default=HERE / "native")
    parser.add_argument("--output", type=Path, default=HERE)
    args = parser.parse_args()
    args.output.mkdir(exist_ok=True, parents=True)
    cases = {}
    checks = {}
    for key, folder, native in (
        ("NW", BASIN, args.reference_run),
        ("SE", HERE, args.alternative_run),
    ):
        cases[key], checks[key], terrain = levels(folder, native)
    sites = json.loads((HERE / "stations.json").read_bytes())["stations"]
    geo = Transformer.from_crs(4326, 32632, always_xy=True)
    stations = []
    for code, name, role in (
        ("ME00200", "Colle di Cadibona", "inlet"),
        ("ME00338", "Dego–Girini", "comparison"),
    ):
        row = sites[code]
        e, n = geo.transform(row["longitude"], row["latitude"])
        stations.append(
            dict(
                code=code,
                name=name,
                role=role,
                xy=[
                    round((e - export.ORIGIN[0]) / 1000, 5),
                    round((n - export.ORIGIN[1]) / 1000, 5),
                ],
                ground_km=round(float(terrain([[n, e]])[0]) / 1000, 5),
                station_elevation_m=row["elevation_m"],
                sensor_height_above_ground_m=row.get("sensor_height_m"),
            )
        )
    target = args.output / "height-atlas.json"
    export.dump(target, dict(levels_agl_m=LEVELS, cases=cases, stations=stations))
    export.dump(
        args.output / "height-verification.json",
        dict(
            atlas_sha256=export.digest(target),
            levels_agl_m=LEVELS,
            seed_definition="Altitude above model terrain at each seed, not a constant elevation along the streamline.",
            method="Native trilinear velocity; second-order streamlines integrated forward and backward in 250 m steps. Start and terminal points preserved; terrain and cell-centre interpolation bounds respected.",
            checks=checks,
        ),
    )
    print(
        target.stat().st_size,
        "bytes;",
        sum(
            c["segments_following_velocity"]
            for records in checks.values()
            for c in records.values()
        ),
        "downwind segment checks",
    )


if __name__ == "__main__":
    main()
