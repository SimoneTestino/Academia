"""Trace the opposed observed inflow and replay the direction of both 3D fields."""

import argparse
import json
from hashlib import sha256
from pathlib import Path
import sys
import numpy as np
from pyproj import Proj

HERE = Path(__file__).resolve().parent
BASIN = HERE.parent
sys.path.insert(0, str(BASIN / "Full_Domain"))
import export
from forcing import forcing


def replay(paths, sample):
    residual, cosine = [], []
    endpoint_checks = 0
    for path in paths:
        line = np.asarray(path)
        coords = line[:, :3] * 1000 + export.ORIGIN
        raw = sample(coords)
        # Rounding to 1 cm can move terminal samples just outside the valid interpolation domain.
        # The integration step checked the unrounded endpoints separately.
        assert np.isfinite(raw[1:-1]).all()
        keep = np.isfinite(raw).all(axis=1)
        residual.extend(abs(np.linalg.norm(raw[keep], axis=1) - line[keep, 3]))
        d = np.diff(coords, axis=0)
        velocities = sample((coords[1:] + coords[:-1]) / 2)
        # A chord between on-grid samples can cut through a terrain-following
        # lower boundary. Test its direction using the available native endpoint vectors.
        for index in np.flatnonzero(~np.isfinite(velocities).all(axis=1)):
            ends = raw[index : index + 2]
            available = ends[np.isfinite(ends).all(axis=1)]
            assert len(available)
            velocities[index] = available.mean(axis=0)
            endpoint_checks += 1
        assert np.isfinite(velocities).all() and np.all(np.linalg.norm(d, axis=1) > 0)
        along = np.sum(d * velocities, axis=1) / (
            np.linalg.norm(d, axis=1) * np.linalg.norm(velocities, axis=1)
        )
        cosine.extend(along)
    assert min(cosine) > 0 and max(residual) < 0.001
    return {
        "segments_following_velocity": len(cosine),
        "endpoint_velocity_checks": endpoint_checks,
        "least_segment_velocity_cosine": float(min(cosine)),
        "max_speed_roundtrip_m_s": float(max(residual)),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-run", type=Path, default=BASIN / "native")
    parser.add_argument("--alternative-run", type=Path, default=HERE / "native")
    parser.add_argument("--reference-view", type=Path)
    parser.add_argument("--output", type=Path, default=HERE)
    args = parser.parse_args()
    reference_view = args.reference_view or BASIN / "Full_Domain/generated/view.json"
    if args.reference_view is None and not reference_view.is_file():
        reference_view = BASIN / "Full_Domain/view.json"
    args.output.mkdir(parents=True, exist_ok=True)
    obs = forcing()
    cases = {}
    for key, folder, case in (
        ("NW", BASIN, args.reference_run),
        ("SE", HERE, args.alternative_run),
    ):
        run = json.loads((folder / "result.json").read_bytes())
        station = run["forcing"]
        angle = np.deg2rad(
            station["from_deg"]
            - Proj("epsg:32632")
            .get_factors(station["longitude"], station["latitude"])
            .meridian_convergence
        )
        unit = -np.array([np.sin(angle), np.cos(angle)])
        assert np.allclose(unit * station["speed_m_s"], run["velocity_vector_m_s"][:2])
        terrain, sample, raw = export.native_field(case)
        if key == "SE":
            assert run["forcing"] == obs["forcing"]
            seeds = export.seeds_for(terrain, run["velocity_vector_m_s"])
            upstream = export.march(seeds, -1, sample)
            downstream = export.march(seeds, 1, sample)
            paths = []
            for back, front in zip(upstream, downstream):
                full = np.array(back[::-1] + front[1:])
                indices = list(range(0, len(full), export.DISPLAY_STRIDE))
                if indices[-1] != len(full) - 1:
                    indices.append(len(full) - 1)
                pts = full[indices]
                assert np.isfinite(sample(pts[:, :3])).all()
                paths.append(
                    np.column_stack(
                        [
                            ((pts[:, :3] - export.ORIGIN) / 1000).round(5),
                            pts[:, 3].round(4),
                        ]
                    ).tolist()
                )
        else:
            paths = json.loads(reference_view.read_bytes())["paths"]
        speeds = [p[3] for line in paths for p in line]
        proof = {
            **replay(paths, sample),
            "velocity_sha256": sha256(raw).hexdigest(),
            "traced_speed_range_m_s": [min(speeds), max(speeds)],
            "observed_from_deg": station["from_deg"],
            "imposed_towards_true_deg": (station["from_deg"] + 180) % 360,
            "retained_path_vertices": sum(map(len, paths)),
            "paths": len(paths),
            "terrain_sha256": export.digest(BASIN / "terrain.npz"),
        }
        if key == "SE":
            view = dict(
                paths=paths,
                overview=export.overview(paths, count=44, cell_km=4),
                result=run,
                verification=proof,
            )
            export.dump(args.output / "view.json", view)
        cases[key] = proof
    assert cases["SE"]["velocity_sha256"] != cases["NW"]["velocity_sha256"]
    export.dump(
        args.output / "verification.json",
        {
            "cases": cases,
            "view_sha256": export.digest(args.output / "view.json"),
            "shared_mesh_points_sha256": export.digest(
                args.reference_run / "constant/polyMesh/points"
            ),
        },
    )
    print(json.dumps(cases, indent=2))


if __name__ == "__main__":
    main()
