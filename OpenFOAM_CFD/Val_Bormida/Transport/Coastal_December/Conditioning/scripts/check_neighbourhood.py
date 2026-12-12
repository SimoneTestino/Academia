"""Measure spatial variability without moving the scoring point to a better cell."""

import argparse
from pathlib import Path
import sys

import numpy as np

import condition as c


def bounds(values):
    return [float(min(values)), float(max(values))] if values else None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("project", "native", "work", "data"):
        parser.add_argument(name, type=lambda s: Path(s).resolve())
    args = parser.parse_args()
    coastal = args.project / "Transport/Coastal_December"
    sys.path.insert(0, str(coastal / "scripts"))
    import regional_results as rr

    c.rr = rr
    rr.modules(args.project)
    g = c.Geometry(args.native, coastal)
    study = rr.read(args.data / "network-check.json")
    result = {}
    for day, report in study["days"].items():
        fields = {
            "raw": args.native / f"wrf-{day}/0/Uwrf",
            "wrf": args.native / f"wrf-{day}/0/U",
            "rans": args.native / f"wind-{day}/1300/U",
            "conditioned": args.work / f"wrf-{day}/0/U",
        }
        records = {}
        for method, path in fields.items():
            sha = (
                report["folds"]["holdout"]["sha256"]["U"]
                if method == "conditioned"
                else report["inputs_sha256"][method]
            )
            if c.digest(path) != sha:
                raise ValueError(
                    f"{day} {method}: native wind does not match registered field"
                )
            surface = g.read(path)[:, :, 0]
            for code in c.HOLDOUT:
                row = report["stations"][code]
                i = int((row["x_m"] - rr.BOUNDS[0]) // rr.CELL)
                j = int((row["y_m"] - rr.BOUNDS[1]) // rr.CELL)
                records.setdefault(
                    code,
                    dict(
                        name=row["name"],
                        observed=row["observed"],
                        containing_cell_xy=[i, j],
                        ground_m=row["ground_m"],
                        station_elevation_m=row["elevation_m"],
                    ),
                )
                nearby = np.s_[j - 1 : j + 2, i - 1 : i + 2]
                cells = surface[nearby]
                if cells.shape != (3, 3, 3):
                    raise ValueError(f"Truncated neighbourhood around {code}")
                winds = (cells[:, :, 0] + 1j * cells[:, :, 1]) / g.grid_rotation[nearby]
                samples = [c.diagnostics(w, row["observed"]) for w in winds.ravel()]
                directions = [
                    v["dir_error_deg"]
                    for v in samples
                    if v["dir_error_deg"] is not None
                ]
                records[code][method] = dict(
                    speed_range_m_s=bounds([v["speed_m_s"] for v in samples]),
                    angular_error_range_deg=bounds(directions),
                    direction_n=len(directions),
                    cell_observations=[
                        dict(speed_m_s=v["speed_m_s"], from_deg=v["from_deg"])
                        for v in samples
                    ],
                )
        result[day] = records
    rr.save(
        args.data / "neighbourhood.json",
        dict(
            sampling="3 by 3 native first-layer cell centres around the containing cell, south to north then west to east",
            cell_width_m=rr.CELL,
            days=result,
        ),
    )


if __name__ == "__main__":
    main()
