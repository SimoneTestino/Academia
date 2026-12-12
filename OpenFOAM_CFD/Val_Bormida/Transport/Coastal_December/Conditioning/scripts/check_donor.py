"""Exploratory paired ablation of the highest-weight observation at Dego."""

import argparse
from pathlib import Path
import sys
import tempfile

import numpy as np
from scipy.interpolate import RegularGridInterpolator

import condition as c


def donor_geometry(geo, rows, donors, code):
    base = rows[code]
    xy = c.position(base)
    ground = RegularGridInterpolator((geo.y, geo.x), geo.ground)
    geometry = {}
    for key in donors:
        target = rows[key]
        remote = c.position(target)
        d = abs(remote - xy)
        dh = target["ground_m"] - base["ground_m"]
        along = np.linspace(xy, remote, max(2, int(np.ceil(d / 250)) + 1))
        heights = ground(np.column_stack([along.imag, along.real]))
        barrier = heights.max() - max(heights[0], heights[-1])
        w = np.exp(-0.5 * ((d / c.DISTANCE) ** 2 + (dh / c.TERRAIN) ** 2))
        geometry[key] = dict(
            distance_m=d,
            terrain_difference_m=dh,
            max_terrain_m=float(heights.max()),
            crest_above_endpoints_m=float(barrier),
            point_weight=float(w),
        )
    return geometry


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("project", "native", "work", "data"):
        cli.add_argument(key, type=lambda s: Path(s).resolve())
    args = cli.parse_args()
    coastal = args.project / "Transport/Coastal_December"
    sys.path.insert(0, str(coastal / "scripts"))
    import regional_results as rr

    c.rr = rr
    rr.modules(args.project)
    geo = c.Geometry(args.native, coastal)
    analysis = rr.read(args.data / "network-check.json")
    results = {}
    for day, report in analysis["days"].items():
        rows = report["stations"]
        primary = report["folds"]["holdout"]
        diagnostic = {
            code: donor_geometry(geo, rows, primary["donors"], code)
            for code in c.HOLDOUT
        }
        source = diagnostic["ME00338"]
        omitted = max(source, key=lambda key: source[key]["point_weight"])
        test = [*primary["excluded"], omitted]
        raw = geo.read(args.native / f"wrf-{day}/0/Uwrf")
        field, donors = c.innovate(geo, raw, rows, test)
        if set(donors) != set(primary["donors"]) - {omitted}:
            raise ValueError("Ablation must remove exactly one donor")
        with tempfile.TemporaryDirectory(dir=args.work) as tmp:
            case = Path(tmp) / "projection"
            audit = c.project(case, args.native, day, geo, field, donors, test)
            final = geo.read(case / "0/U")
            checks = {}
            for code in c.HOLDOUT:
                obs = rows[code]["observed"]
                pred = c.diagnostics(geo.wind(final, c.position(rows[code])), obs)
                checks[code] = {
                    "primary": rows[code]["conditioned"],
                    "without_donor": pred,
                }
        results[day] = dict(
            omitted=omitted, donor_geometry=diagnostic, projection=audit, checks=checks
        )
        print(day, omitted, source[omitted], checks["ME00338"])
    rr.save(args.data / "donor-check.json", results)


if __name__ == "__main__":
    main()
