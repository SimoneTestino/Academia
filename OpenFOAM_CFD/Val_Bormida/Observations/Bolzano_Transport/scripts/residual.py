"""Locate the first pulse in the extended domain from the frozen pair of native runs."""

import basin as b
import numpy as np
import pulse
from basin import ensure


def read_air(options, grid, case, i, row):
    path = pulse.storage(options, case) / f"{i:02d}.npz"
    with np.load(path) as old:
        end = old["end"]
    ensure(b.digest(end.tobytes()) == row["end_sha"], "Stored solution changed")
    x = end[grid.ids]
    mass = float(np.sum(grid.vol * x))
    ensure(abs(mass - row["after_kg"]) < 1.0e-7, "Native inventory and ledger differ")
    return x


def masses(options):
    base = b.grid(options)
    grid = base.xy
    x0, y0, x1, y1 = b.BBOX
    interior = (grid.real > x0) & (grid.real < x1) & (grid.imag > y0) & (grid.imag < y1)
    south = grid.imag < y0
    ensure(
        interior.sum() * options.dx**2 == (x1 - x0) * (y1 - y0),
        "Non-nested ground extent",
    )
    groups = {"initial": interior, "south": south, "lateral": ~(interior | south)}
    u, v, r, t = options.bounds
    margins = np.minimum.reduce(
        [grid.real - u, r - grid.real, grid.imag - v, t - grid.imag]
    )
    runs = {
        k: b.read(pulse.footprint(options, k))["intervals"]
        for k in ("block", "block_alone")
    }
    history = []
    for i, (all_, second) in enumerate(
        zip(runs["block"], runs["block_alone"], strict=True)
    ):
        ensure(
            all_["phi"] == second["phi"] and all_["time"] == second["time"],
            "Wind or clock differs",
        )
        ensure(all_["location"] == second["location"], "Different handoff")
        c = read_air(options, base, "block", i, all_) - read_air(
            options, base, "block_alone", i, second
        )
        m = c * base.vol
        mass = float(m.sum())
        signed = float(m[m < 0].sum())
        ensure(signed > -1.0e-4, "Negative residual exceeds tolerance")
        ensure(
            abs(mass - (all_["after_kg"] - second["after_kg"])) < 2.0e-7,
            "Paired inventory",
        )
        regions = {k: float(m[mask].sum()) for k, mask in groups.items()}
        ensure(abs(sum(regions.values()) - mass) < 1.0e-8, "Incomplete area")
        layers = {
            "0_50": float(m[base.z < 50].sum()),
            "50_205": float(m[(base.z >= 50) & (base.z < 205)].sum()),
            "205_plus": float(m[base.z >= 205].sum()),
        }
        ensure(abs(sum(layers.values()) - mass) < 1.0e-8, "Incomplete heights")
        centre = None
        if mass > 1.0e-4:
            z = complex((m.sum(axis=2) * grid).sum() / mass)
            centre = [float(z.real), float(z.imag), float(np.sum(base.z * m) / mass)]
        interval = dict(
            end=all_["time"],
            all_kg=mass,
            neg_kg=signed,
            by_area_kg=regions,
            by_height_agl_kg=layers,
            near_open_sides_1km_kg=float(m[margins < 1000].sum()),
            centre_utm_and_agl_m=centre,
            initial_ground_peak_kg_m3=float(c[..., 0][interior].max()),
            initial_bottom_50m_kg=float(m[interior[..., None] & (base.z < 50)].sum()),
        )
        history.append(interval)
        if i in (5, 17, 33, 43, 53, 65):
            print(
                interval["end"],
                round(mass, 5),
                [round(v, 5) for v in regions.values()],
                [round(v, 5) for v in layers.values()],
                round(interval["near_open_sides_1km_kg"], 4),
            )
    ensure(len(history) == b.STEPS, "Incomplete pair")
    result = dict(bounds_utm_m=options.bounds, initial_utm_m=b.BBOX, records=history)
    path = b.OUT / "first-release.json"
    if options.write:
        b.save(path, result)
    ensure(b.read(path) == result, "Changed spatial diagnosis")


if __name__ == "__main__":
    a = b.prepare(b.arg().parse_args())
    ensure(a.extend, "Requires the extended 250 m grid")
    b.activate(a.project)
    masses(a)
