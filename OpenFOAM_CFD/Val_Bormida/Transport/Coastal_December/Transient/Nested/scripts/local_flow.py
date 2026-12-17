"""Local flow on nested terrain variants. No updates to the regional solution."""

import gc
import hashlib
import shutil
import sys
import tempfile
from argparse import ArgumentParser
from pathlib import Path

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from surface import HERE, TRANSIENT, WINDOW, content, read

sys.path.insert(0, str(TRANSIENT / "scripts"))
import terrain_test as tt
import terrain_transport as tt3
import wind_sequence as w

CONFIG = {"A": (1000, 400), "B": (250, 400), "C": (250, 100), "D": (125, 100)}
DATA = HERE / "data"
SITES = ("ME00338", "ME00200", "1043")


def require(ok, desc):
    if not ok:
        raise ValueError(desc)


def surface(project, dx, sigma, base):
    if sigma == 100:
        path = DATA / f"ground-{dx}.npz"
        with np.load(path) as f:
            new = f["ground_m"]
            require(
                hashlib.sha256(new.astype("<f8").tobytes()).hexdigest()
                == read(DATA / "survey.json")[f"{dx}_sha256"],
                "Changed local terrain",
            )
        return path, new
    path = project / "Transport/Coastal_December/data/mesh.npz"
    j, i = tt.footprint(base, WINDOW)
    with np.load(path) as f:
        grid = f["ground_m"][j.start : j.stop + 1, i.start : i.stop + 1].astype(float)
    require(grid.shape == (25, 25), "Parent vertices")
    if dx == 1000:
        return path, grid
    parent = np.arange(0, 24001, 1000)
    q = np.arange(0, 24001, dx)
    new = RegularGridInterpolator((parent, parent), grid)(
        np.stack(np.meshgrid(q, q, indexing="ij"), axis=-1)
    )
    np.testing.assert_array_equal(new[::4, ::4], grid)
    return path, new


def sensors(project):
    coastal = project / "Transport/Coastal_December"
    obs = read(coastal / "WRF/Verification/data/valley.json")["hours"]
    stations = read(coastal / "WRF/Network/data/piemonte.json")["stations"][
        "PIE-004201900"
    ]
    require(
        all(v["speed_m_s"] is None for v in stations["hours"].values()),
        "Check Bergalli clock and QA before adding measurements",
    )
    meta = read(coastal / "WRF/Network/data/context.json")["stations"]["1043"]
    return obs, meta, stations["hours"]


def setup(a, rr, c, base, tag):
    dx, sigma = CONFIG[tag]
    target = a.study / tag
    target.mkdir(exist_ok=True, parents=True)
    file, z = surface(a.project, dx, sigma, base)
    geo, proof = tt.mesh(
        rr, c, a.project, base, a.native, target, dx, WINDOW, file, z, sigma
    )
    require(
        proof["bounds_m"] == WINDOW
        and proof["counts"]["cells"] == (24000 // dx) ** 2 * 13,
        "Local mesh",
    )
    print(
        tag,
        proof["counts"]["cells"],
        proof["maximum_nonorthogonality_deg"],
        proof["bottom_centroid_agl_range_m"],
        flush=True,
    )
    return geo, proof


def simulate(a, cc, rr, c, base, tag):
    dx, sigma = CONFIG[tag]
    folder = a.study / tag
    report = DATA / f"wind-{tag}.json"
    readings, maz, berg = sensors(a.project)
    network = read(a.network)
    profiles = {r["utc"]: r for r in read(a.data / "profiles.json")["hours"]}
    a.output = folder
    geo, meta = setup(a, rr, c, base, tag)
    if a.mesh_only:
        return
    if a.tracer:
        proof = read(report)
        require(
            proof["mesh"] == meta and len(proof["fields"]) == 24,
            "Unverified field series",
        )
        a.relief = folder
        a.receptor_folder = DATA / "receptors" / tag
        a.receptor_folder.mkdir(exist_ok=True, parents=True)
        a.window = WINDOW
        stations = read(a.data / "stations.json")["sites"]
        with tt.grid(rr, dx, WINDOW):
            for mode in ("split", "compact") if dx < 1000 else ("split",):
                for day in w.CENTRES:
                    for site in ("ferrania", "cengio"):
                        tt3.simulate(
                            a,
                            cc,
                            rr,
                            c,
                            base,
                            geo,
                            proof,
                            stations,
                            dx,
                            mode,
                            day,
                            site,
                        )
        return
    registry = dict(
        configuration=tag,
        spacing_m=dx,
        smoothing_m=sigma,
        mesh=meta,
        bergalli=berg,
        fields=[],
    )
    for day, centre in w.CENTRES.items():
        for h in range(centre - 6, centre + 6):
            if shutil.disk_usage(folder).free < 4400 * 1024**2:
                raise OSError("Pause before next field")
            with tempfile.TemporaryDirectory(dir=folder) as tmp:
                work = Path(tmp)
                fields = tt.common(a, rr, c, base, network, work, profiles, day, h)
                mod, rows, donors, expected = fields
                name = expected["utc"]
                active = {
                    k: (c.position(rows[k]), rows[k]["observed"]) for k in SITES[:2]
                }
                active["1043"] = (
                    complex(*c.TO_GRID.transform(maz["longitude"], maz["latitude"])),
                    readings[name],
                )
                require(
                    all(s["speed_m_s"] is not None for xy, s in active.values()),
                    "Unaudited gap",
                )
                for code, (xy, _) in active.items():
                    require(
                        min(abs(xy - c.position(rows[m])) for m in donors) > 1000,
                        "Adjacent donor",
                    )
                    require(
                        min(
                            xy.real - WINDOW[0],
                            xy.imag - WINDOW[1],
                            WINDOW[2] - xy.real,
                            WINDOW[3] - xy.imag,
                        )
                        > 4000,
                        "Near boundary",
                    )
                result = tt.one(
                    a,
                    rr,
                    c,
                    base,
                    work,
                    dx,
                    geo,
                    *fields,
                    f"{day:02d}-{h:02d}",
                    window=WINDOW,
                    samples_at=active,
                )
                require(
                    set(result["withheld"]) == set(SITES), "Incomplete station results"
                )
                registry["fields"].append(result)
                print(tag, name, result["boundary_relative_closure"], flush=True)
            del fields, mod
            gc.collect()
            if a.pilot:
                return
    content(report, registry, a.write)


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    p = ArgumentParser(description=__doc__)
    for key in ("project", "native", "profiles", "conditioned", "study", "network"):
        p.add_argument(key, type=lambda s: Path(s).resolve())
    p.add_argument("--cases", nargs="+", choices=list(CONFIG), default=list(CONFIG))
    p.add_argument("--write", action="store_true")
    group = p.add_mutually_exclusive_group()
    group.add_argument("--pilot", action="store_true")
    group.add_argument("--mesh-only", action="store_true")
    group.add_argument("--tracer", action="store_true")
    a = p.parse_args()
    a.data = TRANSIENT / "data"
    cc, rr, c, base = w.setup(a.project, a.native)
    for tag in a.cases:
        simulate(a, cc, rr, c, base, tag)
        gc.collect()


if __name__ == "__main__":
    main()
