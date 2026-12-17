"""Control the injection footprint, advection, area and grid in a 60 x 60 km subdomain."""

import argparse
import os
import gzip
from pathlib import Path
import tempfile
import shutil
import numpy as np
from wind_sequence import CENTRES, setup, stamp, digest
from advance import case_setup, ledger
from terrain_test import WINDOW, footprint, setup as make_grid, grid
from boundary_layer import write_field, addressing
from moving_source import distribute


def adapt(a, cc, rr, base, geo, dx, work, reference, obs, mode):
    from diagnostics import field

    parent_cells = footprint(base, getattr(a, "window", WINDOW))

    def read(key):
        path = reference / "0" / key
        if digest(path) != obs[key + "_sha256"]:
            raise ValueError(f"Unexpected regional {key}")
        return field(path.read_text(), "internalField", base.ids.size)[base.ids][
            parent_cells
        ]

    def prolong(arr):
        return arr.repeat(1000 // dx, axis=0).repeat(1000 // dx, axis=1)

    original = a.relief / f"mesh-{dx}/wind-5"
    vol = field((original / "0/V").read_text(), "internalField", rr.N)[geo.ids]
    mesh = original / "constant/polyMesh"
    patch = addressing(mesh)
    eta = prolong(read("nut"))
    block = np.empty(rr.N)
    block[geo.ids] = eta
    visc = {k: block[v] for k, v in patch.items()}
    write_field(work / "nut", geo, "nut", eta, visc)
    amount = (
        read("source")
        * field((a.native / "wind-5/0/V").read_text(), "internalField", base.ids.size)[
            base.ids
        ][parent_cells]
    )
    np.testing.assert_allclose(float(amount.sum()), 1.0, rtol=0, atol=2.0e-8)
    if mode == "split":
        # Retain exactly the same inventory in the four 500 m children of each
        # 1 km cell, including the vertical profile, even where volumes differ.
        phi = prolong(amount) / (1000 // dx) ** 2 / vol
    else:
        curve = rr.read(
            a.project / "Transport/December_Valley/data/stack-transfer.json"
        )["records"][-1]
        phi, _ = distribute(
            geo, vol, obs["injection_xy_m"], curve["height_m"], curve["flux_fraction"]
        )
    write_field(work / "source", geo, "source", phi)
    m = float((phi * vol).sum())
    np.testing.assert_allclose(m, 1, rtol=0, atol=2.0e-8)
    r = (phi * vol).sum(axis=2)
    point = complex(*obs["injection_xy_m"])
    distance = float(abs((geo.xy * r).sum() / m - point))
    if distance > 0.01:
        raise ValueError("Horizontal injection moment changed")
    return (
        mesh,
        vol,
        dict(
            mode=mode,
            centroid_drift_m=distance,
            rate=m,
            spread_rms_m=float(np.sqrt((np.abs(geo.xy - point) ** 2 * r).sum() / m)),
            positive_cells=int((phi > 0).sum()),
            agl_m=float((geo.agl * phi * vol).sum() / m),
            source_sha256=digest(work / "source"),
            nut_sha256=digest(work / "nut"),
        ),
    )


def receptors(surface, dx, stations, window=WINDOW):
    # Compare identical squares (original cell and its eight neighbours).
    # Retain the nearest cell separately to expose local variability.
    cells = {}
    for s in stations:
        x, y = s["main"]["utm_m"]
        i, j = (int((q - b) // dx) for q, b in zip([x, y], window[:2]))
        if not (0 <= i < surface.shape[1] and 0 <= j < surface.shape[0]):
            continue
        parent = 1000 // dx
        u, v = i // parent * parent, j // parent * parent
        assert [
            u // parent + (window[0] - 380000) // 1000,
            v // parent + (window[1] - 4855000) // 1000,
        ] == s["main"]["cell"]

        def avg(n):
            x0, x1 = u - n * parent, u + (n + 1) * parent
            y0, y1 = v - n * parent, v + (n + 1) * parent
            if min(x0, y0) < 0 or max(x1, y1) > surface.shape[0]:
                return None
            return float(surface[y0:y1, x0:x1].mean())

        cells[s["id"]] = [float(surface[j, i]), avg(0), avg(1)]
    if not all(s["id"] in cells for s in stations[:3]):
        raise ValueError("Missing receptor")
    return cells


def simulate(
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
    *,
    scheme="upwind",
    step_s=60,
):
    from diagnostics import field

    k = f"{day}-{site}-{dx}-{mode}"
    if scheme not in ("upwind", "blend") or step_s not in (30, 60):
        raise ValueError("Unregistered discretisation")
    extra = scheme != "upwind" or step_s != 60
    if extra:
        k += f"-{scheme}-{step_s}"
    output = getattr(a, "receptor_folder", a.data / "relief") / f"{k}.json"
    if output.exists():
        r = rr.read(output)
        assert (
            len(r["hours"]) == 12
            and r["id"] == k
            and r["mesh_sha256"] == proof["mesh"]["ordered_mesh_npz_sha256"]
        )
        return
    cache = a.relief / "runs" / k
    cache.mkdir(parents=True, exist_ok=True)
    reference = a.conditioned / f"tracer-{day}-{site}-wrf"
    obs = rr.read(a.data / "runs" / f"{day}-{site}-tag-60.json")
    sequence = {x["utc"]: x for x in proof["fields"]}
    with tempfile.TemporaryDirectory(dir=cache) as tmp:
        work = Path(tmp)
        mesh, vol, inputs = adapt(a, cc, rr, base, geo, dx, work, reference, obs, mode)
        result = dict(
            id=k,
            day=day,
            site=site,
            step_s=step_s,
            resolution_m=dx,
            inputs=inputs,
            mesh_sha256=proof["mesh"]["ordered_mesh_npz_sha256"],
            columns=["nearest_s_m3", "shared_1km_s_m3", "shared_3km_s_m3"],
            hours=[],
        )
        if extra:
            result["scheme"] = scheme
        current = cache / "last-T"
        state = cache / "restart.json"
        initial = reference / "0/T"
        if state.exists():
            prior = rr.read(state)
            r = prior["record"]
            if {**r, "hours": []} != result or digest(current) != prior["last_sha256"]:
                raise ValueError("Invalid restart")
            initial = current
            result = r
        for n, h in enumerate(range(CENTRES[day] - 6, CENTRES[day] + 6)):
            utc = stamp(day, h)
            label = f"{day:02d}-{h:02d}"
            wind = sequence[utc]
            if n < len(result["hours"]):
                last = result["hours"][n]
                assert (
                    last["utc"] == utc and last["phi_sha256"] == wind["sha256"]["phi"]
                )
                continue
            if (
                shutil.disk_usage(work).free
                < max(1536, int(os.environ.get("TRACER_RESERVE_MIB", "1930"))) * 1024**2
            ):
                raise OSError("Restorable pause before advancing the next hour")
            print(k, label, flush=True)
            with tempfile.TemporaryDirectory(dir=work) as dirname:
                case = Path(dirname)
                case_setup(
                    case,
                    reference,
                    mesh.resolve(),
                    step_s,
                    "tag" if scheme == "upwind" else "blend_tag",
                    initial,
                    remapped_inputs=True,
                )
                for key in ("nut", "source"):
                    (case / "0" / key).symlink_to(work / key)
                compressed = a.relief / f"series-{dx}" / (label + ".phi.gz")
                assert digest(compressed) == wind["archive_sha256"]
                with (
                    gzip.open(compressed, "rb") as src,
                    (case / "0/phi").open("wb") as dst,
                ):
                    shutil.copyfileobj(src, dst)
                assert digest(case / "0/phi") == wind["sha256"]["phi"]
                log = cache / (label + ".log")
                c.run_solver("hourlyTracer", case, str(log))
                b = ledger(log, step_s)
                prev = result["hours"][-1]["budget"]["final_s"] if n else 0
                np.testing.assert_allclose(
                    prev, b["initial_s"], rtol=2e-11, atol=1.0e-8
                )
                row = dict(utc=utc, phi_sha256=wind["sha256"]["phi"], budget=b)
                for name, filename, total in (
                    ("mean", "timeMean", "mean_s"),
                    ("end", "T", "final_s"),
                ):
                    scalar = field(
                        (case / "3600" / filename).read_text(), "internalField", rr.N
                    )[geo.ids]
                    mass = scalar * vol
                    np.testing.assert_allclose(
                        mass.sum(), b[total], rtol=1.0e-9, atol=1.0e-7
                    )
                    neg = float(-np.minimum(mass, 0).sum() / mass.sum())
                    if neg > 1.0e-6:
                        raise ValueError("Nonphysical negative inventory")
                    row[name + "_neg_fraction"] = neg
                    if name == "mean":
                        row["cells"] = receptors(
                            scalar[:, :, 0], dx, stations, getattr(a, "window", WINDOW)
                        )
                result["hours"].append(row)
                nxt = case / "3600/T"
                rr.save(
                    work / "next.json", dict(last_sha256=digest(nxt), record=result)
                )
                nxt.replace(current)
                (work / "next.json").replace(state)
                initial = current
        rr.save(work / "verified.json", result)
        (work / "verified.json").replace(output)
        assert rr.read(output) == result and len(result["hours"]) == 12
        if current.exists() and digest(current) == rr.read(state)["last_sha256"]:
            current.unlink()
            state.unlink()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("project", "native", "conditioned", "relief", "data"):
        p.add_argument(key, type=lambda s: Path(s).resolve())
    p.add_argument("--mode", choices=("all", "split", "compact"), default="all")
    p.add_argument("--spacing", choices=(500, 1000), type=int)
    a = p.parse_args()
    cc, rr, c, base = setup(a.project, a.native)
    proof = rr.read(a.data / "terrain-wind.json")
    stations = rr.read(a.data / "stations.json")["sites"]
    (a.data / "relief").mkdir(exist_ok=True)
    for dx, mode in ((1000, "split"), (500, "split"), (500, "compact")):
        if (a.mode != "all" and a.mode != mode) or (a.spacing and a.spacing != dx):
            continue
        geo, check = make_grid(rr, c, a.project, base, a.native, a.relief, dx)
        if proof[str(dx)]["mesh"] != check:
            raise ValueError("Mesh differs")
        with grid(rr, dx):
            for day in CENTRES:
                for site in ("ferrania", "cengio"):
                    simulate(
                        a,
                        cc,
                        rr,
                        c,
                        base,
                        geo,
                        proof[str(dx)],
                        stations,
                        dx,
                        mode,
                        day,
                        site,
                    )
