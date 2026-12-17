"""Chronological 144 h transport and its exactly matched shorter-history controls."""

import argparse
import gzip
import shutil
import tempfile
from pathlib import Path
from types import SimpleNamespace

import handoff
import numpy as np
from advance import case_setup, ledger
from atmosphere_flow import ASSETS, LABELS, tag
from boundary_layer import addressing, fields, write_field
from moving_source import distribute
from plume_rise import make_curve
from wind_sequence import digest, setup
from window import COUNT, ROOT, install, read, require, save, slots, utc

DAY5 = (50, 62)
DAY8 = (125, 137)
CASES = dict(
    history=(0, COUNT, 60),
    window=(48, COUNT, 60),
    day5=(*DAY5, 60),
    day8=(*DAY8, 60),
    half5=(*DAY5, 30),
    half8=(*DAY8, 30),
)
TIMES = slots()
require(
    utc(TIMES[DAY5[0]]) == "2026-12-05T02:00:00Z"
    and utc(TIMES[DAY8[0]]) == "2026-12-08T05:00:00Z",
    "Window bounds",
)


def init(a):
    install(a.project)
    cc, rr, c, geo = setup(a.project, a.native)
    import reader_fields
    from diagnostics import field

    area = reader_fields.coastal_fractions(cc / "data/marine-mask.png")
    vol = field((a.native / "wind-5/0/V").read_text(), "internalField", rr.N)[geo.ids]
    mesh = a.native / "wind-5/constant/polyMesh"
    a.owner = addressing(mesh)
    a.variant = "pbl_adaptive_tag"
    a.km_table = {}
    a.base_geometry = geo
    a.mixing = a.work / "mixing"
    stations = read(ROOT / "stations.json")["sites"]
    cells = np.array([r["main"]["cell"] for r in stations], dtype=int)
    require(
        len(stations) == 15
        and cells.min() > 1
        and (cells[:, 0] < 120).all()
        and (cells[:, 1] < 129).all(),
        "Sample domain",
    )
    return SimpleNamespace(
        c=c,
        geo=geo,
        mesh=mesh.resolve(),
        vol=vol,
        area=area,
        field=field,
        cells=cells,
        curve=make_curve(ROOT / "nearfield"),
        registry=digest(ROOT / "stations.json"),
    )


def materials(b, site, case, src):
    profile = src["sites"][site]
    h, m = handoff.replay(b.curve, profile)
    q, test = distribute(b.geo, b.vol, profile["injection_xy_m"], h, m)
    np.testing.assert_allclose((q * b.vol).sum(), 1.0, atol=1.0e-10, rtol=0.0)
    write_field(case / "0/source", b.geo, "source", q)
    return dict(
        **test,
        mode=profile["profile"]["kind"],
        issue=profile["issue"],
        represented_m=profile["profile"]["mean_agl_m"],
        source=digest(case / "0/source"),
    )


def samples(b, case, budget, archive, point, retain):
    num = {}
    samples = {}
    arrays = {}
    for key, filename, ref in (("mean", "timeMean", "mean_s"), ("end", "T", "final_s")):
        field = b.field(
            (case / "3600" / filename).read_text(), "internalField", b.geo.ids.size
        )[b.geo.ids]
        col = (field * b.vol).sum(axis=-1)
        mass = col.sum()
        np.testing.assert_allclose(mass, budget[ref], rtol=1.0e-9, atol=1.0e-7)
        neg = float(-(np.minimum(field, 0) * b.vol).sum() / mass)
        require(
            neg < 1.0e-6 and np.isfinite(field).all() and mass > 0, "Invalid scalar"
        )
        arrays[key] = col.astype("<f4")
        if key == "end" and retain:
            arrays["volume"] = field.astype("<f4")
        if key == "mean":
            samples["cell"] = [float(field[j, i, 0] * 1.0e6) for i, j in b.cells]
            samples["patch"] = [
                float(field[j - 1 : j + 2, i - 1 : i + 2, 0].mean() * 1.0e6)
                for i, j in b.cells
            ]
            arrays["gl"] = field[..., 0].astype("<f8")
        r = abs(b.geo.xy - complex(*point))
        num[key] = dict(
            negative_fraction=neg,
            sea_s=float((col * b.area[0]).sum()),
            coast_s=float((col * b.area[1]).sum()),
            over_10km_s=float(col[r > 10000].sum()),
            over_50km_s=float(col[r > 50000].sum()),
        )
    np.savez_compressed(archive, **arrays)
    return dict(**num, **samples, arrays_sha256=digest(archive))


def identity(site, method, test):
    return "-".join((site, method, test))


def restore(a, b, base, folder, start, stop, stamp, method):
    receipt = folder / "restart.json"
    initial = base / "0/T"
    rows = []
    if receipt.exists():
        r = read(receipt)
        rows = r["hours"]
        require(
            r["config"] == stamp and 0 < len(rows) <= stop - start,
            "Checkpoint configuration",
        )
        initial = folder / ("state-" + str(len(rows) % 2))
        require(r["next"] == digest(initial), "Current state changed")
        for prior, t in zip(rows, TIMES[start : start + len(rows)], strict=True):
            check = tag(t)
            q = a.work / "handoff" / (check + ".json")
            require(
                prior["utc"] == utc(t)
                and prior["handoff_sha256"] == digest(q)
                and prior["phi"] == read(q)["cases"][method]["phi"]
                and prior["arrays_sha256"] == digest(folder / (check + ".npz")),
                "Reproducible checkpoint chain",
            )
    return rows, initial


def process(a, b, site, method, test):
    swapped = test == "crossed"
    if swapped:
        require(set(LABELS) == {"regional", "L"}, "Unknown crossing")
    injection = next(n for n in LABELS if n != method) if swapped else method
    start, stop, dt = CASES["history" if swapped else test]
    base = a.conditioned / f"tracer-5-{site}-wrf"
    stack = read(base / "input.json")["source_xy_m"]
    ident = identity(site, method, test)
    folder = a.work / "tracer" / ident
    folder.mkdir(exist_ok=True, parents=True)
    spec = dict(
        id=ident,
        site=site,
        field=method,
        test=test,
        start=start,
        stop=stop,
        dt=dt,
        registry=b.registry,
        origin=digest(base / "0/T"),
        stack_xy_m=stack,
    )
    if swapped:
        spec["release_field"] = injection
    rows, initial = restore(a, b, base, folder, start, stop, spec, method)
    adjust = fields(a, b.geo, base)
    for i in range(start + len(rows), min(stop, a.stop)):
        t = TIMES[i]
        key = tag(t)
        q = a.work / "handoff" / (key + ".json")
        if not q.is_file() and a.ready:
            break
        row = read(q)
        require(row["utc"] == utc(t), "Shifted wind field")
        src = row["cases"][injection]
        flux = row["cases"][method]["phi"]
        require(src["sites"][site]["source_xy_m"] == stack, "Wrong stack")
        a.km_table[key] = {"km_sha256": row["met_sha256"]}
        require(
            shutil.disk_usage(folder).free > a.reserve * 1024**2,
            "Insufficient scratch space",
        )
        print(ident, key, flush=True)
        with tempfile.TemporaryDirectory(dir=folder) as temp:
            case = Path(temp)
            case_setup(case, base, b.mesh, dt, a.variant, initial)
            with (
                gzip.open(a.work / method / (key + ".phi.gz"), "rb") as f,
                (case / "0/phi").open("xb") as z,
            ):
                shutil.copyfileobj(f, z)
            require(digest(case / "0/phi") == flux, "Face checksum")
            note = materials(b, site, case, src)
            mix = adjust(case, key)
            log = folder / (key + ".log")
            b.c.run_solver("hourlyTracer", case, str(log))
            budget = ledger(log, dt)
            np.testing.assert_allclose(
                budget["initial_s"],
                rows[-1]["budget"]["final_s"] if rows else 0.0,
                rtol=2.0e-11,
                atol=1.0e-8,
            )
            grid = samples(
                b, case, budget, folder / (key + ".npz"), stack, test == "history"
            )
            rows.append(
                dict(
                    utc=utc(t),
                    handoff_sha256=digest(q),
                    phi=flux,
                    nut=digest(case / "0/nut"),
                    budget=budget,
                    **note,
                    **mix,
                    **grid,
                )
            )
            nxt = folder / ("state-" + str(len(rows) % 2))
            (case / "3600/T").replace(nxt)
            save(
                folder / "restart.json", dict(config=spec, next=digest(nxt), hours=rows)
            )
            if initial.parent == folder:
                initial.unlink()
            initial = nxt
    if len(rows) == stop - start:
        r = dict(config=spec, hours=rows)
        output = ASSETS / "runs" / (ident + ".json")
        if a.write:
            output.parent.mkdir(exist_ok=True)
            save(output, r)
        require(r == read(output), "Changed result for " + ident)


def run(a):
    b = init(a)
    for method in a.fields:
        for test in a.cases:
            for site in a.sites:
                process(a, b, site, method, test)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("project", "native", "conditioned", "work"):
        p.add_argument(k, type=lambda x: Path(x).resolve())
    p.add_argument("--fields", nargs="+", choices=LABELS, default=LABELS)
    p.add_argument(
        "--sites", nargs="+", choices=handoff.SOURCES, default=handoff.SOURCES
    )
    p.add_argument(
        "--cases", nargs="+", choices=[*CASES, "crossed"], default=list(CASES)
    )
    p.add_argument("--reserve", type=int, default=4096)
    p.add_argument("--stop", type=int, default=COUNT)
    p.add_argument("--write", action="store_true")
    p.add_argument("--ready", action="store_true")
    run(p.parse_args())
