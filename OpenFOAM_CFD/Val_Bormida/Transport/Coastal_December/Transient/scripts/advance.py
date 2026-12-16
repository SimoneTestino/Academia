"""Advance a continuous tracer in the regional grid using conservative hourly fluxes.

Each run is restartable at hour boundaries. Neither the meteorology nor the scalar
is estimated by a browser. The public exports include the audit, hourly receptor
responses and compressed column inventories.
"""

import argparse
import os
import gzip
from pathlib import Path
import re
import shutil
import tempfile

import numpy as np
from moving_source import MOVING, Transfer

from wind_sequence import CENTRES, setup, stamp, digest

PATCHES = ("west", "east", "south", "north", "top", "ground")
CARRIERS = ("regional", "anchor", "icon_surface", "icon_levels")
ELEVATED = ("elevated_tag", "pbl_elevated_tag")
DIAGNOSTIC = (
    "pbl_tag",
    "pbl_elevated_tag",
    "pbl_fixed_tag",
    "pbl_sc1_tag",
    "pbl_levels_tag",
    "pbl_adaptive_tag",
)
ANALYSES = tuple("panel" + k + "_tag" for k in ("P", "S", "H", "L"))
VARIANTS = (
    *CARRIERS,
    *ANALYSES,
    *(v for v in MOVING if v not in DIAGNOSTIC),
    "elevated_tag",
    *DIAGNOSTIC,
    "tag",
    "stationary",
    "stationary_tag",
    "insulated",
    "sc1",
    "limited",
    "icon_surface_tag",
    "icon_levels_tag",
    "anchor_tag",
    "insulated_tag",
    "sc1_tag",
    "limited_tag",
    "bounded_tag",
    "blend_tag",
)


def ledger(log, dt):
    text = log.read_text()
    if "Finished hourly transport" not in text:
        raise ValueError(f"{log}: missing stop marker")
    flow = np.fromstring(re.search("^flowCheck (.*)$", text, re.M)[1], sep=" ")
    b = np.array(
        [np.fromstring(s, sep=" ") for s in re.findall("^budget (.*)$", text, re.M)]
    )
    rates = {
        k: np.array(
            re.findall(r"^boundaryRate " + k + r" (\S+)$", text, re.M), dtype=float
        )
        for k in PATCHES
    }
    n = 3600 // dt
    if (
        b.shape != (n, 7)
        or len(flow) != 6
        or not np.isfinite(b).all()
        or not np.isfinite(flow).all()
    ):
        raise ValueError("Incomplete solver output")
    np.testing.assert_array_equal(b[:, 0], np.arange(1, n + 1) * dt)
    np.testing.assert_allclose(flow[[0, 3]], [dt, 1], atol=1e-10, rtol=0)
    np.testing.assert_allclose(b[1:, 1], b[:-1, 2], atol=1e-7, rtol=1e-11)
    np.testing.assert_allclose(sum(rates.values()), b[:, 3], atol=1e-10, rtol=1e-10)
    r = np.diff(np.r_[b[0, 1], b[:, 2]]) / dt + b[:, 3] - 1
    np.testing.assert_allclose(r, b[:, 4], atol=1e-9, rtol=0)
    total = {k: float(dt * q.sum()) for k, q in rates.items()}
    closure = (b[-1, 2] - b[0, 1] + sum(total.values())) / 3600 - 1
    if max(abs(r)) > 1.0e-5 or abs(closure) > 1.0e-6 or abs(total["ground"]) > 1.0e-9:
        raise ValueError(
            f"Tracer imbalance at {log}: max {abs(r).max():.3e}, hour {closure:.3e}, ground {total['ground']:.3e}"
        )
    return dict(
        dt_s=dt,
        steps=n,
        dt_max_Co=float(flow[1]),
        volume_mean_Co=float(flow[2]),
        source_per_s=float(flow[3]),
        diffusivity_min_max_m2_s=flow[4:].tolist(),
        initial_s=float(b[0, 1]),
        final_s=float(b[-1, 2]),
        mean_s=float(b[:, 2].mean()),
        min_s_m3=float(b[:, 5].min()),
        max_s_m3=float(b[:, 6].max()),
        net_out_s=total,
        max_step_abs_residual=float(abs(r).max()),
        relative_hour_closure=float(closure),
    )


def case_setup(case, base, mesh, step, variant, initial, *, remapped_inputs=False):
    from prepare import write

    variant = variant.removesuffix("_tag")
    initial_dir = case / "0"
    initial_dir.mkdir()
    (case / "constant").mkdir()
    (case / "constant/polyMesh").symlink_to(mesh)
    for k in ("nut", "source"):
        if remapped_inputs:
            # The grid diagnostic supplies both remapped fields on its own mesh.
            continue
        if k == "source" and variant + "_tag" in MOVING:
            continue
        if variant in ("elevated", "pbl_elevated") or (
            k == "nut" and variant + "_tag" in DIAGNOSTIC
        ):
            continue
        (initial_dir / k).symlink_to((base / "0" / k).resolve())
    (initial_dir / "T").symlink_to(initial.resolve())
    (case / "system").mkdir()
    txt = (base / "constant/transportProperties").read_text()
    if variant == "insulated":
        txt += "\nlidDiffusivityFraction 0;\n"
    if variant in ("sc1", "pbl_sc1"):
        if "ScT 0.7;" not in txt:
            raise ValueError("Unrecognised reference turbulent Schmidt number")
        txt = txt.replace("ScT 0.7;", "ScT 1;")
    (case / "constant/transportProperties").write_text(txt)
    sch = (base / "system/fvSchemes").read_text()
    if "steadyState;" not in sch or "div(phi,T) Gauss upwind;" not in sch:
        raise ValueError("Missing original scalar scheme")
    sch = sch.replace("steadyState;", "Euler;")
    if variant == "limited":
        sch = sch.replace(
            "div(phi,T) Gauss upwind;", "div(phi,T) Gauss limitedLinear 1;"
        )
    if variant == "bounded":
        # 0 is the physical lower bound. The upper bound of 1 s/m³ is
        # deliberately far above the support of a 1 km cell at unit rate.
        sch = sch.replace(
            "div(phi,T) Gauss upwind;", "div(phi,T) Gauss limitedLinear01 1;"
        )
    if variant == "blend":
        sch = sch.replace(
            "div(phi,T) Gauss upwind;",
            "div(phi,T) Gauss fixedBlended 0.5 limitedLinear 1 upwind;",
        )
    (case / "system/fvSchemes").write_text(sch)
    write(
        case / "system",
        "fvSolution",
        "solvers { T { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 1e-7; } }",
    )
    write(
        case / "system",
        "controlDict",
        f"application hourlyTracer; libs (atmosphericModels); startFrom startTime; startTime 0; "
        f"stopAt endTime; endTime 3600; deltaT {step}; writeControl timeStep; writeInterval {3600 // step}; "
        "writeFormat ascii; writePrecision 14; writeCompression off; runTimeModifiable no;",
    )


def metrics(scalar, cols, area, geo, cc, day, site, xy, ref):
    import reader_fields

    local = cc.parent / "December_Valley/data"
    mass = cols.sum()
    if not mass > 0 or not np.isfinite(scalar).all():
        raise ValueError("Empty or invalid plume")
    receptors = reader_fields.receptor_cells(local, day, site, scalar)
    m = np.sum(cols * geo.xy) / mass
    norm = float(abs(ref).sum())
    r = abs(geo.xy - xy)
    return dict(
        inventory_s=float(mass),
        sea_fraction=float((cols * area[0]).sum() / mass),
        coastal_land_fraction=float((cols * area[1]).sum() / mass),
        beyond_10km_fraction=float(cols[r > 10000].sum() / mass),
        beyond_50km_fraction=float(cols[r > 50000].sum() / mass),
        centre_from_source_km=[
            float((m - xy).real / 1000),
            float((m - xy).imag / 1000),
        ],
        column_L1_vs_steady=float(abs(cols - ref).sum() / norm),
        column_overlap_vs_steady=float(np.minimum(cols / mass, ref / norm).sum()),
        cells_s_m3=receptors,
    )


def simulate(a, cc, rr, c, geo, area, vol, day, site):
    from diagnostics import field

    centre = CENTRES[day]
    case_id = f"{day}-{site}-{a.variant}-{a.dt}"
    cache = a.work / case_id
    cache.mkdir(exist_ok=True, parents=True)
    reference = a.conditioned / f"tracer-{day}-{site}-wrf"
    meta = rr.read(reference / "input.json")
    record = rr.read(cc / f"Conditioning/data/{day}-{site}-conditioned.json")
    for k in ("nut", "phi", "U"):
        if digest(reference / "0" / k) != record["native_input_sha256"][k]:
            raise ValueError(
                f"{case_id}: {k} differs from the accepted transport field"
            )
    stored = reference / "120/T"
    if digest(stored) != record["snapshots"][-1]["field_sha256"]:
        raise ValueError("Initial state differs from the accepted steady field")
    original = a.base_geometry.ids
    scalar = field(stored.read_text(), "internalField", original.size)[original]
    ref = (scalar * vol[:, :, :13]).sum(axis=-1)
    import boundary_layer

    change = boundary_layer.fields(a, geo, reference)
    motion = (
        Transfer(a, geo, vol, reference, meta, site) if a.variant in MOVING else None
    )
    xy = complex(*record["source_xy_m"])
    stats = []
    tag = a.variant == "tag" or a.variant.endswith("_tag")
    held = a.variant in ("stationary", "stationary_tag", "pbl_fixed_tag")
    carrier = a.variant.removesuffix("_tag")
    if carrier not in CARRIERS and a.variant not in ANALYSES:
        carrier = "regional"
    if a.variant in ELEVATED:
        carrier = "elevated"
    if a.variant == "pbl_levels_tag":
        carrier = "icon_levels"
    initial = reference / "0/T" if tag else stored
    mark = cache / "current-T"
    restart = cache / "restart.json"
    if restart.is_file():
        state = rr.read(restart)
        if (
            state["id"] != case_id
            or state["sha_next"] != digest(mark)
            or state["sha_source"] != digest(reference / "0/source")
        ):
            raise ValueError(f"Inconsistent restart for {case_id}")
        stats = state["hours"]
        for offset, prior in enumerate(stats):
            previous = centre - 6 + offset
            key = f"{day:02d}-{previous:02d}"
            expected = (
                digest(reference / "0/phi")
                if held
                else rr.read(a.sequence / carrier / (key + ".json"))["projection"][
                    "sha256"
                ]["phi"]
            )
            if (
                prior["utc"] != stamp(day, previous)
                or prior["phi_sha256"] != expected
                or (motion and prior["handoff"]["release_sha256"] != motion.hash)
                or prior["output_sha256"] != digest(cache / (key + ".npz"))
            ):
                raise ValueError(f"{case_id} {key} time, flux or result changed")
        initial = mark
    for hour in range(centre - 6 + len(stats), centre + 6):
        label = f"{day:02d}-{hour:02d}"
        # A concurrent export can reserve a large temporary file. Keep the
        # checkpoint and let the file system settle before allocating again.
        for _ in range(24):
            if (
                shutil.disk_usage(cache).free
                >= max(1536, int(os.environ.get("TRACER_RESERVE_MIB", "2150")))
                * 1024**2
            ):
                break
            import time

            time.sleep(5.0)
        else:
            raise OSError("Restorable pause before advancing the next hour")
        print(case_id, stamp(day, hour), flush=True)
        with tempfile.TemporaryDirectory(dir=cache) as tmp:
            case = Path(tmp)
            case_setup(
                case,
                reference,
                (a.mesh / "wind-5/constant/polyMesh").resolve(),
                a.dt,
                a.variant,
                initial,
            )
            extra = {}
            if change:
                extra = change(case, label)
                extra.update(nut_sha256=digest(case / "0/nut"))
                if not motion:
                    extra["source_sha256"] = digest(case / "0/source")
            if held:
                (case / "0/phi").symlink_to((reference / "0/phi").resolve())
            else:
                q = a.sequence / carrier
                wind = rr.read(q / (label + ".json"))
                if wind["utc"] != stamp(day, hour) or wind["carrier"] != carrier:
                    raise ValueError("Wrong transport time or carrier")
                with (
                    gzip.open(q / (label + ".phi.gz"), "rb") as src,
                    (case / "0/phi").open("wb") as target,
                ):
                    shutil.copyfileobj(src, target)
                if digest(case / "0/phi") != wind["projection"]["sha256"]["phi"]:
                    raise ValueError("Archived flux does not match projection")
            if motion:
                extra.update(motion.install(case, label, digest(case / "0/phi")))
            log = cache / (label + ".log")
            c.run_solver("hourlyTracer", case, str(log))
            b = ledger(log, a.dt)
            if stats:
                np.testing.assert_allclose(
                    stats[-1]["budget"]["final_s"],
                    b["initial_s"],
                    rtol=2e-11,
                    atol=1e-8,
                )
            else:
                np.testing.assert_allclose(
                    0 if tag else ref.sum(), b["initial_s"], rtol=2e-11, atol=1e-8
                )
            row = dict(
                utc=stamp(day, hour),
                phi_sha256=digest(case / "0/phi"),
                budget=b,
                **extra,
            )
            arrays = {}
            # Keep the instrument layer separately. This preserves existing column
            # hashes and permits arbitrary samples without another 3D solve.
            bottom = {}
            for key, filename, check in (
                ("mean", "timeMean", "mean_s"),
                ("end", "T", "final_s"),
            ):
                phi = field(
                    (case / "3600" / filename).read_text(), "internalField", rr.N
                )[geo.ids]
                columns = (phi * vol).sum(axis=-1)
                np.testing.assert_allclose(
                    columns.sum(), b[check], rtol=1e-9, atol=1e-7
                )
                neg = float(-(np.minimum(phi, 0) * vol).sum() / columns.sum())
                row[key] = metrics(phi, columns, area, geo, cc, day, site, xy, ref)
                row[key]["negative_inventory_fraction"] = neg
                if neg > 1.0e-6:
                    raise ValueError(
                        f"Significant negative inventory in {case_id} at {label} ({key}): {neg}"
                    )
                arrays[key] = columns.astype("<f4")
                bottom[key] = phi[..., 0].astype("<f8")
                if (
                    key == "end"
                    and (
                        a.variant in CARRIERS
                        or a.variant in ANALYSES
                        or a.variant
                        in (
                            "tag",
                            "stationary_tag",
                            "icon_levels_tag",
                            "icon_surface_tag",
                            "anchor_tag",
                            "adaptive_tag",
                            "pbl_adaptive_tag",
                            "pbl_tag",
                            "elevated_tag",
                            "pbl_elevated_tag",
                            "pbl_levels_tag",
                        )
                    )
                    and a.dt == 60
                ):
                    arrays["volume"] = phi.astype("<f4")
            np.savez_compressed(cache / (label + ".npz"), **arrays)
            row["output_sha256"] = digest(cache / (label + ".npz"))
            np.savez_compressed(cache / (label + ".surface.npz"), **bottom)
            stats.append(row)
            nxt = case / "3600/T"
            update = dict(
                id=case_id,
                sha_next=digest(nxt),
                sha_source=digest(reference / "0/source"),
                hours=stats,
            )
            nxt.replace(mark)
            rr.save(cache / "next.json", update)
            (cache / "next.json").replace(restart)
            initial = mark
            print(
                "  closure %.2g, mass %.0f s, over sea %.2f%%, 10 km %.2f%%"
                % (
                    b["relative_hour_closure"],
                    b["final_s"],
                    row["end"]["sea_fraction"] * 100,
                    row["end"]["beyond_10km_fraction"] * 100,
                ),
                flush=True,
            )
    if len(stats) != 12:
        raise ValueError("Incomplete 12-hour run")
    summary = dict(
        id=case_id,
        day=day,
        site=site,
        variant=a.variant,
        step_s=a.dt,
        reference_case=record["case_id"],
        initial="zero tag" if tag else "steady reference",
        carrier="fixed" if held else carrier,
        source_sha256=None
        if motion
        else stats[0].get("source_sha256", digest(reference / "0/source")),
        injection_xy_m=None if motion else meta["injection_xy_m"],
        source_xy_m=meta["source_xy_m"],
        nut_sha256=(
            None
            if a.variant in DIAGNOSTIC
            else stats[0].get("nut_sha256", digest(reference / "0/nut"))
        ),
        **(
            {
                "grid": list(geo.ids.shape),
                "reference_source_sha256": digest(reference / "0/source"),
            }
            if (change or motion)
            else {}
        ),
        hours=stats,
    )
    dest = a.data / "runs" / (case_id + ".json")
    if a.replay:
        original = rr.read(dest)
        import json

        if original != json.loads(json.dumps(summary, allow_nan=False)):
            raise ValueError(f"{case_id} cannot reproduce prior result")
        for h in range(centre - 6, centre + 6):
            key = f"{day:02d}-{h:02d}"
            src = cache / (key + ".surface.npz")
            dst = a.replay / case_id / src.name
            if not src.is_file() or not (dst.parent / (key + ".npz")).is_file():
                raise ValueError(f"Missing original or rerun at {key}")
            if dst.exists():
                if digest(src) != digest(dst):
                    raise ValueError(f"Surface representation changed {key}")
            else:
                shutil.copyfile(src, dst)
    else:
        rr.save(dest, summary)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("project", "native", "conditioned", "sequence", "work", "data"):
        p.add_argument(key, type=lambda s: Path(s).resolve())
    p.add_argument("--days", type=int, nargs="+", default=[5, 8], choices=[5, 8])
    p.add_argument(
        "--sites",
        nargs="+",
        default=["ferrania", "cengio"],
        choices=["ferrania", "cengio"],
    )
    p.add_argument("--variant", choices=VARIANTS, default="regional")
    p.add_argument("--uppergrid", type=Path)
    p.add_argument("--mixing", type=Path)
    p.add_argument(
        "--replay",
        type=Path,
        help="Verify against existing run, exporting only new surface arrays to this original work directory.",
    )
    p.add_argument("--dt", type=int, choices=[10, 15, 20, 30, 60, 120], default=60)
    a = p.parse_args()
    if a.replay and a.work.resolve() == a.replay.resolve():
        raise ValueError("A replay needs separate scratch space")
    cc, rr, c, geo = setup(a.project, a.native)
    a.base_geometry = geo
    a.mesh = a.native
    import boundary_layer
    import upper_grid

    if a.variant in ELEVATED:
        if not a.uppergrid:
            raise ValueError("Supply the extended grid")
        a.mesh = a.uppergrid.resolve()
        geo = upper_grid.geometry(c, rr, a.mesh)
        if a.variant == "elevated_tag":
            a.patches = boundary_layer.patch_extension(
                a.native / "wind-5/constant/polyMesh",
                a.mesh / "wind-5/constant/polyMesh",
                a.base_geometry.ids,
                geo.ids,
            )
    if a.variant in DIAGNOSTIC:
        a.km_table = rr.read(a.data / "mixing.json")
    a.owner = (
        boundary_layer.addressing(a.mesh / "wind-5/constant/polyMesh")
        if a.variant in DIAGNOSTIC
        else None
    )
    import reader_fields
    from diagnostics import field

    area = reader_fields.coastal_fractions(cc / "data/marine-mask.png")
    vol = field((a.mesh / "wind-5/0/V").read_text(), "internalField", rr.N)[geo.ids]
    for day in a.days:
        for site in a.sites:
            simulate(a, cc, rr, c, geo, area, vol, day, site)


if __name__ == "__main__":
    main()
