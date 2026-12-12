"""Repeat the top-boundary sensitivity with the held-out carrier for each release."""

import argparse
import hashlib
from pathlib import Path
import sys

import numpy as np


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("project", "work", "data"):
        cli.add_argument(key, type=lambda s: Path(s).resolve())
    cli.add_argument("--solve", action="store_true")
    args = cli.parse_args()
    sys.path.insert(0, str(args.project / "Transport/Coastal_December/scripts"))
    import regional_results as rr
    import lid_check

    rr.modules(args.project)
    from diagnostics import inspect
    from reader_fields import receptor_cells
    from diagnostics import field, patches

    work = args.work
    internal = work / "wind-5/constant/polyMesh"
    owner, neighbour = (
        lid_check.labels(internal / key) for key in ("owner", "neighbour")
    )
    boundary = patches((internal / "boundary").read_text())
    _, order = rr.grid(work / "wind-5")
    layer = np.empty(rr.N, dtype=int)
    layer[order] = np.arange(rr.NZ)
    idx = np.where(layer[neighbour] != layer[owner[: len(neighbour)]])[0]
    checked = {}
    for day in ("5", "8"):
        for site in ("ferrania", "cengio"):
            key = f"{day}-{site}-conditioned"
            template = f"{day}-{site}-wrf"
            if args.solve:
                print("Upper boundary test", key, flush=True)
                lid_check.make_variant(work, day, site, 0)
            ref, alt = work / f"tracer-{template}", work / f"lid-0-{template}"
            for rel in (
                "0/U",
                "0/phi",
                "0/nut",
                "0/source",
                "0/C",
                "0/V",
                "0/T",
                "system/fvSchemes",
                "system/fvSolution",
            ):
                if (
                    hashlib.sha256((ref / rel).read_bytes()).digest()
                    != hashlib.sha256((alt / rel).read_bytes()).digest()
                ):
                    raise ValueError(f"{key}: changed input {rel}")
            a = rr.read(args.data / f"{key}.json")
            b = inspect(alt, 1, rr.N)
            ca, cb = np.asarray(a["columns"]), np.asarray(b["columns"])
            tests = {}
            for name, model, case in (
                ("primary", a, ref),
                ("zero_lid_diffusion", b, alt),
            ):
                snap = model["snapshots"][-1]
                flux = lid_check.layer_flux(
                    case, boundary, owner, neighbour, idx, layer, rr.NX * rr.NY
                )[0][-1]
                np.testing.assert_allclose(
                    snap["net_tracer_flux_per_patch"]["top"],
                    flux["net_total"],
                    atol=1e-10,
                )
                if name == "zero_lid_diffusion" and abs(flux["net_diffusion"]) > 1e-9:
                    raise ValueError("Upper diffusive contribution is present")
                if (
                    abs(snap["steady_relative_global_imbalance"]) > 1e-3
                    or snap["relative_L1_change_since_previous_write"] > 1e-3
                    or snap["negative_cells"]
                ):
                    raise ValueError(f"{key}: numerical closure or positivity failed")
                scalar = field((case / "120/T").read_text(), "internalField", rr.N)[
                    order
                ]
                cells = receptor_cells(
                    args.project / "Transport/December_Valley/data", day, site, scalar
                )
                tests[name] = dict(
                    air_flux_sha256=hashlib.sha256(
                        (case / "0/phi").read_bytes()
                    ).hexdigest(),
                    tracer_sha256=snap["field_sha256"],
                    lid=flux,
                    net_tracer_flux_per_patch=snap["net_tracer_flux_per_patch"],
                    closure=snap["steady_relative_global_imbalance"],
                    drift=snap["relative_L1_change_since_previous_write"],
                    negative_cells=snap["negative_cells"],
                    receptor_cells=cells,
                )
            tests.update(
                inventory_ratio=float(cb.sum() / ca.sum()),
                relative_column_l1=float(abs(cb - ca).sum() / ca.sum()),
            )
            checked[key] = tests
            print(
                key,
                tests["primary"]["lid"]["net_total"],
                tests["zero_lid_diffusion"]["lid"]["net_total"],
                tests["relative_column_l1"],
            )
    rr.save(args.data / "lid-check.json", checked)


if __name__ == "__main__":
    main()
