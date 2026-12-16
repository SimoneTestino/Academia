"""Heated near-field ensemble. Only profiles with stable, forward, conserved flux enter the response curve."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import numpy as np


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def command(folder, name, *args, suffix=""):
    log = folder / ("log." + name + suffix)
    env = os.environ.copy()
    if "WIND_FOAM_LIBRARY_PATH" in env:
        env["DYLD_LIBRARY_PATH"] = env["WIND_FOAM_LIBRARY_PATH"]
    with log.open("wb") as target:
        q = subprocess.run(
            [name, *args], cwd=folder, env=env, stdout=target, stderr=subprocess.STDOUT
        )
    if q.returncode:
        raise RuntimeError(
            f"{name} status {q.returncode}: {log.read_text(errors='replace')[-700:]}"
        )
    return log


def one_sample(heat, steps, n, log, capture=None):
    import stack_transfer as st
    from diagnostics import field, native_centres, patches

    s = log.read_text()
    if not s.rstrip().endswith("End") or f"Time = {steps}\n" not in s:
        raise ValueError(f"Missing carrier output {steps}")
    last = s.rsplit(f"Time = {steps}\n", 1)[1].split("\nTime = ", 1)[0]
    residuals = {}
    for k, v in re.findall(r"Solving for (\w+), Initial residual = ([\d.eE+-]+)", last):
        residuals[k] = max(residuals.get(k, 0), float(v))
    if not {"Ux", "Uy", "Uz", "h", "epsilon", "k", "p_rgh"}.issubset(residuals):
        raise ValueError("Missing residual trace")
    folder = heat / str(steps)
    boundary = (heat / "constant/polyMesh/boundary").read_text()
    sides = {
        p: int(nf) for p, nf in re.findall(r"(\w+)\s*\{[^}]*?nFaces\s+(\d+);", boundary)
    }
    b = patches((folder / "phi").read_text().split("boundaryField", 1)[1])
    flux = {p: float(field(b[p], "value", count).sum()) for p, count in sides.items()}
    incoming = -sum(min(v, 0) for v in flux.values())
    velocity = native_centres(folder / "U", n)
    temp = field((folder / "T").read_text(), "internalField", n)
    if not np.isfinite(velocity).all() or not np.isfinite(temp).all() or incoming <= 0:
        raise ValueError("Invalid carrier solution")
    with tempfile.TemporaryDirectory(dir=heat.parent) as tmp:
        tracer = Path(tmp) / "tracer"
        st.setup(heat, tracer, steps)
        command(tracer, "valleyTransport")
        path = Path(tmp) / "profile.json"
        st.measure(tracer, path, signed_diagnostic=True)
        profiles = json.loads(path.read_bytes())
        for component, fingerprint in profiles["source_sha256"].items():
            if sha(folder / component) != fingerprint:
                raise ValueError("Tracer did not use this carrier")
        a, r = profiles["records"]
        if capture:
            # Capture only the current iteration, keeping the native cell order.
            # Geometry remains reconstructible from the verified mesh dictionary.
            xyz = native_centres(heat / "0/C", n)
            tracer_final = field((tracer / "70/T").read_text(), "internalField", n)
            if not np.isfinite(tracer_final).all() or not np.isfinite(xyz).all():
                raise ValueError("Invalid near-field snapshot")
            np.savez_compressed(
                capture,
                xyz=xyz.astype("f4"),
                velocity=velocity.astype("f4"),
                temperature_K=temp.astype("f4"),
                fraction=tracer_final.astype("f4"),
                iteration=steps,
            )
        drift = abs(a["mean_agl_m"] - r["mean_agl_m"])
        f = np.array(r["flux_fraction"])
        high = float(
            f[
                np.array(r["height_m"])
                >= 0.8
                * json.loads((heat / "geometry.json").read_bytes())["domain_m"][2][1]
            ].sum()
        )
        return (
            dict(
                iteration=steps,
                initial_residuals=residuals,
                air_imbalance=sum(flux.values()) / incoming,
                boundary_kg_s=flux,
                negative_band_fraction=float(-np.minimum(0, f).sum()),
                near_lid_fraction=high,
                flux_drift_m=drift,
                plane=r,
                carrier_sha256=profiles["source_sha256"],
            ),
            velocity,
            temp,
        )


def compare(current, previous):
    a, u, t = current
    b, v, s = previous
    p, q = a["plane"], b["plane"]
    np.testing.assert_array_equal(p["height_m"], q["height_m"])
    drift = abs(p["mean_agl_m"] - q["mean_agl_m"])
    dist = float(np.abs(np.array(p["flux_fraction"]) - q["flux_fraction"]).sum())
    a.update(
        change_measurement_height_m=drift,
        change_fraction_l1=dist,
        cell_rms_u_m_s=float(np.sqrt(((u - v) ** 2).sum(axis=-1).mean())),
        cell_rms_T_K=float(np.sqrt(((t - s) ** 2).mean())),
    )
    checks = dict(
        air_closure=abs(a["air_imbalance"]) < 1e-5,
        transport_closure=abs(p["boundary_relative_error"]) < 1e-3,
        flux_section=abs(p["plane_relative_error"]) < 0.01,
        signed_bands=a["negative_band_fraction"] < 1e-8,
        finite_top=abs(a["near_lid_fraction"]) < 0.01,
        tracer_drift=a["flux_drift_m"] < 0.05,
        carrier_drift=drift < 1 and dist < 0.02,
        local_velocity=a["cell_rms_u_m_s"] < 0.1,
        local_temperature=a["cell_rms_T_K"] < 0.2,
        equation=max(a["initial_residuals"].values()) < 1.0e-3,
    )
    a["checks"] = checks
    return all(checks.values())


def sweep(args, speed):
    import case

    suffix = f"{'fine' if args.fine else 'coarse'}-{300 if args.low else 800}-{speed:g}"
    if args.damped:
        suffix += "-damped"
    target = args.out / (suffix + ".json")
    if target.exists():
        r = json.loads(target.read_bytes())
        if (
            r["speed_m_s"] != speed
            or r["configuration"] != suffix
            or r["generator"] != sha(Path(case.__file__))
        ):
            raise ValueError("Unexpected response curve cache")
        return
    if (
        shutil.disk_usage(args.work).free
        < max(1840, int(os.environ.get("STACK_RESERVE_MIB", "2366"))) * 1024**2
    ):
        raise OSError("Insufficient space to solve another configuration")
    print(suffix, flush=True)
    with tempfile.TemporaryDirectory(dir=args.work, prefix=suffix + "-") as tmp:
        heat = Path(tmp) / "flow"
        case.generate(heat, 800, not args.fine, speed, not args.low)
        if args.damped:
            path = heat / "system/fvSolution"
            original = path.read_text()
            revised = original.replace(
                "p_rgh 0.25; rho 0.5;", "p_rgh 0.13; rho 0.28;"
            ).replace(
                "U 0.50; h 0.50; k 0.45; epsilon 0.45;",
                "U 0.27; h 0.34; k 0.32; epsilon 0.32;",
            )
            if "p_rgh 0.13" not in revised or "U 0.27" not in revised:
                raise ValueError("Check relaxation factors in the source case")
            path.write_text(revised)
        command(heat, "blockMesh")
        mesh = command(heat, "checkMesh").read_text()
        if "Mesh OK." not in mesh:
            raise ValueError("Mesh check failed")
        n = int(re.search(r"cells:\s+(\d+)\b", mesh)[1])
        command(heat, "postProcess", "-func", "writeCellCentres", "-time", "0")
        case.initialise(heat)
        control = heat / "system/controlDict"
        studies = []
        good = False
        r = dict(
            configuration=suffix,
            speed_m_s=speed,
            cells=n,
            mesh=sha(heat / "constant/polyMesh/points"),
            geometry=json.loads((heat / "geometry.json").read_bytes()),
            generator=sha(Path(case.__file__)),
            input_files={
                str(f.relative_to(heat)): sha(f)
                for d in ("0", "system", "constant")
                for f in (heat / d).iterdir()
                if f.is_file()
            },
            records=studies,
        )
        previous = None
        log = command(heat, "buoyantSimpleFoam", suffix="800")
        for steps in (400, 800, 1600, 3200):
            if steps > 800:
                text = control.read_text()
                text = re.sub(r"endTime \d+;", f"endTime {steps};", text)
                text = re.sub(
                    r"writeInterval \d+;", f"writeInterval {steps // 2};", text
                )
                control.write_text(text)
                log = command(heat, "buoyantSimpleFoam", suffix=str(steps))
            now = one_sample(
                heat,
                steps,
                n,
                log,
                args.fields / (suffix + ".npz") if args.fields else None,
            )
            row = now[0]
            studies.append(row)
            good = previous is not None and compare(now, previous)
            print(
                suffix,
                steps,
                round(row["plane"]["mean_agl_m"], 2),
                [k for k, v in row.get("checks", {}).items() if not v],
                flush=True,
            )
            if good:
                break
            previous = now
        r["passed"] = good
        if args.fields:
            r["field_sha256"] = sha(args.fields / (suffix + ".npz"))
        interim = target.with_suffix(".tmp")
        interim.write_text(json.dumps(r, allow_nan=False, indent=2) + "\n")
        interim.replace(target)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertion checks in stack_transfer.")
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("project", "work", "out"):
        p.add_argument(k, type=lambda x: Path(x).resolve())
    p.add_argument("--fine", action="store_true")
    p.add_argument(
        "--fields",
        type=lambda x: Path(x).resolve(),
        help="Optional directory for final centre values.",
    )
    p.add_argument("--low", action="store_true")
    p.add_argument(
        "--damped",
        action="store_true",
        help="Stronger SIMPLE under-relaxation. Keep the same acceptance tests.",
    )
    p.add_argument("--speeds", nargs="+", type=float, required=True)
    args = p.parse_args()
    if args.fields:
        args.fields.mkdir(exist_ok=True, parents=True)
    args.work.mkdir(exist_ok=True, parents=True)
    args.out.mkdir(exist_ok=True, parents=True)
    sys.path[:0] = [
        str(args.project / "Thermal/Industrial_Crosswind/scripts"),
        str(args.project / "Transport/December_Valley/scripts"),
    ]
    for speed in args.speeds:
        sweep(args, speed)
