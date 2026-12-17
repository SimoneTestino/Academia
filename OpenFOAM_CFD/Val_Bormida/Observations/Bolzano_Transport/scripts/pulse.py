"""Conservative, separately tagged Bolzano pulses using registered OpenFOAM fields."""

import re
import shutil
import subprocess
import tempfile
from types import SimpleNamespace

import basin as b
import flow
import numpy as np
from basin import ensure

CASES = {
    "surface": ("surface", 1.0, 15.0, True, True),
    "half_K": ("surface", 0.5, 15.0, True, True),
    "double_K": ("surface", 2.0, 15.0, True, True),
    "half_dt": ("surface", 1.0, 7.5, True, True),
    "alone": ("surface", 1.0, 15.0, True, False),
    "base": ("surface", 1.0, 15.0, False, True),
    "column": ("column", 1.0, 15.0, True, True),
    "block_half_dt": ("block", 1.0, 7.5, True, True),
    "block_alone": ("block", 1.0, 15.0, True, False),
    "block": ("block", 1.0, 15.0, True, True),
}
INITIAL = tuple(CASES)
CASES["outlet"] = ("block", 1.0, 15.0, True, True)
CASES.update({k: (k, 1.0, 15.0, True, True) for k in flow.HYPOTHESES})
VERSION = 1


def pulse(i, dt, full):
    # Hours measured from 07:00 local standard time (UTC+1).
    t = i * b.SEG + dt * np.arange(round(b.SEG / dt))
    inside = lambda x, y: ((t >= x) & (t < y)).astype(float)
    q = inside(20700, 26100) * (450 / 5400)
    if full:
        q += inside(0, 3600) * (150 / 3600)
    return q


def transfer(profiles, met, g, i, record, rise, measured=None):
    import plume_rise as pr
    from moving_source import distribute

    uv = complex(*record["stack"])
    speed = abs(uv)
    v, temp, freq = flow.t_profile(met, i)
    air = float(np.interp(60.0, v, temp))
    n = float(np.interp(60.0, v, freq))
    x = b.STACK
    z = 60.0
    d = dict(
        height_m=[z], fraction=[1.0], kind="straight" if not rise else "unresolved"
    )
    if rise and speed >= 0.5:
        x += pr.SECTION * uv / speed
        if measured is None:
            fm, fb = pr.flux(air, velocity=7.9 if i < 33 else 7.8)
        else:
            from outlet import operating

            fm, fb = pr.flux(air, **operating(i, measured, pr.RAD))
        dz = pr.free(speed, fm, fb)
        if n > 1.0e-6:
            # There is no measured u*. Do not use the friction-dependent neutral cap.
            choices = pr.stable(speed, fm, fb, n, ust=1.0)
            del choices["neutral"]
            dz = min(dz, *choices.values())
        d = pr.blend(profiles, speed, {"mean_agl_m": 60.0 + dz})
        if measured is not None:
            ensure(
                d["kind"] == "rise_only",
                "Measured outlet outside this sensitivity design",
            )
    geo = SimpleNamespace(x=g.x, y=g.y, agl=g.z, xy=g.xy)
    src, proof = distribute(geo, g.vol, (x.real, x.imag), d["height_m"], d["fraction"])
    return src, dict(kind=d["kind"], **proof)


def setup(case, g, dt):
    from solve import write

    (case / "0").mkdir()
    (case / "system").mkdir()
    (case / "constant").mkdir()
    (case / "constant/polyMesh").symlink_to(g.case.resolve() / "constant/polyMesh")
    patches = ("west", "east", "south", "north", "top", "ground")
    bc = " ".join(
        k
        + " {type "
        + (
            "zeroGradient;"
            if k == "ground"
            else "inletOutlet; inletValue uniform 0; value uniform 0;"
        )
        + "}"
        for k in patches
    )
    write(
        case,
        "0/T",
        "dimensions [1 -3 0 0 0 0 0]; internalField uniform 0; boundaryField {"
        + bc
        + "}",
        "volScalarField",
    )
    kbc = " ".join(k + " {type zeroGradient;}" for k in patches)
    write(
        case,
        "0/K",
        "dimensions [0 2 -1 0 0 0 0]; internalField uniform 0.001; boundaryField {"
        + kbc
        + "}",
        "volScalarField",
    )
    write(
        case,
        "system/fvSchemes",
        "ddtSchemes {default Euler;} gradSchemes {default Gauss linear;} divSchemes {default none; div(phi,T) Gauss upwind;} laplacianSchemes {default Gauss linear uncorrected;} interpolationSchemes {default linear;} snGradSchemes {default uncorrected;} fluxRequired { default no; T; }",
    )
    write(
        case,
        "system/fvSolution",
        "solvers { T {solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0.;} }",
    )
    ctl = (
        "application basinPulse;startFrom startTime;startTime 0;stopAt endTime;endTime 600;deltaT "
        + str(dt)
        + ";writeControl timeStep;writeInterval 1000;writeFormat ascii;writePrecision 14;writeCompression off;runTimeModifiable no;"
    )
    write(case, "system/controlDict", ctl)


def native(g, x):
    y = np.empty(g.ids.size, dtype=np.float64)
    y[g.ids] = x
    return y


def advance(case, g, index, phi, x, K, src, rates, dt):
    data = b"".join(y.tobytes() for y in (phi, x, native(g, K), native(g, src), rates))
    proc = subprocess.run(
        ["basinPulse", "-case", str(case)],
        env=b.env(),
        capture_output=True,
        timeout=540,
        input=data,
    )
    raw, sep, payload = proc.stdout.partition(b"BTEX-DP-BEGIN\n")
    if proc.returncode or not sep:
        raise RuntimeError(
            proc.stderr[-698:].decode(errors="replace")
            + raw[-476:].decode(errors="replace")
        )
    log = raw.decode()
    dt2, peak, avg, count, ncell = map(
        float, re.search(r"^flowCheck (.+)$", log, re.M)[1].split()
    )
    n = g.ids.size
    check = np.frombuffer(payload, dtype=np.float64)
    ensure(
        count == g.xy.size
        and ncell == n
        and dt == dt2
        and check.size == n + g.xy.size * len(rates),
        "Native arrays",
    )
    state = check[-n:].copy()
    ground = check[:-n].reshape(len(rates), g.xy.size)[:, index]
    metrics = np.array(
        [
            list(map(float, row.split()))
            for row in re.findall(r"^budget (.+)$", log, re.M)
        ]
    )
    name = ("ground", "west", "east", "south", "north", "top")
    flowrates = {
        k: np.array(
            list(map(float, re.findall(r"^boundaryRate " + k + r" (\S+)", log, re.M)))
        )
        for k in name
    }
    ensure(
        metrics.shape == (len(rates), 7)
        and np.isfinite(metrics).all()
        and np.isfinite(check).all(),
        "Budget",
    )
    ensure(sum(abs(flowrates["ground"])) < 1.0e-10, "Ground loss")
    residual = metrics[:, 4]
    np.testing.assert_allclose(
        metrics[:, 0], dt * np.arange(1, len(rates) + 1), rtol=0.0, atol=1.0e-9
    )
    np.testing.assert_allclose(
        metrics[:, 3], sum(flowrates.values()), rtol=0.0, atol=1.0e-12
    )
    np.testing.assert_allclose(metrics[1:, 1], metrics[:-1, 2], rtol=1.0e-12)
    np.testing.assert_allclose(
        metrics[0, 1], (x[g.ids] * g.vol).sum(), atol=1.0e-10, rtol=1.0e-8
    )
    np.testing.assert_allclose(
        metrics[-1, 2], (state[g.ids] * g.vol).sum(), atol=1.0e-10, rtol=1.0e-8
    )
    np.testing.assert_allclose(
        metrics[:, 2] - metrics[:, 1] + dt * (metrics[:, 3] - rates),
        dt * residual,
        rtol=0.0,
        atol=1.0e-10,
    )
    np.testing.assert_allclose(ground[-1], state[g.ids[..., 0]], rtol=0.0, atol=0.0)
    ensure(
        metrics[:, 5].min() >= -1.0e-15 and abs(residual).max() < 2.0e-8,
        "Scalar boundedness or closure",
    )
    outer = {k: float(v.sum() * dt) for k, v in flowrates.items()}
    row = dict(
        input_kg=float(rates.sum() * dt),
        before_kg=float(metrics[0, 1]),
        after_kg=float(metrics[-1, 2]),
        exit_kg=outer,
        residual_kg=float(np.sum(residual) * dt),
        max_abs_res_kg_s=float(np.max(abs(residual))),
        minimum=float(metrics[:, 5].min()),
        maximum=float(metrics[:, 6].max()),
        co_max=peak,
        co_volume_mean=avg,
        steps=len(rates),
        input_sha=b.digest(data),
        end_sha=b.digest(state.tobytes()),
        ground_sha=b.digest(ground.tobytes()),
    )
    return state, ground, row


def storage(a, test):
    return a.work / "tracer" / flow.tag(a, test)


def footprint(a, test):
    return b.OUT / ("pulse-" + flow.tag(a, test) + ".json")


def load_flux(a, field, i):
    p = flow.location(a, i, field)
    if not p.with_suffix(".json").exists():
        raise FileNotFoundError(p)
    record = b.read(p.with_suffix(".json"))
    with np.load(p) as loaded:
        phi, K = loaded["phi"], loaded["K"]
    ensure(
        record["version"] == flow.VERSION
        and record["hashes"]["phi"] == b.digest(phi.tobytes())
        and record["K_sha"] == b.digest(K.tobytes()),
        "Face or turbulence checksum",
    )
    return phi, K, record


def run(a, g, index, met, curves, test):
    field, factor, dt, rise, full = CASES[test]
    measured = None
    if test == "outlet":
        from outlet import records

        ensure(a.dx == 250 and not a.extend, "Single outlet domain")
        measured, _ = records(a.archives)
    root = storage(a, test)
    root.mkdir(exist_ok=True, parents=True)
    records = []
    x = np.zeros(g.ids.size)
    with tempfile.TemporaryDirectory(dir=a.work) as tmp:
        case = type(a.work)(tmp)
        setup(case, g, dt)
        for i in range(b.STEPS):
            path = root / ("%02d.npz" % i)
            info = path.with_suffix(".json")
            if info.is_file():
                record = b.read(info)
                ensure(
                    record["version"] == VERSION
                    and record["preceding"] == b.digest(x.tobytes()),
                    "History changed",
                )
                with np.load(path) as old:
                    x = old["end"]
                    ensure(
                        b.digest(x.tobytes()) == record["end_sha"]
                        and b.digest(old["ground"].tobytes()) == record["ground_sha"],
                        "Stored answer changed",
                    )
            elif (
                a.ready and not flow.location(a, i, field).with_suffix(".json").exists()
            ):
                print(test, i, "waiting for fields", flush=True)
                return
            else:
                ensure(
                    shutil.disk_usage(root).free > 4_300_000_000,
                    "Insufficient local space",
                )
                phi, K, obs = load_flux(a, field, i)
                src, where = transfer(curves, met, g, i, obs, rise, measured)
                before = b.digest(x.tobytes())
                rates = pulse(i, dt, full)
                x, ground, ledger = advance(
                    case, g, index, phi, x, K * factor, src, rates, dt
                )
                record = dict(
                    version=VERSION,
                    preceding=before,
                    time=obs["end"],
                    location=where,
                    phi=obs["hashes"]["phi"],
                    **ledger,
                )
                p = path.with_suffix(".part")
                with p.open("wb") as stream:
                    np.savez_compressed(stream, end=x, ground=ground)
                p.replace(path)
                b.save(info, record)
                print(
                    flow.tag(a, test),
                    obs["end"],
                    round(ledger["after_kg"], 4),
                    "kg",
                    flush=True,
                )
            records.append(record)
            if a.pilot:
                return
    signature = b.read(flow.footprint(a, field))
    ensure(
        [r["phi"] for r in records]
        == [r["hashes"]["phi"] for r in signature["intervals"]],
        "Incorrect registered flux",
    )
    total = sum(r["input_kg"] for r in records)
    residual = (
        total
        - records[-1]["after_kg"]
        - sum(sum(q["exit_kg"].values()) for q in records)
    )
    ensure(
        abs(residual) < 1.0e-6 * total and abs(total - (600 if full else 450)) < 1.0e-8,
        "Cumulative closure",
    )
    d = dict(
        test=test,
        resolution=a.dx,
        fields=field,
        dt=dt,
        K_factor=factor,
        input_kg=total,
        residual_kg=residual,
        peak_co=max(r["co_max"] for r in records),
        min_C=min(r["minimum"] for r in records),
        final_kg=records[-1]["after_kg"],
        intervals=records,
    )
    out = footprint(a, test)
    if a.write:
        b.save(out, d)
    ensure(b.read(out) == d, "Registered transport differs")
    print("Checked", flow.tag(a, test), "residual kg", residual, flush=True)


if __name__ == "__main__":
    p = b.arg()
    p.add_argument("--tests", nargs="+", choices=list(CASES), default=["surface"])
    p.add_argument("--pilot", action="store_true")
    p.add_argument("--ready", action="store_true")
    a = b.prepare(p.parse_args())
    base = b.activate(a.project)
    from boundary_layer import addressing
    from plume_rise import make_curve

    g = b.grid(a)
    owners = addressing(g.case / "constant/polyMesh")["ground"]
    index = np.full(g.ids.size, -1)
    index[owners] = np.arange(len(owners))
    index = index[g.ids[..., 0]]
    ensure(index.min() == 0 and len(np.unique(index)) == g.xy.size, "Ground order")
    met = flow.weather(a)
    curves = make_curve(base / "Transient/data/nearfield")
    for test in a.tests:
        run(a, g, index, met, curves, test)
