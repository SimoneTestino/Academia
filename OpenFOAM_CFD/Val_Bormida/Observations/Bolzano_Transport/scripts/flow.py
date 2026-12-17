"""Wind reconstruction for the Bolzano release, without SF6 observations."""

import csv
import io
import re
import subprocess
from collections import defaultdict
from datetime import datetime
from zipfile import ZipFile

import basin as b
import numpy as np
from basin import ensure

INPUT = {
    "series.zip": "31a4b795bbaa37074b326aaa83ac9687d7be13032e41f4a96ea3d343a4cdb1c4",
    "original.zip": "cf8724c928a356cfd784c8dc157eb495a7dad1d4253cc53c95899dec5a00233a",
}
TURB_LENGTH = 50.0
VERSION = 1
HYPOTHESES = ("literal", "quarter", "aligned")


def weather(a):
    from compare import load_day

    for name, dig in INPUT.items():
        ensure(b.sha(a.archives / name) == dig, "Unexpected " + name)
    stations, records, _, _ = load_day(a.archives)
    donors = {}
    for k, (lat, lon, height) in stations.items():
        p = complex(*b.MAP(lon, lat))
        if b.BBOX[0] < p.real < b.BBOX[2] and b.BBOX[1] < p.imag < b.BBOX[3]:
            donors[k] = (p, height)
    ensure(len(donors) == 5, "Station survey")
    with ZipFile(a.archives / "original.zip") as z:
        f = io.StringIO(z.read("OriginalFiles/BTEX_SODAR.dat").decode())
    wind = defaultdict(list)
    energy = defaultdict(list)
    for r in csv.DictReader(f, delimiter="\t"):
        t = datetime.fromisoformat(r["DataTime"])
        if not b.START <= t <= b.END:
            continue
        quality = lambda s: r[s + "[QCC]"] in {"10", "11"}
        if not quality("U") or not quality("V"):
            continue
        z = float(r["Alt."]) - b.BASE
        wind[t].append((z, complex(float(r["U"]), float(r["V"]))))
        if not quality("W") or not all(r["sig" + k] for k in "UVW"):
            continue
        sd = np.array([float(r["sig" + k]) for k in "UVW"])
        ensure(sd.min() >= 0 and sd.max() < 20, "Invalid variance")
        energy[t].append((z, float(0.5 * np.dot(sd, sd))))
    table = {}
    with ZipFile(a.archives / "series.zip") as z:
        f = io.StringIO(
            z.read("datasets/BTEX_TempProfiler.tab").decode().split("*/\n", 1)[1]
        )
    rows = csv.reader(f, delimiter="\t")
    levels = np.array([float(re.search(r"at (\d+) m", k)[1]) for k in next(rows)[3:]])
    ensure(
        levels[0] == 250 and levels[-1] == 1250 and (np.diff(levels) == 50).all(),
        "Temperature levels",
    )
    for row in rows:
        t = datetime.fromisoformat(row[2])
        if not b.START <= t <= b.END:
            continue
        table[t] = np.array(row[3:], float) + 273.15
    ensure(
        set(wind) == set(energy) == {b.climate(i) for i in range(0, b.STEPS + 1, 3)}
        and set(table) == {b.climate(i) for i in range(b.STEPS + 1)},
        "Incomplete meteorological profile",
    )
    for s in [wind, energy]:
        for t, profile in s.items():
            z, v = map(np.asarray, zip(*sorted(profile)))
            ensure(
                len(z) >= 2 and np.diff(z).min() > 0 and np.isfinite(v).all(),
                "Profile level ambiguity",
            )
            s[t] = (z, v)
    return donors, records, wind, energy, levels - b.BASE, table


def interpolate(s, z, i, kind):
    j = i - i % 3
    a = np.interp(z, *s[b.climate(j)])
    d = np.interp(z, *s[b.climate(j + 3)])
    f = 1 if kind == "block" else (i - j + 0.5) / 3
    return (1 - f) * a + f * d


def t_profile(met, i):
    v, q = met[4:]
    t = (q[b.climate(i)] + q[b.climate(i + 1)]) / 2
    ensure(t.min() > 230 and t.max() < 315, "Unsupported air temperature")
    n = np.sqrt(np.maximum(0, (np.gradient(t, v) + 9.80665 / 1005.0) * 9.80665 / t))
    return v, t, n


def model_k(met, z, i, kind):
    v, t, n = t_profile(met, i)
    N = np.interp(z, v, n)
    e = interpolate(met[3], z, i, kind)
    u = np.sqrt(e)
    L = np.minimum(TURB_LENGTH, np.minimum(0.4 * z, 0.76 * u / np.maximum(1.0e-10, N)))
    K = 0.1 * (1 + 2 * L / TURB_LENGTH) * L * u
    ensure(K.min() > 0 and K.max() < 1000, "K limits")
    return K


def inputs(met, g, i, kind):
    from condition import DISTANCE, HEIGHT, TERRAIN

    site, records, w, _, _, _ = met
    target = b.climate(i + 1)
    raw = interpolate(w, g.z, i, kind)
    # The 10 m reference is in the constant continuation below the lowest valid gate.
    datum = interpolate(w, 10.0, i, kind)
    donors = []
    increments = np.zeros_like(g.xy)
    weights = np.ones_like(g.xy.real)
    for code, (p, height) in sorted(site.items()):
        r = records[target].get(code)
        if r is None or kind == "column":
            continue
        obs = complex(*r)
        if 0 < abs(obs) < 0.5 - 1.0e-10:
            continue
        W = np.exp(
            -0.5
            * ((abs(g.xy - p) / DISTANCE) ** 2 + ((g.terrain - height) / TERRAIN) ** 2)
        )
        weights += W
        increments += W * (obs - datum)
        donors.append(code)
    fix = increments / weights
    uv = (raw + fix[..., None] * np.exp(-np.maximum(g.z - 10.0, 0) / HEIGHT)) * g.rot[
        ..., None
    ]
    u = np.stack([uv.real, uv.imag, np.zeros_like(uv.real)], axis=-1)
    k = model_k(met, g.z, i, kind)
    return (
        u,
        k,
        dict(
            end=target.isoformat(),
            donors=donors,
            max_weight=float(1 - 1 / weights.max()),
            min_weight=float(1 - 1 / weights.min()),
            K_span=[float(k.min()), float(k.max())],
        ),
    )


def layer(g, vector, point, z):
    uv = vector[..., 0] + 1j * vector[..., 1]
    return np.interp(z, b.interp(g, g.z, point), b.interp(g, uv, point))


def measure(met, i, g, velocity):
    # Return diagnostic errors at the forced locations, kept apart from the tracer score.
    surface, records = met[:2]
    stat = {}
    for s, (p, h) in sorted(surface.items()):
        r = records[b.climate(i + 1)].get(s)
        if not r:
            continue
        uv = layer(g, velocity, p, 10) / b.interp(g, g.rot, p)
        x = complex(*r)
        stat[s] = dict(
            vector=float(abs(uv - x)),
            absolute=float(abs(abs(uv) - abs(x))),
            height_residual=float(b.interp(g, g.terrain, p) - h),
        )
    return stat


def project(g, u):
    f = np.empty((g.ids.size, 3), float)
    f[g.ids] = u
    ensure(f.itemsize == 8 and np.isfinite(f).all(), "Input")
    proc = subprocess.run(
        ["terrainPanel", "-case", str(g.case)],
        env=b.env(),
        input=f.tobytes(),
        capture_output=True,
        timeout=240,
    )
    log, sep, payload = proc.stdout.partition(b"PANEL-DP-BEGIN\n")
    if proc.returncode or not sep:
        raise RuntimeError(
            proc.stderr[-450:].decode(errors="replace")
            + log[-450:].decode(errors="replace")
        )
    text = log.decode()
    n, m = map(int, re.search(r"^panelDimensions (\d+) (\d+)", text, re.M).groups())
    ensure(n == len(f) and len(payload) == 8 * (4 * n + m), "Incomplete native field")
    arr = np.frombuffer(payload, dtype=np.float64)
    vel = arr[: 3 * n].reshape(-1, 3)
    phi = arr[4 * n :]
    div = arr[3 * n : 4 * n]
    ensure(np.isfinite(arr).all(), "Non-finite projection")
    flux = {
        p: float(y)
        for p, x, y in re.findall(r"^boundaryFlux (\w+) (\S+) (\S+)", text, re.M)
    }
    ensure(len(flux) == 6 and abs(flux["ground"]) < 1.0e-4, "Boundary condition failed")
    ratio = abs(sum(flux.values())) / sum(map(abs, flux.values()))
    peak = float(np.max(abs(div)))
    mean = float(np.average(abs(div[g.ids]), weights=g.vol))
    ensure(
        ratio < 1.0e-8 and peak < 1.0e-7 and mean < 1.0e-10,
        f"Closure {ratio} max div {peak} mean {mean}",
    )
    proof = dict(
        max_abs_div=peak,
        mean_abs_div=mean,
        closure=ratio,
        hashes={
            "import": b.digest(f.tobytes()),
            "U": b.digest(vel.tobytes()),
            "phi": b.digest(phi.tobytes()),
        },
    )
    return vel[g.ids], phi, proof


def tag(a, kind):
    return kind + "-" + str(a.dx)


def location(a, i, kind):
    return a.work / tag(a, kind) / ("%02d.npz" % i)


def footprint(a, kind):
    return b.OUT / ("wind-" + tag(a, kind) + ".json")


def assemble(a, g, met, i, kind):
    path = location(a, i, kind)
    path.parent.mkdir(exist_ok=True, parents=True)
    inpath = path.with_suffix(".json")
    if kind in HYPOTHESES:
        from jet import inject

        u, K, diag = inputs(met, g, i, "block")
        u, diag["jet"] = inject(a, g, i, u, kind)
    else:
        u, K, diag = inputs(met, g, i, kind)
    if inpath.is_file():
        saved = b.read(inpath)
        with np.load(path) as old:
            ensure(
                b.digest(old["phi"].tobytes()) == saved["hashes"]["phi"]
                and b.digest(old["K"].tobytes()) == saved["K_sha"],
                "Restart checksum",
            )
        check = np.empty((g.ids.size, 3))
        check[g.ids] = u
        ensure(
            saved["version"] == VERSION
            and saved["hashes"]["import"] == b.digest(check.tobytes())
            and saved["K_sha"] == b.digest(K.tobytes())
            and all(saved[k] == v for k, v in diag.items()),
            "Different forcing",
        )
        return saved
    vel, phi, proof = project(g, u)
    stack = layer(g, vel, b.STACK, 60.0)
    p = path.with_suffix(".part")
    with p.open("wb") as f:
        np.savez_compressed(f, phi=phi, K=K)
    p.replace(path)
    record = dict(
        **proof,
        **diag,
        K_sha=b.digest(K.tobytes()),
        version=VERSION,
        errors=measure(met, i, g, vel),
        stack=[float(stack.real), float(stack.imag)],
    )
    b.save(inpath, record)
    print(
        tag(a, kind),
        diag["end"],
        "closure %.2g, mean div %.2g" % (record["closure"], record["mean_abs_div"]),
        flush=True,
    )
    return record


if __name__ == "__main__":
    p = b.arg()
    p.add_argument(
        "--kinds",
        nargs="+",
        choices=["surface", "column", "block", *HYPOTHESES],
        default=["surface"],
    )
    p.add_argument("--pilot", action="store_true")
    a = b.prepare(p.parse_args())
    b.activate(a.project)
    met = weather(a)
    g = b.grid(a)
    for k in a.kinds:
        if a.pilot:
            for i in [0, 33]:
                assemble(a, g, met, i, k)
            continue
        surface = [assemble(a, g, met, i, k) for i in range(b.STEPS)]
        dist = {}
        for code in met[0]:
            r = [item["errors"][code] for item in surface if code in item["errors"]]
            dist[code] = dict(
                n=len(r),
                vector_mae=float(np.mean([v["vector"] for v in r])),
                speed_mae=float(np.mean([v["absolute"] for v in r])),
                height_offset=r[0]["height_residual"],
                forcing_intervals=sum(code in item["donors"] for item in surface),
            )
        out = dict(
            archives=INPUT,
            method=k,
            spacing=a.dx,
            mesh=b.read(b.OUT / ("mesh-" + str(a.dx) + ".json"))["mesh"],
            stations=dist,
            intervals=[
                {j: v for j, v in item.items() if j != "errors"} for item in surface
            ],
        )
        dest = footprint(a, k)
        if a.write:
            b.save(dest, out)
        ensure(b.read(dest) == out, "Published projections differ")
        print("Checked", tag(a, k), len(surface), flush=True)
