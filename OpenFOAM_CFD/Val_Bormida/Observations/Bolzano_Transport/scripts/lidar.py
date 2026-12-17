"""Independent, matched-altitude lidar check for the Bolzano block replay."""

import hashlib
import tarfile
from collections import Counter
from datetime import datetime
from zipfile import ZipFile

import basin as b
import flow
import numpy as np
from basin import ensure

LA, LO = 46.498192, 11.364963
LIDAR = complex(*b.MAP(LO, LA))
GATES = np.arange(335, 686, 10, dtype=float)
STEP = b.SEG
CLOCKS = ("ten", "thirty")


def cachepath(a):
    return a.work / "lidar-private.npz"


def load(a):
    ensure(
        b.sha(a.archives / "original.zip") == flow.INPUT["original.zip"],
        "Campaign archive signature",
    )
    count = np.zeros(b.STEPS, dtype=int)
    acq = np.zeros((b.STEPS, len(GATES)), dtype=int)
    accepted = np.zeros_like(acq)
    w = np.zeros_like(acq, dtype=complex)
    cnr = np.zeros_like(acq, dtype=float)
    power = np.zeros_like(acq)
    distribution = Counter()
    pairs = Counter()
    data = hashlib.sha256()
    previous = None
    seen = set()
    with (
        ZipFile(a.archives / "original.zip") as arch,
        arch.open("OriginalFiles/BTEX_WindLidar.dat.tar.gz") as source,
        tarfile.open(fileobj=source, mode="r|gz") as tar,
    ):
        item = next(iter(tar))
        ensure(item.isfile() and item.name == "BTEX_WindLidar.dat", "Doppler file")
        with tar.extractfile(item) as instrument:
            hdr = instrument.readline()
            data.update(hdr)
            ensure(
                hdr.decode().strip().split("\t")[2:]
                == [
                    "DataTime[UTC+1]",
                    "Alt.[mASL]",
                    "u[m/s]",
                    "v[m/s]",
                    "w[m/s]",
                    "CNR[dB]",
                ],
                "Instrument format",
            )
            for line in instrument:
                data.update(line)
                z = line.split(b"\t")
                if len(z) == 1 and not line.strip():
                    continue
                ensure(len(z) == 8, "Observation layout")
                at = z[2]
                if not b"2017-02-14T07:00:00" < at <= b"2017-02-14T18:00:00":
                    continue
                if previous != at:
                    ensure(previous is None or at > previous, "Lidar profile order")
                    previous = at
                    if seen:
                        distribution[len(seen)] += 1
                    seen = set()
                    point = complex(*b.MAP(float(z[1]), float(z[0])))
                    ensure(abs(point - LIDAR) < 1.0, "Lidar moved")
                    i = int(
                        (
                            (
                                datetime.fromisoformat(at.decode()) - b.START
                            ).total_seconds()
                            - 1.0e-6
                        )
                        // STEP
                    )
                    ensure(0 <= i < b.STEPS, "Lidar interval")
                    count[i] += 1
                alt = int(z[3])
                ensure(alt not in seen, "Duplicate lidar gate")
                seen.add(alt)
                if alt < GATES[0] or alt > GATES[-1]:
                    continue
                j = (alt - 335) // 10
                ensure(alt == GATES[j], "Unexpected lidar height")
                acq[i, j] += 1
                u, v, h = [x.strip() for x in (z[4], z[5], z[7])]
                pairs[(bool(u), bool(v), bool(h))] += 1
                if u and v:
                    q = complex(float(u), float(v))
                    ensure(np.isfinite(q) and abs(q) < 100.0, "Invalid lidar vector")
                    w[i, j] += q
                    accepted[i, j] += 1
                    if h:
                        m = float(h)
                        ensure(np.isfinite(m) and abs(m) < 200.0, "Invalid CNR")
                        cnr[i, j] += m
                        power[i, j] += 1
    distribution[len(seen)] += 1
    ensure(np.all(acq == count[:, None]), "Missing level slots")
    ensure(count.min() > 0, "Entire missing interval")
    w = w / np.maximum(1, accepted)
    cnr = cnr / np.maximum(1, power)
    print(
        "Profiles",
        int(count.sum()),
        count.min(),
        count.max(),
        "gates",
        distribution,
        "available",
        pairs,
        flush=True,
    )
    mask = accepted * 2 >= acq
    print(
        "Matched",
        mask.sum(),
        mask.size,
        "CNR means",
        np.quantile(cnr[(power > 0) & mask], [0, 0.1, 0.5, 0.9, 1]),
        flush=True,
    )
    np.savez_compressed(
        cachepath(a),
        wind=w,
        cnr=cnr,
        paired=accepted,
        profiles=count,
        level_count=acq,
        cnr_count=power,
        dat=data.hexdigest(),
    )


def replay(a):
    ensure(
        not a.extend and a.dx == 250,
        "Matched BTEX comparison uses the original 250 m grid",
    )
    b.activate(a.project)
    met = flow.weather(a)
    g = b.grid(a)
    at = a.work / "lidar-replay"
    at.mkdir(exist_ok=True)
    s = b.read(flow.footprint(a, "block"))["intervals"]
    ensure(len(s) == b.STEPS, "Wind ledger")
    floor = float(b.interp(g, g.terrain, LIDAR))
    rot = b.interp(g, g.rot, LIDAR)
    zstamp = b.interp(g, g.z, LIDAR) + floor
    ensure(
        np.all(np.diff(zstamp) > 0.0)
        and zstamp[0] <= GATES[0]
        and zstamp[-1] >= GATES[-1],
        "Outside mesh",
    )
    for i, control in enumerate(s):
        marker = at / f"{i:02}.npz"
        if marker.is_file() and not a.repeat:
            with np.load(marker) as f:
                ensure(
                    f["U"].item() == control["hashes"]["U"]
                    and f["phi"].item() == control["hashes"]["phi"],
                    "Cache mismatch",
                )
            continue
        j = i - i % 3 + 3
        height, wind = met[2][b.climate(j)]
        column = np.interp(GATES - b.BASE, height, wind)
        gate = (GATES - b.BASE >= height.min()) & (GATES - b.BASE <= height.max())
        u, K, diag = flow.inputs(met, g, i, "block")
        vel, _, proof = flow.project(g, u)
        ensure(
            proof["hashes"] == control["hashes"] and diag["end"] == control["end"],
            "Native field mismatch",
        )
        ensure(b.digest(K.tobytes()) == control["K_sha"], "Closure changed")

        def profile(x):
            xy = b.interp(g, x[..., 0] + 1j * x[..., 1], LIDAR) / rot
            return np.interp(GATES, zstamp, xy)

        levels = np.stack([column, profile(u), profile(vel)])
        if marker.exists():
            with np.load(marker) as f:
                np.testing.assert_array_equal(levels, f["model"])
                np.testing.assert_array_equal(f["inside"], gate)
        else:
            tmp = marker.with_suffix(".pending")
            with tmp.open("wb") as stream:
                np.savez_compressed(
                    stream, **proof["hashes"], inside=gate, model=levels, terrain=floor
                )
            tmp.replace(marker)
        print("Recovered", diag["end"], flush=True)


def mean(m):
    return float(np.mean(m)) if m.size else None


def masks(x):
    start = np.arange(len(x)) * b.STEPS * b.SEG / len(x)
    end = start + b.STEPS * b.SEG / len(x)
    return dict(
        all_intervals=np.ones(len(x), bool),
        first=(start >= 0) & (end <= 3600),
        second=(start >= 20700) & (end <= 26100),
    )


def metric(obs, model, admit):
    y = obs[admit]
    x = {k: a[admit] for k, a in model.items()}
    same = abs(y) >= 0.5
    for v in x.values():
        same &= abs(v) >= 0.5
    den = float(abs(y).sum())
    scores = {}
    for k, m in x.items():
        err = abs(m) - abs(y)
        angle = abs(np.angle(y[same] * np.conj(m[same]), deg=True))
        scores[k] = dict(
            modelled=mean(abs(m)),
            bias=mean(err),
            mae=mean(abs(err)),
            vector_mae=mean(abs(m - y)),
            nmae=float(abs(err).sum() / den) if den else None,
            angular_mae=mean(angle),
            within20=int(np.sum((abs(y) > 0) & (abs(err) <= abs(y) * 0.20 + 1.0e-12))),
        )
    return dict(
        n=len(y),
        nonzero=int((abs(y) > 0).sum()),
        directions=int(same.sum()),
        speed=mean(abs(y)),
        scores=scores,
    )


def compare(obs, model, keep, inside, cnr):
    choices = {
        k: metric(obs, model, keep & mask[:, None]) for k, mask in masks(obs).items()
    }
    choices["bracketed"] = metric(obs, model, keep & inside)
    choices["outer_extension"] = metric(obs, model, keep & ~inside)
    for k, s in {"to_435": GATES <= 435, "above_435": GATES > 435}.items():
        choices[k] = metric(obs, model, keep & s)
    # Descriptive power split at the median. No removal or CNR bias correction.
    level = float(np.median(cnr[keep]))
    choices["signal"] = {
        "median_of_gate_mean_dB": level,
        "lower": metric(obs, model, keep & (cnr < level)),
        "upper": metric(obs, model, keep & (cnr >= level)),
    }
    return choices


def reading(a):
    with np.load(cachepath(a)) as survey:
        obs = survey["wind"]
        paired = survey["paired"]
        level = survey["level_count"]
        cnr = survey["cnr"]
        count = survey["profiles"]
        ensure(
            np.all(paired == survey["cnr_count"]) and np.all(count[:, None] == level),
            "Power or gate count",
        )
        record = dict(
            dat_sha256=survey["dat"].item(),
            profiles=int(count.sum()),
            slots=int(level.sum()),
            pairs=int(paired.sum()),
            step_s=b.SEG,
            gate_m_asl=GATES.tolist(),
        )
    models = []
    control = b.read(flow.footprint(a, "block"))["intervals"]
    trace = hashlib.sha256()
    for i in range(b.STEPS):
        with np.load(a.work / "lidar-replay" / f"{i:02}.npz") as r:
            ensure(
                all(
                    control[i]["hashes"][k] == r[k].item()
                    for k in ("import", "U", "phi")
                ),
                "Wrong wind",
            )
            models.append((r["model"], r["inside"], float(r["terrain"].item())))
            trace.update(r["model"].astype("<c16").tobytes())
    terrain = models[0][2]
    ensure(all(h == terrain for v, g, h in models), "Terrain moved")
    raw = np.array([v for v, _, _ in models])
    valid = np.array([g for _, g, _ in models])
    ensure(
        raw.shape == (b.STEPS, 3, len(GATES)) and np.isfinite(raw).all(),
        "Data dimensions",
    )
    kinds = ["sodar", "surface_input", "projected"]
    keep = paired * 2 >= level
    ten = compare(
        obs, dict(zip(kinds, raw.transpose(1, 0, 2), strict=True)), keep, valid, cnr
    )

    def group(x):
        return x.reshape((-1, 3, *x.shape[1:]))

    # Equal-duration vector averages: require support in all three ten-minute intervals.
    clock = group(raw).mean(axis=1)
    thirty = compare(
        group(obs).mean(axis=1),
        dict(zip(kinds, clock.transpose(1, 0, 2), strict=True)),
        group(keep).all(axis=1),
        group(valid).all(axis=1),
        group(cnr).mean(axis=1),
    )
    return dict(
        source=record,
        profile_sha256=trace.hexdigest(),
        point=dict(
            latitude=LA, longitude=LO, altitude_m=267.0, modelled_terrain_m=terrain
        ),
        ten=ten,
        thirty=thirty,
    )


if __name__ == "__main__":
    p = b.arg()
    p.add_argument("--read", action="store_true")
    p.add_argument("--replay", action="store_true")
    p.add_argument("--repeat", action="store_true")
    a = b.prepare(p.parse_args())
    ensure(a.dx == 250 and not a.extend, "Use block control domain")
    if a.read:
        load(a)
    if a.replay:
        replay(a)
    out = reading(a)
    dest = b.OUT / "lidar.json"
    if a.write:
        b.save(dest, out)
    ensure(out == b.read(dest), "Lidar scores differ")
    for clock in CLOCKS:
        for period in ("all_intervals", "first", "second", "bracketed"):
            row = out[clock][period]
            print(
                clock,
                period,
                row["n"],
                [
                    (k, round(v["nmae"], 3), round(v["vector_mae"], 3))
                    for k, v in row["scores"].items()
                    if v["nmae"] is not None
                ],
            )
