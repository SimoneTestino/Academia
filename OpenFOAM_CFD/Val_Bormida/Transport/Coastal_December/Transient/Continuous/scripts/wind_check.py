"""Wind verification of the face-flux histories used by the six-day tracer experiment."""

import gzip
import hashlib
from datetime import datetime, timedelta

import numpy as np
from atmosphere_flow import ASSETS, SITES, args, pp, rc, tag
from geographical import general, points
from score import compare, skill
from window import install, read, require, save, slots, utc

FIELDS = ("regional", "L")
TIMES = slots()


def selections():
    x = np.arange(len(TIMES))
    return dict(
        all=x >= 0,
        after_spinup=x >= 48,
        episode_5=(x >= 50) & (x < 62),
        episode_8=(x >= 125) & (x < 137),
        **{str(i + 3): x // 24 == i for i in range(6)},
    )


def pointwise(s, d, models, keep):
    out = compare(s, d, models, keep)
    for k, m in out["scores"].items():
        require(
            m["hits"] + m["miss"] == m["calm"]
            and m["within20"] <= m["nonzero"] <= m["n"],
            "Metric accounting",
        )
        mask = keep & np.isfinite(s)
        val = np.abs(models[k][mask])
        actual = s[mask]
        if len(val):
            m["above"] = int((val > actual + 1e-8).sum())
            m["below"] = int((val < actual - 1e-8).sum())
            m["median_abs_m_s"] = float(np.median(abs(val - actual)))
            m["p90_abs_m_s"] = float(np.quantile(abs(val - actual), 0.9))
            if actual.sum() > 0:
                require(
                    abs(np.sum(abs(val - actual)) / np.sum(actual) - m["nmae"])
                    < 1.0e-10,
                    "Absolute error",
                )
    return out


def station_report(s, d, models):
    return {k: pointwise(s, d, models, mask) for k, mask in selections().items()}


def primary(b, idx, met, fields):
    result = {}
    for i, code in enumerate(SITES):
        k = met.index(code)
        j = b.codes[i]
        require(list(b.station)[j] == code, "Column index")
        z = b.panel["speed"][idx, j]
        w = b.panel["bearing"][idx, j]
        models = {m: v[:, k] for m, v in fields.items()}
        reference = b.panel["previous_speed"][idx, i]
        np.testing.assert_array_equal(reference[1:], z[:-1])
        result[code] = station_report(z, w, models)
        for label, flag in selections().items():
            mask = flag & np.isfinite(z) & np.isfinite(reference)
            result[code][label]["last_speed"] = dict(
                previous=skill(z[mask], reference[mask]),
                **{u: skill(z[mask], abs(col[mask])) for u, col in models.items()},
            )
    return result


def mazzucca(a, models, ref):
    # December labels are CET. Include both flanks of the interval for the clock check.
    p = a.cache / "mazzucca-opas.json"
    previous = read(
        a.project / "Transport/Coastal_December/WRF/Verification/data/valley.json"
    )
    require(
        hashlib.sha256(p.read_bytes()).hexdigest() == previous["sha256"],
        "OPAS bytes changed",
    )
    current = {}
    for row in read(p):
        key = datetime.strptime(
            row["STR_DATA_OSSERVAZIONE"], "%d-%m-%Y %H"
        ) - timedelta(hours=1)
        require(
            key not in current and row["NOME_STAZIONE"] == "SV-MAZZUCCA-MONTENOTTE",
            "Duplicate or wrong instrument",
        )
        s, d = row["VEL. VENTO"], row["DIR. VENTO"]
        v = [np.nan, np.nan]
        if row["VALIDAZIONE"] == "OPERATORE_PRIMO_LIVELLO" and s is not None:
            v[0] = float(s)
            require(0 <= v[0] < 100, "Speed")
            if d is not None:
                require(0 <= float(d) <= 360, "Direction")
                if v[0] >= 0.5 and float(d) > 0:
                    v[1] = float(d)
        current[key] = v
    overlap = 0
    for t in TIMES:
        if utc(t) in ref:
            ok = ref[utc(t)]
            target = np.array([ok["speed_m_s"], ok["from_deg"]], float)
            np.testing.assert_allclose(current[t], target, equal_nan=True)
            overlap += 1
    require(overlap > 90, "Missing OPAS cross-check")
    vals = np.asarray(
        [[current[t + timedelta(hours=i)] for t in TIMES] for i in (-1, 0, 1)]
    )
    report = station_report(*vals[1].T, models)
    keep = np.isfinite(vals[:, :, 0]).all(0)
    common = keep & np.isfinite(vals[:, :, 1]).all(0)
    for signal in models.values():
        common &= abs(signal) >= 0.5
    shifts = {}
    for i, v in enumerate(vals):
        shift = pointwise(v[:, 0], np.where(common, v[:, 1], np.nan), models, keep)
        shifts[str(i - 1)] = shift
    return dict(blocks=report, offset_hours=shifts, overlap=overlap)


def piedmont(a, register, fields, names):
    """The graph feeds report UTC point samples, unlike the tracer carrier means."""
    base = a.project / "Transport/Coastal_December/WRF/Network/data"
    doc = read(base / "piemonte.json")
    raw = doc["stations"]
    result = {}
    for code, site in register.items():
        require(
            site["anemometer_height_m"] == site["direction_height_m"] == 10,
            "Piedmont mast mismatch",
        )
        hours = dict(site["other_valid_utc_m_s_from_deg"])
        for t, x in raw[code]["hours"].items():
            require(t not in hours, "Repeated mark")
            hours[t] = [x["speed_m_s"], x["from_deg"]]
        v = np.asarray([hours.get(utc(t), [None, None]) for t in TIMES], float)
        s, d = v.T
        mask = np.isfinite(s)
        require(not mask[0] and mask.sum() > 0, "Cannot bracket a point mark")
        k = names.index(code)
        variants = {}
        for name, value in fields.items():
            this = value[:, k]
            last = np.r_[complex(np.nan, np.nan), this[:-1]]
            variants[name] = (this + last) / 2
            variants[name + "_before"] = last
            variants[name + "_after"] = this
        primary = {key: variants[key] for key in fields}
        result[code] = dict(
            point_utc=pointwise(s, d, primary, mask),
            alignment=pointwise(s, d, variants, mask),
            first_valid=utc(TIMES[np.flatnonzero(mask)[0]]),
            last_valid=utc(TIMES[np.flatnonzero(mask)[-1]]),
        )
    return result


def read_surface(a, b, loc):
    source = read(ASSETS / "projections.json")
    require(
        tuple(source["holdout"]) == SITES and len(source["hours"]) == 144,
        "Input identity",
    )
    fields = {k: [] for k in FIELDS}
    raw = []
    worst = 0.0
    aux = hashlib.sha256()
    for i, (t, r) in enumerate(zip(TIMES, source["hours"], strict=True)):
        stamp = utc(t)
        require(stamp == r["utc"], "Clock")
        raw.append(r["cases"])
        for key in FIELDS:
            row = r["cases"][key]
            require(
                row["utc"] == stamp and not set(row["used"]).intersection(SITES),
                "Holdout",
            )
            used = [list(b.station).index(s) for s in row["used"]]
            require(b.eligible[used].all(), "Within 1 km")
            base = a.work / key
            p = base / (tag(t) + ".npz")
            require(
                hashlib.sha256(p.read_bytes()).hexdigest() == row["met"],
                "Velocity bytes",
            )
            with gzip.open(base / (tag(t) + ".phi.gz"), "rb") as f:
                require(
                    hashlib.sha256(f.read()).hexdigest() == row["sha256"]["phi"],
                    "Face field changed",
                )
            with np.load(p) as arc:
                surface = arc["surface"].astype(float)
            require(
                surface.shape == (*b.geo.xy.shape, 1, 2) and np.isfinite(surface).all(),
                "Shape",
            )
            samples = np.array([b.geo.wind(surface, z) for z in loc])
            reference = rc.vectors(np.array(row["after"]["stations"]))
            err = float(np.max(abs(samples[b.codes] - reference)))
            require(err < 2.0e-6, "Post-projection velocity mismatch")
            worst = max(worst, err)
            aux.update(samples.astype("<c16").tobytes())
            # Use the double-precision native values at the three archived probes.
            samples[b.codes] = reference
            fields[key].append(samples)
    return (
        {k: np.asarray(v) for k, v in fields.items()},
        raw,
        dict(velocity_sha256=aux.hexdigest(), max_roundoff_m_s=worst),
    )


def pooled(b, idx, fields):
    s = b.panel["speed"][idx][:, b.codes]
    d = b.panel["bearing"][idx][:, b.codes]
    preds = {k: f[:, b.codes] for k, f in fields.items()}
    return {
        k: pointwise(s, d, preds, np.broadcast_to(flag[:, None], s.shape))
        for k, flag in selections().items()
    }


def main(a):
    install(a.project)
    b = pp.prepare(a)
    idx = np.array([b.dates.index(t) for t in TIMES])
    pie, _, maz, ref = general(a)
    stations = {**b.station, "1043": maz, **pie}
    names = list(stations)
    loc, registry = points(b, stations)
    require(
        min(abs(loc[len(b.station) :, None] - b.loc).ravel()) > b.c.CLEARANCE,
        "Proximity to donor",
    )
    fields, raw, proof = read_surface(a, b, loc)
    results = dict(
        verification=proof,
        locations=registry,
        primary=primary(b, idx, names, fields),
        pooled=pooled(b, idx, fields),
        piedmont=piedmont(a, pie, fields, names),
        mazzucca=mazzucca(
            a, {k: f[:, names.index("1043")] for k, f in fields.items()}, ref
        ),
    )
    out = ASSETS / "wind-check.json"
    if a.write:
        save(out, results)
    require(read(out) == results, "Results changed")
    for code, summary in dict(
        **results["primary"],
        Mazzucca=results["mazzucca"]["blocks"],
        pooled=results["pooled"],
    ).items():
        print(
            code,
            [
                (
                    k,
                    round(v["nmae"], 4),
                    round(v["bias"], 3),
                    v["hits"],
                    v["calm"],
                    v["false"],
                )
                for k, v in summary["all"]["scores"].items()
            ],
        )
    print(
        "Piedmont",
        len(pie),
        sum(v["point_utc"]["with_speed"] for v in results["piedmont"].values()),
    )


if __name__ == "__main__":
    main(args())
