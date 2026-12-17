"""Station-denial skill for projected fields. No individual station records exported."""

import argparse
import hashlib
import json
from datetime import timedelta
from pathlib import Path

import numpy as np
from panel import HERE, METHODS, SITES, calendar, encode, install, read, require, save
from prior import digest
from projection_panel import check_ref
from reconstruct import split_utc, vectors

CALM = 0.5
LIMIT = 0.20
NAMES = ("Dego–Girini", "Colle di Cadibona", "Savona–Istituto Nautico")


def meteorological(s, d):
    return -1j * s * np.exp(-1j * np.deg2rad(d))


def count(x):
    return int(np.count_nonzero(x))


def avg(x):
    return float(np.mean(x)) if np.size(x) else None


def hit(s, x):
    return (s > 0) & (abs(x - s) <= LIMIT * s + 1e-12)


def skill(s, x):
    require(
        s.shape == x.shape and np.all(s >= 0) and np.isfinite(x).all(), "Unpaired speed"
    )
    e = x - s
    calm, alarm = s < CALM, x < CALM
    return dict(
        n=len(s),
        obs=avg(s),
        calc=avg(x),
        bias=avg(e),
        mae=avg(abs(e)),
        rmse=float(np.sqrt(avg(e**2))) if len(s) else None,
        nmae=float(np.sum(abs(e)) / np.sum(s)) if s.sum() > 0 else None,
        within20=count(hit(s, x)),
        nonzero=count(s > 0),
        calm=count(calm),
        hits=count(alarm & calm),
        miss=count(~alarm & calm),
        false=count(alarm & ~calm),
    )


def angular(x, o):
    return abs(np.angle(x * np.conj(o), deg=True))


def compare(s, d, methods, mask):
    """Report scalar scores even when bearing is unavailable.
    Give the vector norm on *observed* resolved intervals (an estimated calm is
    an error there) as well as a common-set angle and norm for all alternatives.
    """
    obs = meteorological(s, d)
    admitted = mask & np.isfinite(s)
    vector = admitted & (s >= CALM) & np.isfinite(obs)
    circle = vector.copy()
    for vec in methods.values():
        require(np.isfinite(vec[admitted]).all(), "No model-specific omissions")
        circle &= abs(vec) >= CALM
    rows = {}
    for k, vec in methods.items():
        mag = abs(vec)
        ok = vector & (mag >= CALM)
        e = abs(vec - obs)
        rows[k] = dict(
            **skill(s[admitted], mag[admitted]),
            vector_mae=avg(e[vector]),
            common_vector=avg(e[circle]),
            direction_deg=avg(angular(vec[circle], obs[circle])),
            resolved_pair=count(ok),
            pair_deg=avg(angular(vec[ok], obs[ok])),
        )
    return dict(
        slots=count(mask),
        with_speed=count(admitted),
        with_vector=count(vector),
        common_direction=count(circle),
        scores=rows,
    )


def skill_set(speed, bearing, methods, flag):
    unit = np.broadcast_to(flag.reshape(-1, 1), speed.shape)
    out = {"all": compare(speed, bearing, methods, unit)}
    for j, k in enumerate(SITES):
        out[k] = compare(speed, bearing, methods, unit & (np.arange(len(SITES)) == j))
    return out


def paired_daily(speed, bearing, methods, times):
    days = [t.strftime("%Y-%m-%d") for t in times]
    rows = []
    for day in sorted(set(days)):
        sel = np.array(days) == day
        require(count(sel) == 24, "Partial validation day")
        result = skill_set(speed, bearing, methods, sel)
        for k, r in result.items():
            src = r["scores"]

            def delta(a, b):
                return a - b if a is not None and b is not None else None

            sums = {}
            for name in ("S", "H", "L"):
                for ref in ("P",) if name == "S" else ("P", "S"):
                    sums[name + "-" + ref] = [
                        delta(src[name][field], src[ref][field])
                        for field in ("nmae", "vector_mae", "direction_deg")
                    ]
            rows.append(
                [day, k, r["with_speed"], r["with_vector"], r["common_direction"], sums]
            )
    return rows


def sensitivity(records, field):
    # Mean change of horizontal velocity (m/s) at the two fixed source positions.
    src = {
        k: np.asarray([r["cases"][k]["after"]["stack_grid"][field] for r in records])
        for k in METHODS
    }
    return {
        k + "-" + b: np.mean(np.linalg.norm(src[k] - src[b], axis=2), axis=0).tolist()
        for k, b in [("S", "P"), ("H", "S"), ("L", "S")]
    }


def trend(records):
    out = {}
    for k in ("H", "L"):
        samples = np.array(
            [r["cases"][k]["surface_difference_from_S"] for r in records]
        )
        require((samples[:, :, 0] == samples[0, :, 0]).all(), "Distance masks changed")
        out[k + "-S"] = dict(
            cells=samples[0, :, 0].astype(int).tolist(),
            mean=samples[:, :, 1].mean(axis=0).tolist(),
            mean_hourly_p95=samples[:, :, 2].mean(axis=0).tolist(),
        )
    return out


def validate(a, dates, panel):
    prior = read(a.data / "prior.json")
    require(
        tuple(prior["targets"]) == SITES and prior["hours"] == len(dates),
        "Different source panel",
    )
    for k, target in prior["sha256_f64"].items():
        require(digest(panel[k]) == target, "Corrupt station panel")
    for k in SITES:
        for period in prior["origin"][k]:
            admitted = [
                t for t in dates if t.strftime("%Y-%m") == period["excluded_from"][:7]
            ]
            require(
                len(admitted) == period["hours"]
                and admitted[0].isoformat() + "Z" >= period["excluded_from"],
                "Chronology",
            )
    require(
        len(set(panel["sites"])) == 19
        and panel["utc"].tolist() == [d.isoformat() + "Z" for d in dates],
        "Dates",
    )
    profiles = read(a.data / "profiles.json")
    keys = {r["key"] for r in profiles}
    trace = {}
    for n in {r["chunk"] for r in profiles} - {0}:
        part = {r["key"]: r["digest"] for r in profiles if r["chunk"] in (n, 0)}
        require(set(part) == keys, "Missing pressure series")
        trace[n] = hashlib.sha256(json.dumps(part, sort_keys=True).encode()).hexdigest()
    old = {
        r["utc"]: r
        for d in (5, 8)
        for r in read(HERE.parent / "data" / f"wind-{d}-icon_levels.json")
    }
    require(len(old) == 24, "December reference")
    records = []
    comparison = {}
    direct = []
    resolved = set(SITES)
    mask = np.array([s not in resolved for s in panel["sites"]])
    for i, t in enumerate(dates):
        slug = t.strftime("%Y%m%d-%H")
        if a.episodes and panel["utc"][i] not in old:
            continue
        r = read(a.stage / "evaluation" / (slug + ".json"))
        require(
            r["utc"] == panel["utc"][i]
            and set(r["cases"]) == set(METHODS)
            and len(r["sources"]) == 2,
            "Layout",
        )
        for t0, receipt in zip([t, t + timedelta(hours=1)], r["sources"]):
            n, offset = split_utc(t0)
            require(
                receipt["index"] == n
                and receipt["offset"] == offset
                and receipt["digest"] == trace[n],
                "Wrong forcing",
            )
        used = set(r["cases"]["S"]["used"])
        admitted = set(
            panel["sites"][
                mask & (panel["speed"][i] >= CALM) & np.isfinite(panel["bearing"][i])
            ]
        )
        require(used and used <= admitted and not used & resolved, "Data leakage")
        for k, c in r["cases"].items():
            require(
                set(c["used"]) == (used if k != "P" else set()), "Unpaired stations"
            )
            require(
                c["max_abs_div"] < 1e-7
                and c["mean_abs_div"] < 1e-10
                and c["closure"] < 1e-8,
                "Conservation",
            )
            require(
                c.get("local_estimator") == (k if k in ("H", "L") else None),
                "Estimator type",
            )
        if r["utc"] in old:
            err = check_ref(a, slug, r)
            require(err is not None and set(err) == set(METHODS), "Missing comparison")
            comparison[slug] = err
            original = read(a.stage / "fields" / (slug + ".json"))["cases"]["P"][
                "sha256"
            ]
            require(
                original == old[r["utc"]]["projection"]["sha256"],
                "Direct pressure replay",
            )
            direct.append(original)
        records.append(r)
    require(len(direct) == 24, "Incomplete controls")
    return records, comparison, old


def run(a):
    install(a.project)
    all_dates = calendar()
    with np.load(a.stage / "panel.npz", allow_pickle=False) as p:
        panel = dict(p)
    records, errors, old = validate(a, all_dates, panel)
    chosen = np.array([not a.episodes or t.isoformat() + "Z" in old for t in all_dates])
    dates = [d for d, active in zip(all_dates, chosen) if active]
    idx = [panel["sites"].tolist().index(s) for s in SITES]
    s = panel["speed"][chosen][:, idx]
    d = panel["bearing"][chosen][:, idx]
    t = np.ones(len(s), bool)

    def frame(moment):
        return {
            k: vectors(np.array([r["cases"][k][moment]["stations"] for r in records]))
            for k in METHODS
        }

    methods = frame("after")
    main = skill_set(s, d, methods, t)
    for k, r in main.items():
        print(
            k,
            r["with_speed"],
            r["common_direction"],
            " ".join(
                f"{m} {z['nmae']:.4f} {z['direction_deg']:.2f} {z['hits']}/{z['calm']} F{z['false']}"
                for m, z in r["scores"].items()
            ),
        )
    if a.episodes:
        return
    in_old = np.array([r["utc"] in old for r in records])
    ext = skill_set(
        s, d, {**methods, **{"local_" + k: vectors(panel[k]) for k in ("H", "L")}}, t
    )
    lag = panel["previous_speed"]
    prior = {}
    for key, sel in [
        ("all", np.ones(s.shape, bool)),
        *(
            (code, np.broadcast_to(np.arange(3) == j, s.shape))
            for j, code in enumerate(SITES)
        ),
    ]:
        common = sel & np.isfinite(lag) & np.isfinite(s)
        prior[key] = {
            k: skill(s[common], abs(v[common]))
            for k, v in dict(previous=lag, **methods).items()
        }
    output = dict(
        registered=dict(zip(SITES, NAMES)),
        hours=len(s),
        main=main,
        comparable_to_local=ext,
        prior_baseline=prior,
        before=skill_set(s, d, frame("before"), t),
        months={
            str(m): skill_set(s, d, methods, np.array([v.month == m for v in dates]))
            for m in sorted(set(v.month for v in dates))
        },
        december_events=skill_set(s, d, methods, in_old),
        other_hours=skill_set(s, d, methods, ~in_old),
        paired_days=paired_daily(s, d, methods, dates),
        influence=dict(
            surface=trend(records),
            at_sources={k: sensitivity(records, k) for k in ("10", "60")},
        ),
        controls=dict(
            hours=len(errors),
            direct_error=max(
                float(y) for e in errors.values() for dif in e.values() for y in dif
            ),
            peaks={
                k: max(r["cases"][m][k] for m in METHODS for r in records)
                for k in ("max_abs_div", "mean_abs_div", "closure")
            },
        ),
    )
    ledger = {
        r["utc"]: dict(
            P=r["cases"]["P"]["hashes"],
            used=r["cases"]["S"]["used"],
            packet=hashlib.sha256(encode(r)).hexdigest(),
        )
        for r in records
    }
    for name, payload in (
        ("replication", errors),
        ("checksums", ledger),
        ("performance", output),
    ):
        path = a.data / (name + ".json")
        if a.write:
            save(path, payload)
        require(read(path) == payload, "Changed " + name)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("stage", type=Path)
    p.add_argument("--data", type=Path, default=HERE / "data")
    for k in ("episodes", "write"):
        p.add_argument("--" + k, action="store_true")
    run(p.parse_args())
