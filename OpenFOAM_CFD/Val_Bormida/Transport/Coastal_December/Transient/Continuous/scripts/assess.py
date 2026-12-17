"""Audit all continuous histories and compare them on identical receptors and clocks.

No historical concentration, unobserved background or forecast is synthesised here.
The 0.001 reporting threshold applies to unstable ratios, never to the raw data.
"""

import argparse
import hashlib
import json
from collections import Counter

import numpy as np
from window import COUNT, HERE, ROOT, read, require, save, slots, utc

DATA = HERE / "data"
TIMES = slots()
FLOOR = 0.001
FIELDS = ("regional", "L")
SITES = ("ferrania", "cengio")
WINDOWS = {"5": (50, 62), "8": (125, 137)}
CASES = dict(
    history=(0, COUNT, 60),
    window=(48, COUNT, 60),
    day5=(*WINDOWS["5"], 60),
    day8=(*WINDOWS["8"], 60),
    half5=(*WINDOWS["5"], 30),
    half8=(*WINDOWS["8"], 30),
)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def direct(q):
    return digest(
        (
            json.dumps(
                q,
                ensure_ascii=False,
                allow_nan=False,
                sort_keys=True,
                separators=(",", ":"),
            )
            + "\n"
        ).encode()
    )


def divide(x, y):
    return float(x / y) if y >= FLOOR else None


def validate(data, proj, hand, registry, site, field, test):
    spec = data["config"]
    rows = data["hours"]
    swapped = test == "crossed"
    release = next(k for k in FIELDS if k != field) if swapped else field
    require(spec.get("release_field", field) == release, "Injection identity")
    start, stop, dt = CASES["history" if swapped else test]
    require(
        (spec["start"], spec["stop"], spec["dt"]) == (start, stop, dt)
        and spec["registry"] == registry
        and len(rows) == stop - start
        and (spec["site"], spec["field"], spec["test"]) == (site, field, test),
        "Run definition",
    )
    last = 0.0
    totals = Counter()
    for i, r in enumerate(rows, start):
        instant = utc(TIMES[i])
        tag = TIMES[i].strftime("%d-%H")
        q = hand[tag]
        p = proj[i]
        h = q["cases"][field]
        m = q["cases"][release]["sites"][site]
        require(
            p["utc"] == r["utc"] == q["utc"] == instant
            and r["handoff_sha256"] == direct(q),
            "Clock error",
        )
        require(
            r["phi"] == h["phi"] == p["cases"][field]["sha256"]["phi"]
            and p["met"]["sha256"] == q["met_sha256"],
            "Wind or mixing changed",
        )
        require(
            spec["stack_xy_m"] == m["source_xy_m"]
            and r["mode"] == m["profile"]["kind"]
            and r["issue"] == m["issue"]
            and r["mixing"] == "diagnostic",
            "Wrong release",
        )
        require(
            r["plan_centroid_displacement_m"] < 1.0e-5
            and r["subcentre_fraction"] < 0.1,
            "Unsupported handoff",
        )
        b = r["budget"]
        require(
            b["steps"] * b["dt_s"] == 3600
            and b["dt_s"] == dt
            and abs(b["source_per_s"] - 1) < 1.0e-9,
            "Time stepping",
        )
        require(
            b["max_step_abs_residual"] < 1.0e-6
            and abs(b["relative_hour_closure"]) < 1.0e-6
            and max(r[k]["negative_fraction"] for k in ("mean", "end")) < 1.0e-6,
            "Mass or sign",
        )
        require(
            abs(last - b["initial_s"]) <= max(1.0e-8, 2.0e-11 * last), "Lost checkpoint"
        )
        last = b["final_s"]
        totals.update(b["net_out_s"])
        require(
            len(r["cell"]) == len(r["patch"]) == 15
            and np.isfinite(r["cell"] + r["patch"]).all(),
            "Missing address",
        )
    mass = 3600 * len(rows)
    residual = (last + sum(totals.values())) / mass - 1
    require(
        abs(residual) < 1.0e-6 and abs(totals["ground"]) < 1.0e-6, "Overall closure"
    )
    end = rows[-1]["end"]
    return dict(
        total_hours=len(rows),
        relative_closure=residual,
        stored_fraction=last / mass,
        net_exits={k: v / mass for k, v in totals.items()},
        sea_fraction=end["sea_s"] / mass,
        coast_fraction=end["coast_s"] / mass,
        over_10_km=end["over_10km_s"] / mass,
        over_50_km=end["over_50km_s"] / mass,
        max_negative_mass_fraction=max(
            r[k]["negative_fraction"] for r in rows for k in ("mean", "end")
        ),
        max_co=max(r["budget"]["dt_max_Co"] for r in rows),
        modes=dict(Counter(r["mode"] for r in rows)),
        flags=dict(Counter(r["issue"] for r in rows if r["issue"])),
        max_mismatch_m=max(
            abs(r["represented_m"] - r["assigned_mean_agl_m"]) for r in rows
        ),
    )


def match(ref, run, start, stop, anchor):
    require(len(run) == stop - start, "Time match")
    for p, r in zip(ref[start - anchor : stop - anchor], run, strict=True):
        require(
            all(
                p[k] == r[k]
                for k in (
                    "utc",
                    "handoff_sha256",
                    "phi",
                    "nut",
                    "source",
                    "issue",
                    "mode",
                )
            ),
            "Operator mismatch at " + r["utc"],
        )
    e = max(
        q["budget"]["final_s"] - f["budget"]["final_s"]
        for f, q in zip(ref[start - anchor : stop - anchor], run, strict=True)
    )
    require(e < 1.0e-3, "Subtraction outside mass tolerance")
    return e


def bins(rows, k):
    return np.asarray([r[k] for r in rows], dtype=float)


def summary(vals):
    return vals.mean(axis=0).tolist()


def nox_scale(rows, tagged, half, station, index, flux):
    v = np.asarray(station["hourly_volume_factors"])
    require(v.size == len(rows) == len(tagged) == len(half) == 12, "Paired gases")
    factor = float(flux) / station["observed"] * 100

    def converted(group):
        tracer = float((v * bins(group, "cell")[:, index]).mean())
        return dict(
            cell_ug_m3=tracer,
            tracer_ug_m3=tracer * flux,
            fraction_percent=tracer * factor if tracer >= FLOOR else None,
        )

    return dict(
        observed_ug_m3=station["observed"],
        continuous=converted(rows),
        tagged=converted(tagged),
        half_step=converted(half),
    )


def effects(a, z, history, window, short, half, day, stations, nox):
    h, w = history[a:z], window[a - 48 : z - 48]
    match(history, short, a, z, 0)
    match(window, short, a, z, 48)
    # The 30 s numerical control has the same forcing, but is not an additive component.
    require(
        all(
            all(x[k] == v[k] for k in ("utc", "phi", "nut", "source"))
            for x, v in zip(short, half, strict=True)
        ),
        "Unpaired dt experiment",
    )
    result = {}
    for s in ("cell", "patch"):
        m, n, r, b = [bins(group, s) for group in (h, w, short, half)]
        current = m.mean(0)
        contribution = r.mean(0)
        result[s] = dict(
            continuous=current.tolist(),
            since_5=summary(n),
            tagged=contribution.tolist(),
            from_before_5=summary(m - n),
            from_before_window=summary(m - r),
            dt_30=summary(b),
            dt_delta=summary(b - r),
            earlier_fraction=[divide(x - y, x) for x, y in zip(current, contribution)],
            min_hourly_increment=float((m - r).min()),
        )
    result["attribution"] = dict(
        issued=dict(Counter(r["mode"] for r in h)),
        unresolved=sum(bool(r["issue"]) for r in h),
        stored_s_at_start=h[0]["budget"]["initial_s"],
        stored_s_from_before_window=h[-1]["budget"]["final_s"]
        - short[-1]["budget"]["final_s"],
    )
    q = nox["model_rate_g_s"]
    z0 = nox["days"][day]
    require(
        len(z0) == 3 and list(z0) == [r["id"] for r in stations[:3]],
        "Unmatched air episodes",
    )
    for s in stations[:3]:
        require(s["main"]["cell"] == z0[s["id"]]["cell"], "Address mismatch")
    result["NOx_scale"] = {
        s: nox_scale(h, short, half, z0[s], idx, q) for idx, s in enumerate(z0)
    }
    return result


def pair(stations, site, field, registry, proj, hand, nox):
    audit = {}
    groups = {}
    for k in CASES:
        ref = "-".join((site, field, k))
        data = read(DATA / "runs" / (ref + ".json"))
        audit[k] = validate(data, proj, hand, registry, site, field, k)
        groups[k] = data["hours"]
    history, window = groups["history"], groups["window"]
    match(history, window, 48, COUNT, 0)
    a = {}
    for key in ("cell", "patch"):
        m, n = bins(history, key)[48:], bins(window, key)
        a[key] = dict(
            continuous=summary(m),
            since_5=summary(n),
            difference=summary(m - n),
            pre_5_fraction=[divide(x - y, x) for x, y in zip(m.mean(0), n.mean(0))],
            peak=m.max(0).tolist(),
            peak_index=(m.argmax(0) + 48).tolist(),
            daily=m.reshape(4, 24, 15).mean(axis=1).tolist(),
            daily_earlier_delta=(m - n).reshape(4, 24, 15).mean(axis=1).tolist(),
        )
    days = {
        d: effects(
            i,
            j,
            history,
            window,
            groups["day" + d],
            groups["half" + d],
            d,
            stations,
            nox,
        )
        for d, (i, j) in WINDOWS.items()
    }
    return dict(audit=audit, last_96=a, episodes=days)


def contrast(A, B):
    x, y = np.array(A), np.array(B)
    return dict(
        delta_ferrania_minus_cengio=(x - y).tolist(),
        higher=[
            "below_floor"
            if max(a, b) < FLOOR
            else "comparable"
            if abs(a - b) < FLOOR
            else "ferrania"
            if a > b
            else "cengio"
            for a, b in zip(x, y)
        ],
    )


def assemble():
    path = ROOT / "stations.json"
    registry = digest(path.read_bytes())
    stations = read(path)["sites"]
    nit = HERE.parent / (
        "Nitrogen" if (HERE.parent / "Nitrogen").is_dir() else "nitrogen"
    )
    nox = read(nit / "data/comparison.json")
    proj = read(DATA / "projections.json")["hours"]
    hand = read(DATA / "handoff.json")
    require(
        len(proj) == len(hand) == COUNT
        and all(r["L_max_check_m_s"] < 1.0e-5 for r in proj),
        "Wind coverage",
    )
    all_methods = {}
    for field in FIELDS:
        results = {
            site: pair(stations, site, field, registry, proj, hand, nox)
            for site in SITES
        }
        compare = {}
        for s in ("cell", "patch"):
            series = [r["last_96"][s] for r in results.values()]
            compare[s] = {
                "last_96": {
                    k: contrast(*[u[k] for u in series])
                    for k in ("continuous", "since_5")
                }
            }
            for d in WINDOWS:
                data = [r["episodes"][d][s] for r in results.values()]
                compare[s][d] = {
                    k: contrast(*[u[k] for u in data])
                    for k in ("continuous", "since_5", "tagged", "dt_30")
                }
        all_methods[field] = dict(sites=results, comparison=compare)
    return dict(
        floor=FLOOR,
        stations=[r["id"] for r in stations],
        NOx_rate_g_s=nox["model_rate_g_s"],
        scale="µg/m³ for a continuous 1 g/s passive tracer, except NOx_scale",
        windows=WINDOWS,
        utc=[utc(t) for t in TIMES],
        methods=all_methods,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    out = assemble()
    path = DATA / "assessment.json"
    if a.write:
        save(path, out)
    require(
        json.loads(json.dumps(out, allow_nan=False)) == read(path), "Assessment changed"
    )
    for field, r in out["methods"].items():
        for site, y in r["sites"].items():
            print(field, site, "96 h", y["last_96"]["cell"]["continuous"][:3])
            for d, t in y["episodes"].items():
                print(
                    d,
                    "Bragno",
                    t["cell"]["continuous"][1],
                    t["cell"]["earlier_fraction"][1],
                )
