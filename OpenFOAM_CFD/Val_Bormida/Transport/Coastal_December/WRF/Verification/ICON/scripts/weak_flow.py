"""Time-blocked checks at operating instruments. See WEAK_FLOW.md.

The thermal and network features here are diagnostics, not CFD boundary conditions.
No forecast scores are inferred from weather analyses and simultaneous observations.
"""

from pathlib import Path
from datetime import datetime, timezone
from zoneinfo import ZoneInfo
import argparse
import hashlib
import json
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from weak_inputs import F, hours
from get_icon import LAT, LON, read_checked, index, LOWER
from annual import spatial, weights, dates_as_blocks, daily_resample, pooled_days, read
from compare import PRIMARY, CALM, as_vec, metrics, mosaic, hourly

MODELS = ("wind", "thermal", "donors", "lagged")
# Fractions, leaves and weights fixed before the new acquisition.
PARAMS = dict(
    num_leaves=12,
    min_data_in_leaf=36,
    learning_rate=0.055,
    lambda_l2=1.0,
    seed=1601,
    feature_fraction=1.0,
    bagging_fraction=1.0,
    deterministic=True,
    force_col_wise=True,
    num_threads=1,
    verbosity=-1,
)


def read_panel(project, cache, data):
    coast = project / "Transport/Coastal_December"
    sites = read(coast / "WRF/Network/data/stations.json")["stations"]
    receipts = read(data / "weak-inputs.json")
    ts = hours()
    with np.load(cache / "additional/weak.npz") as a:
        if list(sites) != a["sites"].tolist() or a["t"].tolist() != [
            h.isoformat() + "Z" for h in ts[:-1]
        ]:
            raise ValueError("Panel alignment")
        s, d = a["speed"], a["direction"]
        for j, k in enumerate(sites):
            if (
                hashlib.sha256(
                    np.c_[s[:, j], d[:, j]].astype("<f8").tobytes()
                ).hexdigest()
                != receipts["stations"][k]["sha256"]
            ):
                raise ValueError("Instrument changed")
        if ((s < CALM) & np.isfinite(d)).any():
            raise ValueError("Calm with resolved direction")
    with np.load(coast / "data/mesh.npz") as r:
        h = r["ground_m"].astype(float)
        plane = (h[:-1, :-1] + h[:-1, 1:] + h[1:, :-1] + h[1:, 1:]) * 0.25
        g = RegularGridInterpolator((r["y_m"], r["x_m"]), plane)
        xy = np.array([(r["x_m"], r["y_m"]) for r in sites.values()])
        z = g(xy[:, ::-1])
    return sites, (s, d), weights(list(sites), xy, z), ts


def thermals(ts, sites, cache, data):
    xy = np.array([[r["latitude"], r["longitude"]] for r in sites.values()])
    idx = np.array([int((t - datetime(1970, 1, 1)).total_seconds() / 3600) for t in ts])
    points = np.full((len(F), len(ts), len(sites)), np.nan)
    r, hs = read_checked(cache, "static", 0)
    i0, i1, j0, j1 = r["crop"]
    topo = RegularGridInterpolator(
        (LAT[j0:j1], LON[i0:i1]), np.where(hs == -999, 0, hs)
    )(xy)
    receipts = {x["url"]: x["digest"] for x in read(data / "thermal-inputs.json")}
    for num in range(index(ts[0]), index(ts[-1]) + 1):
        m = np.flatnonzero(idx // 96 == num)
        q = idx[m] % 96
        for key in F + LOWER:
            meta, v = read_checked(cache, key, num)
            if receipts.get(meta["url"]) != meta["digest"]:
                raise ValueError(f"{key} {num}: source mismatch")
            if key not in F:
                continue
            i0, i1, j0, j1 = meta["crop"]
            out = RegularGridInterpolator((LAT[j0:j1], LON[i0:i1]), v)(xy)
            points[F.index(key), m] = out[:, q].T
    for v, (lo, hi) in zip(
        points,
        [(-50, 55), (-50, 55), (-200, 1400), (-0.01, 100.1), (895, 1095)],
        strict=True,
    ):
        if not (lo <= np.nanmin(v) <= np.nanmax(v) <= hi):
            raise ValueError("Check weather units")
    t, tu, h, rh, p = points
    diff = h - topo[None, :] - 2
    good = (diff > 0) & np.isfinite(t) & np.isfinite(tu)
    dz = np.where(good, diff, np.nan)
    dt = np.where(good, tu - t, np.nan)

    def mid(x):
        return 0.5 * (x[1:] + x[:-1])

    return np.stack(
        [mid(t), mid(rh), mid(p), np.diff(p, axis=0), mid(dz), mid(dt)], axis=-1
    ), topo


def lag(x):
    return np.concatenate([np.full_like(x[:1], np.nan), x[:-1]])


def donor_columns(s, d, linear, w, j):
    # Explicit exclusion of the complete check group with 1 km guard rings.
    ok = w[0][j] > 0
    assert not ok[j]
    vs = as_vec(s, d)
    _, inc = spatial(w, vs, linear)
    return np.column_stack(
        [inc[:, j].real, inc[:, j].imag, s[:, ok], vs[:, ok].real, vs[:, ok].imag]
    )


def matrix(ts, linear, thermal, s, d, w, j):
    h = np.array(
        [
            v.replace(tzinfo=timezone.utc).astimezone(ZoneInfo("Europe/Rome")).hour
            + 0.5
            for v in ts
        ]
    )
    day = np.array([v.timetuple().tm_yday for v in ts])
    u = linear[:, j]
    base = np.column_stack(
        [
            u[:-1].real,
            u[:-1].imag,
            u[1:].real,
            u[1:].imag,
            np.cos(np.pi * h / 12),
            np.sin(np.pi * h / 12),
            np.cos(2 * np.pi * day / 365.25),
            np.sin(2 * np.pi * day / 365.25),
        ]
    )
    a = np.column_stack([base, thermal[:, j]])
    b = np.column_stack([a, donor_columns(s, d, linear, w, j)])
    last = lag(as_vec(s[:, j], d[:, j]))
    c = np.column_stack([b, lag(s[:, j]), last.real, last.imag])
    return {"wind": base, "thermal": a, "donors": b, "lagged": c}


def model(x, y, train, test, objective):
    import lightgbm as lgb

    valid = train & np.isfinite(y)
    if valid.sum() < 1440:
        raise ValueError("Insufficient training history")
    if len(np.unique(y[valid])) == 1:
        return np.full(test.sum(), y[valid][0])
    f = lgb.Dataset(x[valid], label=y[valid], params={"feature_pre_filter": False})
    est = lgb.train(dict(**PARAMS, objective=objective), f, num_boost_round=100)
    return est.predict(x[test], num_threads=1)


def fit(x, s, d, sm, tm, control):
    target = as_vec(s, d)
    mask = control & np.isfinite(target) & (s >= CALM)
    sample = sm & control
    speed = np.maximum(model(x, s, sample, tm, "regression_l1"), 0.0)
    uv = model(x, target.real, sm & mask, tm, "regression") + 1j * model(
        x, target.imag, sm & mask, tm, "regression"
    )
    prob = model(
        x,
        np.where(np.isfinite(s), (s < CALM).astype(float), np.nan),
        sample,
        tm,
        "binary",
    )
    if not (
        np.isfinite(uv).all()
        and np.isfinite(speed).all()
        and (prob >= 0).all()
        and (prob <= 1).all()
    ):
        raise ValueError("Nonfinite estimates")
    # Direction from the component fit, magnitude from the scalar fit.
    vector = np.divide(
        uv * speed,
        abs(uv),
        out=np.full_like(uv, np.nan + 1j * np.nan),
        where=abs(uv) > 1.0e-10,
    )
    return speed, vector, prob


def rolling(site, X, s, d, t):
    m, u = dates_as_blocks(t)
    pred = {
        k: (
            np.full_like(s, np.nan),
            np.full(len(s), np.nan + 1j * np.nan),
            np.full_like(s, np.nan),
        )
        for k in MODELS
    }
    support = []
    base = np.full_like(s, np.nan)
    for name in u:
        if name < "2025-12":
            continue
        test = m == name
        first = np.flatnonzero(test)[0]
        train = (np.arange(len(s)) >= first - 365 * 24) & (np.arange(len(s)) < first)
        sample = s[train & np.isfinite(s)]
        base[test] = float(np.mean(sample < CALM))
        support.append(
            dict(
                test=name,
                train=t[int(np.flatnonzero(train)[0])].isoformat() + "Z",
                samples=len(sample),
                resolved=int((train & np.isfinite(d)).sum()),
                hours=int(test.sum()),
            )
        )
        for lab, x in X.items():
            ok = np.isfinite(lag(s)) if lab == "lagged" else np.ones_like(s, bool)
            res = fit(x, s, d, train, test, ok)
            for dst, y in zip(pred[lab], res, strict=True):
                dst[test] = y
            for z in pred[lab]:
                z[test & ~ok] = np.nan
        print(site, name, len(sample), flush=True)
    return pred, support, base


def contingency(p, y):
    idx = p >= 0.5
    return dict(
        hits=int((idx & y).sum()),
        false=int((idx & ~y).sum()),
        missed=int((~idx & y).sum()),
        correct_negatives=int((~idx & ~y).sum()),
        brier=float(((p - y) ** 2).mean()),
        average=float(p.mean()),
    )


def paired(s, d, fields, base, sel):
    keep = sel & np.isfinite(s)
    for x, v, p in fields.values():
        keep &= np.isfinite(x)
    obs = as_vec(s, d)
    vec = np.isfinite(obs)
    common = vec & (s >= CALM) & np.isfinite(d)
    for x, v, p in fields.values():
        common &= np.isfinite(v) & (x >= CALM) & (abs(v) >= CALM)
        vec &= np.isfinite(v)
    obs = np.where(vec, obs, np.nan + 1j * np.nan)
    response = {}
    if not keep.any():
        raise ValueError("Empty holdout")
    mask = keep[sel]
    for k, (x, v, p) in fields.items():
        rec = metrics(s[keep], d[keep], obs[keep], x[keep], v[keep], common[keep])
        if p is not None:
            rec["binary"] = contingency(p[keep], s[keep] < CALM)
        if len(mask) % 24 == 0 and sel.sum() >= 168:
            rec["daily"] = pooled_days(s[sel], x[sel], mask.reshape(-1, 24).all(axis=1))
            for key in ("linear", "previous", "wind", "thermal", "donors"):
                if key in fields and key != k:
                    rec["delta_mae_vs_" + key] = daily_resample(
                        s[sel], x[sel], fields[key][0][sel], mask
                    )
        response[k] = rec
    return dict(
        hours=int(sel.sum()),
        pairs=int(keep.sum()),
        direction_pairs=int((common & keep).sum()),
        binary_base=contingency(base[keep], s[keep] < CALM),
        scores=response,
    )


def audit(project, cache, data):
    import lightgbm as lgb

    if lgb.__version__ != "4.6.0":
        raise RuntimeError("Use the registered tree version.")
    sites, (s, d), w, ts = read_panel(project, cache, data)
    th, z = thermals(ts, sites, cache / "ICON", data)
    _, raw, lin, _ = mosaic(cache / "ICON", sites, None, timestamps=ts, gaps=True)
    t = ts[:-1]
    idx = np.array([list(sites).index(k) for k in PRIMARY])
    out = {}
    for site, j in zip(PRIMARY, idx, strict=True):
        X = matrix(t, lin, th, s, d, w, j)
        # A perturbation to simultaneous observations at any test station must vanish.
        y = s.copy()
        y[:, idx] = 99.0
        np.testing.assert_array_equal(
            X["donors"], matrix(t, lin, th, y, d, w, j)["donors"]
        )
        pred, support, prior = rolling(site, X, s[:, j], d[:, j], t)
        x, v = hourly(raw, lin)["linear"]
        fields = dict(
            linear=(x[:, j], v[:, j], None),
            previous=(lag(s[:, j]), lag(as_vec(s[:, j], d[:, j])), None),
            **pred,
        )
        result = {
            "name": sites[site]["name"],
            "topo_m": float(z[j]),
            "training": support,
        }
        for key, beg, end in [
            ("cycle", datetime(2025, 12, 1), datetime(2026, 12, 1)),
            ("december", datetime(2026, 12, 1), datetime(2026, 12, 16)),
            ("south", datetime(2026, 12, 5, 2), datetime(2026, 12, 5, 14)),
            ("north", datetime(2026, 12, 8, 5), datetime(2026, 12, 8, 17)),
        ]:
            sel = np.array([beg <= h < end for h in t])
            result[key] = paired(s[:, j], d[:, j], fields, prior, sel)
            q = result[key]["scores"]
            print(
                site,
                key,
                [
                    (k, round(v["nmae"], 3), v["calm_hits"], v["false_calms"])
                    for k, v in q.items()
                ],
                flush=True,
            )
            result[key]["surface_contrast"] = dict(
                positive=int(((th[:, j, -1] > 0) & sel).sum()),
                defined=int((np.isfinite(th[:, j, -1]) & sel).sum()),
            )
        out[site] = result
    (data / "weak-flow.json").write_text(
        json.dumps(out, ensure_ascii=False, allow_nan=False, indent=2) + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for n in ("project", "cache", "out"):
        p.add_argument(n, type=Path)
    a = p.parse_args()
    audit(a.project, a.cache, a.out)
