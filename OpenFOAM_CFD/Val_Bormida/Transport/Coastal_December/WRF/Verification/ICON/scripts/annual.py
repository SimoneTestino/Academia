"""Paired wind tests for twelve complete calendar months, including two distinct uses of observations."""

import argparse
from datetime import timezone
import hashlib
import json
from pathlib import Path
from zoneinfo import ZoneInfo
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from scipy.interpolate import RegularGridInterpolator
from annual_input import annual_hours
from compare import PRIMARY, CALM, as_vec, fit, apply, mosaic, hourly, metrics
from get_icon import read_checked
from skill_check import RADIUS, RELIEF

PERIOD = "2026-01", "2026-10"
SPATIAL = ("nearest", "linear", "regional", "inverse")
HISTORICAL = ("nearest", "linear", "regional", "sectors", "neighbours")
RNG = 20261216
ROME = ZoneInfo("Europe/Rome")


def read(p):
    return json.loads(p.read_bytes())


def load(project, cache, folder):
    coast = project / "Transport/Coastal_December"
    sites = read(coast / "WRF/Network/data/stations.json")["stations"]
    q = read(folder / "annual-inputs.json")["stations"]
    dates = annual_hours()
    with np.load(cache / "additional/annual.npz") as f:
        speed, d = f["speed"], f["direction"]
        if list(sites) != f["sites"].tolist() or f["t"].tolist() != [
            h.isoformat() + "Z" for h in dates[:-1]
        ]:
            raise ValueError("Site order or timestamps changed")
    for j, k in enumerate(sites):
        arr = np.column_stack([speed[:, j], d[:, j]]).astype("<f8")
        if hashlib.sha256(arr.tobytes()).hexdigest() != q[k]["sha256"]:
            raise ValueError("Instrument readings differ")
    for r in read(folder / "annual-weather.json"):
        key, stem = r["url"].split("/")[-2:]
        val, _ = read_checked(
            cache / "ICON", key, int(stem.split("_")[1].split(".")[0])
        )
        if r["digest"] != val["digest"]:
            raise ValueError("Weather input digest differs")
    t, raw, linear, c = mosaic(cache / "ICON", sites, None, timestamps=dates, gaps=True)
    # Use the same smoothed terrain as the transport solver for the station innovation.
    with np.load(coast / "data/mesh.npz") as f:
        h = f["ground_m"].astype(float)
        g = (h[1:, :-1] + h[:-1, :-1] + h[1:, 1:] + h[:-1, 1:]) / 4
        elevation = RegularGridInterpolator((f["y_m"], f["x_m"]), g)
    xy = np.array([(r["x_m"], r["y_m"]) for r in sites.values()])
    return t[:-1], sites, raw, linear, speed, d, xy, elevation(xy[:, ::-1])


def weights(keys, xy, z):
    distances = cdist(xy, xy)
    terrain = cdist(z[:, None], z[:, None])
    terrain_weight = np.exp(
        -0.5 * ((distances / RADIUS) ** 2 + (terrain / RELIEF) ** 2)
    )
    inverse = np.maximum(1000, distances) ** -2
    omission = distances <= 1000.0
    primary = np.array([keys.index(k) for k in PRIMARY])
    omission[primary] = np.any(omission[primary], axis=0)
    if not np.all(np.diag(omission)):
        raise AssertionError
    return np.where(omission, 0, terrain_weight), np.where(omission, 0, inverse)


def spatial(w, obs, linear):
    """Approximate the innovation directly at the sensor locations (unprojected)."""
    wt, inv = w

    def avg(a, coeff, base):
        ok = np.isfinite(a)
        den = base + ok @ coeff.T
        return np.divide(
            np.where(ok, a, 0) @ coeff.T,
            den,
            out=np.full_like(a, np.nan),
            where=den > 0,
        )

    inc = avg(obs - 0.5 * (linear[:-1] + linear[1:]), wt, 1.0)
    a, b = linear[:-1] + inc, linear[1:] + inc
    v = avg(obs, inv, 0.0)
    return dict(
        regional=(0.5 * (abs(a) + abs(b)), 0.5 * (a + b)), inverse=(abs(v), v)
    ), inc


def dates_as_blocks(t):
    m = np.array([h.strftime("%Y-%m") for h in t])
    return m, sorted(set(m.tolist()))


def temporal(X, target, valid, indices):
    """Selection, standardisation and neighbour search never use later observations."""
    s, v = target
    if not valid.any() or valid.sum() < 24:
        return None
    scale = X[valid].std(axis=0)
    scale[scale < 1e-8] = 1.0
    z = (X - X[valid].mean(axis=0)) / scale
    pts = np.flatnonzero(valid)
    tree = cKDTree(z[pts])
    _, refs = tree.query(z[indices], k=24)
    sel = pts[refs]
    if sel.max() >= np.flatnonzero(indices)[0]:
        raise ValueError("Training overlap")
    u = np.where(np.isfinite(v[sel]), v[sel], 0j).sum(axis=1)
    count = np.isfinite(v[sel]).sum(axis=1)
    direct = np.divide(
        u, count, out=np.full(len(u), np.nan + 1j * np.nan), where=count > 0
    )
    return np.median(s[sel], axis=1), direct


def past(t, obs, near, inc, steps):
    months, unique = dates_as_blocks(t)
    hours = np.array([h.replace(tzinfo=timezone.utc).astimezone(ROME).hour for h in t])
    s, d = obs
    v = as_vec(s, d)
    current = np.ones_like(s) * np.nan
    vector = np.full_like(v, np.nan + 1j * np.nan)
    results = dict(
        sectors=(current.copy(), vector.copy()),
        neighbours=(current.copy(), vector.copy()),
    )
    tests = []
    for j in range(s.shape[1]):
        sp = near[0][:, j]
        uv = near[1][:, j]
        xi = inc[:, j]
        X = np.c_[
            sp,
            uv.real,
            uv.imag,
            xi.real,
            xi.imag,
            np.cos(np.pi * hours / 12),
            np.sin(np.pi * hours / 12),
        ]
        good = np.isfinite(X).all(axis=1)
        for im, lab in enumerate(unique[1:], start=1):
            month = months == lab
            tr = months == unique[im - 1]
            tr2 = (months < lab) & (months >= unique[max(im - 2, 0)])
            test = month & good
            if not test.any():
                continue
            checks = dict(
                index=j,
                month=lab,
                train_hours=int(tr.sum()),
                train_observed=int((tr & np.isfinite(s[:, j])).sum()),
                fit_end_utc=t[np.flatnonzero(tr)[-1]].isoformat() + "Z",
            )
            if np.isfinite(uv[tr]).all() and np.isfinite(sp[tr]).all():
                c = fit(sp[tr], uv[tr], s[tr, j], d[tr, j], hours=int(tr.sum()))
                if c:
                    for k, values in enumerate(apply(c, sp[test], uv[test])["sectors"]):
                        results["sectors"][k][test, j] = values
            train = tr2 & good & np.isfinite(s[:, j])
            checks["neighbour_candidates"] = int(train.sum())
            if train.sum() >= 0.8 * tr2.sum():
                vals = temporal(X, (s[:, j], v[:, j]), train, test)
                for k, values in enumerate(vals):
                    results["neighbours"][k][test, j] = values
            tests.append(checks)
    # A previous observation is a time-series control, never a spatial donor.
    results["previous"] = (
        np.vstack((current[:1], s[:-1])),
        np.vstack((vector[:1], v[:-1])),
    )
    return results, tests


def pooled_days(speed, other, complete):
    obs = speed.reshape(-1, 24)[complete].mean(axis=-1)
    pred = other.reshape(-1, 24)[complete].mean(axis=-1)
    num = abs(pred - obs)
    return dict(
        days=len(obs),
        nmae=float(num.sum() / obs.sum()) if obs.sum() else None,
        mae_m_s=float(num.mean()) if len(obs) else None,
        sum_observed_m_s=float(obs.sum()),
        sum_absolute_difference_m_s=float(num.sum()),
        within20=int(((num <= 0.2 * obs + 1e-12) & (obs > 0)).sum()),
    )


def daily_resample(s, pred, other, eligible):
    # Three consecutive UTC days are sampled as a block (2,000 replicates).
    sums = (
        np.where(eligible, np.abs(pred - s) - np.abs(other - s), 0)
        .reshape(-1, 24)
        .sum(axis=-1)
    )
    counts = eligible.reshape(-1, 24).sum(axis=-1)
    if len(sums) < 7 or np.sum(counts > 0) < 7:
        return None
    r = np.random.default_rng(RNG)
    rows = r.integers(0, len(sums), size=(2000, (len(sums) + 2) // 3))
    idx = ((rows[..., None] + np.arange(3)) % len(sums)).reshape(2000, -1)[
        :, : len(sums)
    ]
    days = counts[idx].sum(axis=1)
    sample = sums[idx].sum(axis=1)[days > 0] / days[days > 0]
    return dict(
        delta_mae_m_s=float(sums.sum() / counts.sum()),
        low_high=np.quantile(sample, [0.025, 0.975]).tolist(),
        n_valid=len(sample),
    )


def score(y, bear, fields, months, sel, intervals):
    n = np.isfinite(y) & sel
    common = n.copy()
    dcm = np.isfinite(bear)
    for x, v in fields.values():
        common &= np.isfinite(x)
        dcm &= np.isfinite(v) & (abs(v) >= CALM)
    sample = int(common.sum())
    if not sample:
        return dict(pairs=0, available=int(n.sum()))
    obs = as_vec(y, bear)
    all_vectors = np.isfinite(obs)
    for _, v in fields.values():
        all_vectors &= np.isfinite(v)
    obs = np.where(all_vectors, obs, np.nan + 1j * np.nan)
    output = {}
    full = common.reshape(-1, 24).all(axis=1)
    mask = np.repeat(full, 24)
    daily = y[mask].reshape(-1, 24).mean(axis=-1)
    records = {"pairs": sample, "available": int(n.sum()), "scores": output}
    for key, (x, v) in fields.items():
        rec = metrics(
            y[common], bear[common], obs[common], x[common], v[common], dcm[common]
        )
        if not intervals:
            output[key] = rec
            continue
        rec["daily"] = pooled_days(y, x, full)
        if daily.sum():
            rec["daily"]["matched_hourly_nmae"] = float(
                abs(x[mask] - y[mask]).sum() / y[mask].sum()
            )
            quiet = daily <= np.median(daily)
            for name, group in (("lower", quiet), ("higher", ~quiet)):
                g = np.repeat(group, 24)
                if g.any():
                    rec["daily"][name + "_wind_days"] = int(group.sum())
                    rec["daily"][name + "_wind_hourly_mae_m_s"] = float(
                        abs(x[mask][g] - y[mask][g]).mean()
                    )
        if key != "nearest":
            rec["paired_difference"] = daily_resample(
                y, x, fields["nearest"][0], common
            )
            ref = output["nearest"]
            rec["joint_gain"] = all(
                rec[k] is not None and ref[k] is not None and rec[k] < ref[k]
                for k in ("mae_m_s", "vector_mae_m_s", "direction_mae_deg")
            ) and all(rec[k] <= ref[k] for k in ("false_calms", "missed_calms"))
        output[key] = rec
    return records


def pool(sites, group):
    active = [r[group] for r in sites.values() if r[group]["pairs"]]
    result = {}
    if not active:
        return result
    for key in active[0]["scores"]:
        rows = [s["scores"][key] for s in active]
        p = sum(x["pairs"] for x in rows)
        err = sum(x["mae_m_s"] * x["pairs"] for x in rows)
        obs = sum(x["mean_observed_m_s"] * x["pairs"] for x in rows)
        res = dict(
            pairs=p,
            sites=len(rows),
            mae_m_s=err / p,
            nmae=err / obs,
            sites_under20=sum(x["nmae"] is not None and x["nmae"] <= 0.2 for x in rows),
        )
        for cat in ("direction", "vector"):
            total = sum(x[cat + "_pairs"] for x in rows)
            par = cat + ("_mae_deg" if cat == "direction" else "_mae_m_s")
            res[cat + "_pairs"] = total
            res[par] = (
                sum((x[par] or 0.0) * x[cat + "_pairs"] for x in rows) / total
                if total
                else None
            )
        for counter in (
            "observed_calms",
            "missed_calms",
            "false_calms",
            "calm_hits",
            "positive",
            "within20",
        ):
            res[counter] = sum(x[counter] for x in rows)
        if "daily" in rows[0]:
            dn = sum(x["daily"]["sum_observed_m_s"] for x in rows)
            res["daily_nmae"] = (
                sum(x["daily"]["sum_absolute_difference_m_s"] for x in rows) / dn
                if dn
                else None
            )
            res["daily_days"] = sum(x["daily"]["days"] for x in rows)
            res["matched_hourly_nmae"] = (
                sum(
                    (x["daily"].get("matched_hourly_nmae") or 0.0)
                    * x["daily"]["sum_observed_m_s"]
                    for x in rows
                )
                / dn
                if dn
                else None
            )
            res["joint_gains"] = sum(x.get("joint_gain", False) for x in rows)
        result[key] = res
    return result


def perform(args):
    t, sites, raw, linear, s, d, xy, z = load(args.project, args.cache, args.data)
    keys = list(sites)
    m, months = dates_as_blocks(t)
    observed = as_vec(s, d)
    f = hourly(raw, linear)
    w = weights(keys, xy, z)
    added, innovation = spatial(w, observed, linear)
    f.update(added)
    # Negative control. Changing all three check sites cannot alter any of their spatial predictions.
    attack = observed.copy()
    withheld = [keys.index(k) for k in PRIMARY]
    attack[:, withheld] = 400 - 300j
    other, inc = spatial(w, attack, linear)
    for k in other:
        for i in range(2):
            np.testing.assert_array_equal(
                other[k][i][:, withheld], added[k][i][:, withheld]
            )
    np.testing.assert_array_equal(inc[:, withheld], innovation[:, withheld])
    hist, support = past(t, (s, d), f["nearest"], innovation, months)
    f.update(hist)
    report = {}
    groups = dict(spatial=SPATIAL, station=HISTORICAL, lag=HISTORICAL + ("previous",))
    for group in ["new", "cycle", *months[1:]]:
        sel = (
            (m >= PERIOD[0]) & (m <= PERIOD[1])
            if group == "new"
            else m >= months[1]
            if group == "cycle"
            else m == group
        )
        intervals = group in ("new", "cycle")
        per = {}
        for j, k in enumerate(keys):
            row = dict(
                name=sites[k]["name"],
                hours=int(sel.sum()),
                measured=int(np.sum(sel & np.isfinite(s[:, j]))),
            )
            for lab, fields in groups.items():
                if not intervals and lab == "lag":
                    continue
                q = {a: (f[a][0][:, j], f[a][1][:, j]) for a in fields}
                row[lab] = score(s[:, j], d[:, j], q, m, sel, intervals)
                if not intervals and lab == "station":
                    # For publication, retain all spatial methods plus the two station-specific scores.
                    row[lab]["scores"] = {
                        a: r
                        for a, r in row[lab].get("scores", {}).items()
                        if a in ("neighbours", "sectors", "nearest")
                    }
            per[k] = row
        overall = {k: pool(per, k) for k in groups if intervals or k != "lag"}
        report[group] = dict(sites=per, pooled=overall)
        if intervals:
            for leg in groups:
                print(
                    group,
                    leg,
                    "n",
                    overall[leg]["nearest"]["pairs"],
                    [
                        (
                            k,
                            round(v["nmae"], 3),
                            round(v["daily_nmae"], 3),
                            v["joint_gains"],
                        )
                        for k, v in overall[leg].items()
                    ],
                    flush=True,
                )
            for station in PRIMARY:
                for leg in ("spatial", "station"):
                    print(
                        group,
                        station,
                        leg,
                        [
                            (
                                k,
                                round(v["nmae"], 3),
                                round(v["direction_mae_deg"], 1),
                                v["calm_hits"],
                                v["false_calms"],
                            )
                            for k, v in per[station][leg]["scores"].items()
                        ],
                    )
    out = args.data

    def compact(x):
        if isinstance(x, dict):
            return {k: compact(v) for k, v in x.items()}
        if isinstance(x, list):
            return [compact(v) for v in x]
        if isinstance(x, float):
            return float(f"{x:.10g}")
        if isinstance(x, np.bool_):
            return bool(x)
        return x

    saved = dict(
        new=report.pop("new"), cycle=report.pop("cycle"), methods=groups, axis=keys
    )
    for filename, rec in (
        ("annual", saved),
        ("annual-support", support),
        ("months", report),
    ):
        (out / (filename + ".json")).write_text(
            json.dumps(
                compact(rec), allow_nan=False, ensure_ascii=False, separators=(",", ":")
            )
            + "\n"
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("project", "cache", "data"):
        p.add_argument(key, type=Path)
    perform(p.parse_args())
