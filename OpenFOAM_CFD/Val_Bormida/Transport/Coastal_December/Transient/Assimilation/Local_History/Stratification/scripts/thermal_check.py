"""Measured thermal context at displaced sites and the wind at Mazzucca."""

import argparse
import hashlib
import sys
from datetime import datetime
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import rankdata

HERE = Path(__file__).resolve().parents[1]
OUT = HERE / "data"
LOCAL = HERE.parent
ASSIM = LOCAL.parent
VALLEY = next(
    ASSIM / v for v in ("valley_weather", "Valley_Weather") if (ASSIM / v).is_dir()
)
TRANS = ASSIM.parent
CONT = next(TRANS / v for v in ("continuous", "Continuous") if (TRANS / v).is_dir())
sys.path[:0] = [str(LOCAL / "scripts"), str(VALLEY / "scripts")]
from clock_data import H, get, read, require, save
from panel import SITES, install
from thermometers import ROOT, load

START = datetime(2026, 11, 1)
BOUND = datetime(2026, 12, 1)
END = datetime(2026, 12, 16)
SIX = datetime(2026, 12, 3)
CALM = 0.5
SEC = ("ME00075", "ME00325", "ME00077")
SPEED = ("1043", "ME00338", "ME00200")
NAMES = ("Montenotte_minus_Ferrania", "Montenotte_minus_Cairo")
CLOCK = (0, -1, 1)


def sha(x):
    return hashlib.sha256(np.asarray(x, dtype="<f8").tobytes()).hexdigest()


def observations(a):
    ic = install(a.project)
    import weak_flow as wf

    sites, (speed, _), _, axis = wf.read_panel(a.project, a.cache / "icon", ic / "data")
    require(tuple(SITES[:2]) == SPEED[1:], "Wrong stations")
    all_times = [t for t in axis[:-1] if START <= t < END]
    require(all_times == [START + i * H for i in range(45 * 24)], "Hourly calendar")
    i = axis.index(START)
    winds = speed[i : i + len(all_times), [list(sites).index(k) for k in SPEED[1:]]]
    temps, receipt = load(a.project, a.temperatures)
    require(
        receipt == read(ROOT / "data/temperatures.json"), "Thermometer input changed"
    )
    x = np.array(
        [
            [np.nan if temps[k].get(t) is None else temps[k][t] for k in SEC]
            for t in all_times
        ]
    )
    diff = x[:, :1] - x[:, 1:]
    history = get(argparse.Namespace(project=a.project, snapshot=None))

    def speed_at(t):
        return float(history[t][0]) if t in history else np.nan

    # Positive shift moves the OPAS interval forward, assigning the earlier reading here.
    obs = {
        d: np.array(
            [[speed_at(t - (d + lag) * H) for lag in (0, 1)] for t in all_times]
        )
        for d in CLOCK
    }
    require(len(history) == 1080 and sum(np.isfinite(obs[0][:, 0])) == 1079, "Coverage")
    return all_times, winds, x, diff, obs


def describe(x, flag):
    require(np.isfinite(x[flag]).all(), "Coverage")
    sample = x[flag]
    n = len(sample)
    return dict(
        n=n,
        calm=int(np.sum(sample < CALM)),
        mean_m_s=float(sample.mean()) if n else None,
        rate=float(np.mean(sample < CALM)) if n else None,
    )


def partitions(times):
    d = np.array([t.month == 12 for t in times])
    s = np.array([SIX <= t < SIX + 144 * H for t in times])
    return {
        "all": d | ~d,
        "november": ~d,
        "december": d,
        "six_days": s,
        "last_96": s & np.array([t >= SIX + 48 * H for t in times]),
    }


def temperatures(times, winds, diff, obs):
    dark = np.array([t.hour >= 20 or t.hour < 6 for t in times])
    masks = partitions(times)
    same = np.isfinite(winds).all(axis=1)
    common = same & np.logical_and.reduce([np.isfinite(u[:, 0]) for u in obs.values()])
    records = {}
    for tag in ("native", "0", "-1", "1"):
        support = same if tag == "native" else common
        u = obs[int(tag) if tag != "native" else 0][:, 0]
        sp = np.column_stack([u, winds])
        now = support & np.isfinite(u)
        panel = {}
        for j, k in enumerate(NAMES):
            use = now & np.isfinite(diff[:, j])
            warm = diff[:, j] > 0
            stats = {}
            for name, part in masks.items():
                sample = use & part
                splits = {"n_slots": int(part.sum()), "n_eligible": int(sample.sum())}
                for label, seg in (
                    ("all", dark | ~dark),
                    ("night", dark),
                    ("day", ~dark),
                ):
                    splits[label] = {
                        name: {
                            sta: describe(sp[:, i], mask & seg & sample)
                            for i, sta in enumerate(SPEED)
                        }
                        for name, mask in (("warmer", warm), ("other", ~warm))
                    }
                stats[name] = splits
            panel[k] = stats
        records[tag] = panel
    return records


def episodes(times, observed, diff, winds):
    out = []
    runs = []
    last = None
    for t, value in zip(times, observed, strict=True):
        if not np.isfinite(value) or value >= CALM:
            last = None
        elif last is not None:
            runs[-1]["hours"] += 1
        else:
            runs.append(dict(start_utc=t.isoformat() + "Z", hours=1))
            last = t
    for start in range(20, len(times), 24):
        end = start + 10
        if end > len(times):
            break
        x = observed[start:end]
        if not np.isfinite(x).all():
            continue
        record = dict(
            start_utc=times[start].isoformat() + "Z",
            hours=len(x),
            calms=int((x < CALM).sum()),
            mean_m_s=float(x.mean()),
            mean_others_m_s={},
            mean_thermal_K={},
        )
        for i, k in enumerate(SPEED[1:]):
            y = winds[start:end, i]
            record["mean_others_m_s"][k] = (
                float(y.mean()) if np.isfinite(y).all() else None
            )
        for i, k in enumerate(NAMES):
            z = diff[start:end, i]
            record["mean_thermal_K"][k] = (
                float(z.mean()) if np.isfinite(z).all() else None
            )
        out.append(record)
    require(sum(s["hours"] for s in runs) == int((observed < CALM).sum()), "Calm runs")
    return dict(runs=runs, nights=out)


def score(y, prior, q):
    require(
        len(y) == len(q) == len(prior)
        and np.isfinite(q).all()
        and (q >= 0).all()
        and (q <= 1).all(),
        "Bad probabilities",
    )
    p = q >= 0.5
    k = int(y.sum())
    n = len(y)
    auc = (
        (rankdata(q)[y].sum() - k * (k + 1) / 2) / (k * (n - k)) if 0 < k < n else None
    )
    return dict(
        n=n,
        calm=k,
        expected=float(q.sum()),
        brier=float(np.mean((q - y) ** 2)) if n else None,
        auc=auc,
        hits=int((y & p).sum()),
        miss=int((y & ~p).sum()),
        false=int((~y & p).sum()),
        onset=int((y & ~prior).sum()),
        detected_onset=int((y & ~prior & p).sum()),
        recovery=int((~y & prior).sum()),
        detected_recovery=int((~y & prior & ~p).sum()),
    )


def fit(train, y, test):
    mu = train.mean(axis=0)
    sigma = train.std(axis=0)
    require(np.all(sigma > 0) and 0 < y.sum() < len(y), "Degenerate training")
    x = (train - mu) / sigma
    t = (test - mu) / sigma

    def objective(w):
        s = w[0] + x @ w[1:]
        l = (np.logaddexp(0, s) - s * y).sum() + 0.5 * w[1:] @ w[1:]
        d = expit(s) - y
        return float(l), np.r_[d.sum(), x.T @ d + w[1:]]

    init = np.zeros(train.shape[1] + 1)
    r = minimize(
        objective,
        init,
        method="BFGS",
        jac=True,
        options={"gtol": 1.0e-6, "maxiter": 500},
    )
    err = float(np.abs(objective(r.x)[1]).max())
    require(err < 5.0e-5, "Likelihood optimisation")
    return expit(r.x[0] + t @ r.x[1:]), dict(
        centre=mu.tolist(),
        scale=sigma.tolist(),
        coefficients=r.x.tolist(),
        gradient=err,
        loss=float(r.fun),
    )


def modelling(times, winds, delta, obs):
    good = np.isfinite(np.column_stack([winds, delta, *obs.values()])).all(axis=1)
    # Forbid an observation used at a boundary to refer to the opposite split.
    identical = np.array(
        [
            all(
                (START <= t - z * H < BOUND if t < BOUND else BOUND <= t - z * H < END)
                for z in range(-1, 3)
            )
            for t in times
        ]
    )
    base = good & identical
    month = np.array([t.month for t in times])
    train = base & (month == 11)
    test = base & (month == 12)
    dates = np.array([str(t.date()) for t in times])[test]
    phase = 2 * np.pi * np.array([(t.hour + 0.5) / 24 for t in times])
    common = np.c_[np.sin(phase), np.cos(phase), winds]
    result = {}
    require(
        train.sum() > 24 * 10 and test.sum() > 24 * 3,
        "Not enough whole records. Inspect availability.",
    )
    for d, record in obs.items():
        y = record[:, 0] < CALM
        previous = record[:, 1] < CALM
        local = np.c_[record[:, 1], previous]
        X = dict(
            external=common,
            thermal=np.c_[common, delta],
            lag=np.c_[common, local],
            full=np.c_[common, delta, local],
        )
        p = {"persistence": previous[test].astype(float)}
        models = {}
        for name, x in X.items():
            p[name], models[name] = fit(x[train], y[train], x[test])
            # Deliberately altering every test target must leave fitting unchanged.
            flipped = y.copy()
            flipped[test] = ~flipped[test]
            ref, m = fit(x[train], flipped[train], x[test])
            np.testing.assert_array_equal(p[name], ref)
        obs_test, prior = y[test], previous[test]
        checks = {k: score(obs_test, prior, v) for k, v in p.items()}
        daily = {}
        for day in sorted(set(dates)):
            flag = dates == day
            daily[day] = {
                k: score(obs_test[flag], prior[flag], v[flag]) for k, v in p.items()
            }
        pairs = {}
        for first, second in [
            ("external", "thermal"),
            ("lag", "full"),
            ("persistence", "full"),
        ]:
            gap = np.array(
                [r[second]["brier"] - r[first]["brier"] for r in daily.values()]
            )
            pairs[first + "_to_" + second] = dict(
                days=len(gap),
                reduced=int((gap < 0).sum()),
                worse=int((gap > 0).sum()),
                mean_day_brier_change=float(np.mean(gap)),
                median_day_brier_change=float(np.median(gap)),
                pooled_change=checks[second]["brier"] - checks[first]["brier"],
            )
        result[str(d)] = dict(
            training_hours=int(train.sum()),
            training_calm=int(y[train].sum()),
            test_hours=int(test.sum()),
            test_calm=int(obs_test.sum()),
            models=models,
            selected_indices=sha(np.flatnonzero(base)),
            outcomes=checks,
            by_day=daily,
            paired=pairs,
        )
    return dict(
        by_offset=result,
        available=int(good.sum()),
        used=int(base.sum()),
        calendar=len(times),
        excluded_at_edges=int((good & ~identical).sum()),
        missing=int((~good).sum()),
        availability_by_site={
            k: int(np.isfinite(v).sum())
            for k, v in zip((*SPEED[1:], *NAMES), (*winds.T, *delta.T), strict=True)
        },
    )


def run(a):
    t, w, raw, delta, obs = observations(a)
    out = {
        "calendar": {
            "start": t[0].isoformat() + "Z",
            "hours": len(t),
            "wind_sha256": sha(w),
            "thermal_sha256": sha(raw),
            "mast_sha256": sha(obs[0]),
        },
        "diagnostic": temperatures(t, w, delta, obs),
        "persistence": episodes(t, obs[0][:, 0], delta, w),
        "prediction": modelling(t, w, delta, obs),
    }
    dst = OUT / "measured.json"
    if a.write:
        save(dst, out)
    require(read(dst) == out, "Measurements changed")
    for d, r in out["prediction"]["by_offset"].items():
        print(
            d,
            "train/test",
            r["training_hours"],
            r["training_calm"],
            r["test_hours"],
            r["test_calm"],
        )
        for method, s in r["outcomes"].items():
            print(
                method,
                *[
                    round(s[k], 4)
                    for k in (
                        "brier",
                        "auc",
                        "hits",
                        "false",
                        "detected_onset",
                        "detected_recovery",
                    )
                ],
            )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("project", "cache", "temperatures"):
        p.add_argument(key, type=Path)
    p.add_argument("--write", action="store_true")
    run(p.parse_args())
