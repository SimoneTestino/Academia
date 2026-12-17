"""Whole-month validation. No same-hour wind from any of the three target stations."""

import argparse
import hashlib
from datetime import datetime
from pathlib import Path

import numpy as np
from thermometers import ROOT, STATIONS, load

from panel import SITES, install, read, require, save

PANELS = {
    "cycle": (datetime(2025, 12, 1), datetime(2026, 12, 1)),
    "december": (datetime(2026, 12, 1), datetime(2026, 12, 16)),
}


def digest(array):
    return hashlib.sha256(np.ascontiguousarray(array).tobytes()).hexdigest()


def delayed(x, n):
    y = np.full_like(x, np.nan)
    y[n:] = x[:-n]
    return y


def thermal(values, dates):
    f = np.array(
        [
            [np.nan if values[k].get(t) is None else values[k][t] for k in STATIONS]
            for t in dates
        ]
    )
    low, cairo, high, peak = f.T
    z = np.column_stack([f, high - low, high - cairo, cairo - low, peak - low])
    return np.column_stack([z, z - delayed(z, 3)])


def history(y, d, wf):
    last = wf.as_vec(y, d)
    vel = np.column_stack([y, last.real, last.imag])
    patch = np.column_stack([delayed(y, k) for k in range(1, 7)])
    return np.column_stack(
        [
            delayed(vel, 2),
            delayed(vel, 3),
            delayed(vel, 6),
            patch.mean(axis=1),
            patch.std(axis=1, ddof=1),
            patch[:, 0] - patch[:, -1],
        ]
    )


def quantities(wf, t, j, lin, th, s, d, w, temps):
    b = wf.matrix(t, lin, th, s, d, w, j)
    p = history(s[:, j], d[:, j], wf)
    return dict(
        donors=b["donors"],
        donors_temperature=np.column_stack([b["donors"], temps]),
        lagged=b["lagged"],
        temperature=np.column_stack([b["lagged"], temps]),
        history=np.column_stack([b["lagged"], p]),
        both=np.column_stack([b["lagged"], temps, p]),
    )


def train(wf, site, x, sp, angle, t):
    n = len(sp)
    pred = {
        k: tuple(np.full(n, np.nan, dtype=dt) for dt in (float, complex, float))
        for k in x
    }
    m, months = wf.dates_as_blocks(t)
    for name in months:
        if name < "2025-12":
            continue
        test = m == name
        first = np.flatnonzero(test)[0]
        fit = (np.arange(n) < first) & (np.arange(n) >= first - 365 * 24)
        require(
            not (fit & test).any() and np.flatnonzero(fit)[-1] + 1 == first,
            "Test dates in fit",
        )
        for key, f in x.items():
            ok = (
                np.ones(n, dtype=bool)
                if key.startswith("donors")
                else np.isfinite(wf.lag(sp))
            )
            out = wf.fit(f, sp, angle, fit, test, ok)
            for dst, v in zip(pred[key], out, strict=True):
                dst[test] = v
                dst[test & ~ok] = np.nan
        print(site, name, flush=True)
    return pred


def fits(a, wf, t, s, d, w, lin, th, idx, temps):
    a.work.mkdir(parents=True, exist_ok=True)
    for key, j in zip(SITES, idx, strict=True):
        x = quantities(wf, t, j, lin, th, s, d, w, temps)
        # Withholding all current and future winds together must leave predictors unchanged.
        for start in [
            int(np.searchsorted(t, stamp))
            for stamp in (PANELS["cycle"][0], PANELS["december"][0])
        ]:
            u, v = s.copy(), d.copy()
            u[start:, idx] = 77.0
            v[start:, idx] = 270.0
            changed = quantities(wf, t, j, lin, th, u, v, w, temps)
            for tag in x:
                np.testing.assert_equal(x[tag][: start + 1], changed[tag][: start + 1])
        u, v = s.copy(), d.copy()
        u[:, idx] = 77.0
        v[:, idx] = 111.0
        z = quantities(wf, t, j, lin, th, u, v, w, temps)
        for tag in ("donors", "donors_temperature"):
            np.testing.assert_equal(z[tag], x[tag])
        sig = {k: digest(f) for k, f in x.items()}
        sig["target"] = digest(np.column_stack([s[:, j], d[:, j]]))
        path = a.work / (key + ".npz")
        if a.train:
            estimates = train(wf, key, x, s[:, j], d[:, j], t)
            arrays = {
                f"{k}_{n}": v
                for k, outputs in estimates.items()
                for n, v in enumerate(outputs)
            }
            tmp = path.with_suffix(".tmp")
            with tmp.open("wb") as stream:
                np.savez_compressed(stream, **arrays)
            tmp.replace(path)
        with np.load(path, allow_pickle=False) as z:
            pred = {k: tuple(z[f"{k}_{i}"] for i in range(3)) for k in x}
        sig.update(
            {
                f"{k}_{i}": digest(v)
                for k, row in pred.items()
                for i, v in enumerate(row)
            }
        )
        yield key, j, pred, sig


def joined(selected, sp, directions, fields, calibration, wf, thermal_complete):
    speed_ok = selected & np.isfinite(sp)
    for v in fields.values():
        speed_ok &= np.isfinite(v[0])
    out = {}
    for key, extra in (("matched", True), ("thermometers_complete", thermal_complete)):
        mask = speed_ok & extra
        require(mask.any(), "Empty thermal window")
        # Work through exactly the same support for all methods, including bearing checks.
        # Keep calendar gaps in place so the inherited daily check always uses full UTC days.
        rec = wf.paired(
            np.where(mask, sp, np.nan), directions, fields, calibration, selected
        )
        require(rec["pairs"] == int(mask.sum()), "Divergent speed masks")
        for name, methods in rec["scores"].items():
            for control in ("donors", "lagged"):
                if name == control:
                    continue
                dst = wf.daily_resample(
                    sp[selected],
                    fields[name][0][selected],
                    fields[control][0][selected],
                    mask[selected],
                )
                methods["paired_days_vs_" + control] = dst
        rec["available_hours"] = int(selected.sum())
        rec["excluded_hours"] = int(selected.sum() - mask.sum())
        out[key] = rec
    return out


def grade(exp):
    results = {}
    for key, panel in exp.items():
        results[key] = {}
        for period in PANELS:
            c = panel["scores"][period]["matched"]["scores"]
            checks = {}
            for name in ("temperature", "history", "both", "donors_temperature"):
                base = "donors" if name.startswith("donors") else "lagged"
                u, v = c[base], c[name]
                values = {
                    k: v[k] < u[k]
                    for k in ["mae_m_s", "vector_mae_m_s", "direction_mae_deg"]
                }
                values["hits_retained"] = v["calm_hits"] >= u["calm_hits"]
                values["no_more_false"] = v["false_calms"] <= u["false_calms"]
                checks[name] = values
            results[key][period] = checks
    return results


def run(a):
    ic = install(a.project)
    import lightgbm as lgb
    import weak_flow as wf

    require(lgb.__version__ == "4.6.0" and wf.PRIMARY == SITES, "Frozen estimates")
    data = ic / "data"
    ref = read(data / "weak-flow.json")
    temperatures, src = load(a.project, a.temperatures)
    require(src == read(ROOT / "data/temperatures.json"), "Provider data changed")
    locations, (s, d), w, ts = wf.read_panel(a.project, a.cache, data)
    th, _ = wf.thermals(ts, locations, a.cache / "ICON", data)
    _, raw, lin, _ = wf.mosaic(
        a.cache / "ICON", locations, None, timestamps=ts, gaps=True
    )
    t = ts[:-1]
    temps = thermal(temperatures, t)
    idx = np.array([list(locations).index(k) for k in SITES])
    output = {}
    for site, j, model, sig in fits(a, wf, t, s, d, w, lin, th, idx, temps):
        x, v = wf.hourly(raw, lin)["linear"]
        sp = s[:, j]
        ang = d[:, j]
        fields = dict(
            linear=(x[:, j], v[:, j], None),
            previous=(wf.lag(sp), wf.lag(wf.as_vec(sp, ang)), None),
            **model,
        )
        # Reconstruct the training-period climatology used by the earlier checks.
        prior = np.full_like(sp, np.nan)
        months, blocks = wf.dates_as_blocks(t)
        for m in blocks:
            if m < "2025-12":
                continue
            k = np.flatnonzero(months == m)[0]
            prev = sp[max(0, k - 365 * 24) : k]
            prior[months == m] = float(np.mean(prev[np.isfinite(prev)] < wf.CALM))
        scores = {}
        for period, (start, end) in PANELS.items():
            selected = np.array([start <= r < end for r in t])
            z = joined(
                selected, sp, ang, fields, prior, wf, np.isfinite(temps).all(axis=1)
            )
            checks = ref[site][period]
            for k in ("linear", "previous", "donors", "lagged"):
                for qty in (
                    "pairs",
                    "mae_m_s",
                    "nmae",
                    "within20",
                    "positive",
                    "calm_hits",
                    "false_calms",
                    "missed_calms",
                ):
                    require(
                        checks["scores"][k][qty] == z["matched"]["scores"][k][qty],
                        f"Previous result changed: {site} {period} {k} {qty}",
                    )
            scores[period] = z
            print(
                site,
                period,
                [
                    (l, round(r["nmae"], 4), r["calm_hits"], r["false_calms"])
                    for l, r in z["matched"]["scores"].items()
                ],
                flush=True,
            )
        output[site] = dict(name=locations[site]["name"], signatures=sig, scores=scores)
    tests = grade(output)
    result = dict(
        experiments=output,
        requirements=tests,
        eligible={
            name: all(
                all(t[name].values()) for site in tests.values() for t in site.values()
            )
            for name in ("temperature", "history", "both", "donors_temperature")
        },
    )
    path = ROOT / "data/local-state.json"
    if a.write:
        save(path, result)
    require(read(path) == result, "Local state results differ")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("project", "cache", "temperatures", "work"):
        p.add_argument(k, type=Path)
    p.add_argument("--train", action="store_true")
    p.add_argument("--write", action="store_true")
    run(p.parse_args())
