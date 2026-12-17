"""Frozen monthly conditional estimates. The local observation archive is never bundled."""

import argparse
import hashlib
from datetime import datetime
from pathlib import Path

import numpy as np
from panel import HERE, SITES, calendar, install, require, save


def digest(x):
    return hashlib.sha256(x.astype("<f8").tobytes()).hexdigest()


def serial(x):
    return np.stack((x.real, x.imag), axis=-1)


def derive(project, cache, stage, data, dates=None):
    ic = install(project)
    import lightgbm as lgb
    import weak_flow as wf

    require(
        lgb.__version__ == "4.6.0" and wf.PRIMARY == SITES,
        "Unexpected estimator version or test stations",
    )
    sites, (s, d), w, ts = wf.read_panel(project, cache, ic / "data")
    th, z = wf.thermals(ts, sites, cache / "ICON", ic / "data")
    _, _, lin, _ = wf.mosaic(cache / "ICON", sites, None, timestamps=ts, gaps=True)
    t = ts[:-1]
    obs = calendar() if dates is None else dates
    dates = {v: i for i, v in enumerate(t)}
    sel = np.array([dates[v] for v in obs])
    require(
        len(sel) == len(obs) and all(t[i] == v for i, v in zip(sel, obs, strict=True)),
        "Hours out of sequence",
    )
    idx = np.array([list(sites).index(k) for k in SITES])
    require(np.all(w[0][idx][:, idx] == 0), "Withheld station present as own donor")
    vectors = {
        key: np.full((len(t), len(idx)), np.nan + 1j * np.nan) for key in ["H", "L"]
    }
    receipts = {}
    for b, j in enumerate(idx):
        x = wf.matrix(t, lin, th, s, d, w, j)
        # Simultaneous substitutions must leave H features unchanged everywhere.
        # L can only change one step *after* an altered local measurement.
        y = s.copy()
        q = d.copy()
        y[:, idx] = 79.0
        q[:, idx] = 111.0
        np.testing.assert_array_equal(
            x["donors"], wf.matrix(t, lin, th, y, q, w, j)["donors"]
        )
        y = s.copy()
        q = d.copy()
        y[sel[::2], j] = 79.0
        q[sel[::2], j] = 111.0
        check = wf.matrix(t, lin, th, y, q, w, j)
        np.testing.assert_array_equal(x["lagged"][sel[::2]], check["lagged"][sel[::2]])
        lagok = np.isfinite(wf.lag(s[:, j]))
        history = []
        for m in sorted(set(h.month for h in obs)):
            test = np.zeros(len(t), bool)
            test[sel[[v.month == m for v in obs]]] = True
            stop = dates[datetime(2026, m, 1)]
            train = (np.arange(len(t)) >= stop - 365 * 24) & (np.arange(len(t)) < stop)
            require(
                not (train & test).any()
                and np.flatnonzero(train)[-1] < np.flatnonzero(test)[0],
                "Wrong chronological split",
            )
            history.append(
                dict(
                    first=t[np.flatnonzero(train)[0]].isoformat() + "Z",
                    excluded_from=t[stop].isoformat() + "Z",
                    hours=int(test.sum()),
                    usable_training=int((train & np.isfinite(s[:, j])).sum()),
                    missing_prior=int((test & ~lagok).sum()),
                )
            )
            for key, model in [("H", "donors"), ("L", "lagged")]:
                admit = lagok if key == "L" else np.ones(len(t), bool)
                _, u, _ = wf.fit(x[model], s[:, j], d[:, j], train, test, admit)
                vectors[key][test, b] = np.where(admit[test], u, vectors["H"][test, b])
        receipts[SITES[b]] = history
    arrays = {
        "speed": s[sel],
        "bearing": d[sel],
        "previous_speed": s[sel - 1][:, idx],
        "previous_direction": d[sel - 1][:, idx],
        **{k: serial(u[sel]) for k, u in vectors.items()},
    }
    for k in ("H", "L"):
        require(np.isfinite(arrays[k]).all(), "Unresolved virtual vector")
    stage.mkdir(exist_ok=True, parents=True)
    np.savez_compressed(
        stage / "panel.npz",
        sites=list(sites),
        utc=[v.isoformat() + "Z" for v in obs],
        **arrays,
    )
    rec = dict(
        targets=list(SITES),
        tree_library=lgb.__version__,
        hours=len(sel),
        origin=receipts,
        sha256_f64={k: digest(x) for k, x in arrays.items()},
    )
    save(data / "prior.json", rec)
    print(rec["sha256_f64"]["H"], rec["sha256_f64"]["L"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("project", "cache", "stage"):
        p.add_argument(name, type=Path)
    p.add_argument("--data", type=Path, default=HERE / "data")
    a = p.parse_args()
    derive(a.project, a.cache, a.stage, a.data)
