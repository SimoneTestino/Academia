"""Frozen site and calendar exclusions. Predictions in this diagnostic are scalar only."""

import argparse
import hashlib
import sys
from datetime import datetime
from pathlib import Path

import numpy as np
from pyproj import Proj
from terrain import OUT, ROOT, content, digest, read

sys.path.append(str(ROOT.parent / "scripts"))
from panel import SITES, install, require

START = datetime(2025, 12, 1)
LATER = datetime(2026, 12, 1)


def signature(a):
    x = np.ascontiguousarray(a, dtype="<f8")
    x[np.isnan(x)] = np.nan
    return hashlib.sha256(x.tobytes()).hexdigest()


def matrix(ts, weather, coarse, sites, terrain, speed, vec):
    h = np.array([t.hour + 0.5 for t in ts])[:, None]
    day = np.array([int(t.strftime("%j")) for t in ts])[:, None]
    daily = h * np.pi / 12
    annual = day * 2 * np.pi / 365
    timecols = [
        np.broadcast_to(k, speed.shape)
        for k in (np.sin(daily), np.cos(daily), np.sin(annual), np.cos(annual))
    ]
    base = np.stack(
        [speed, vec.real, vec.imag, *np.moveaxis(weather, -1, 0), *timecols], axis=-1
    )
    extra = np.full(speed.shape + (7,), np.nan)
    projection = Proj("EPSG:32632")
    for j, (k, r) in enumerate(sites.items()):
        g = terrain[k]
        np.testing.assert_allclose(
            g["utm32_m"], [r["x_m"], r["y_m"]], rtol=0, atol=0.002
        )
        height = g["local25"]["mean_m"]
        if g["local25"]["coverage"] >= 0.75 and height is not None:
            extra[:, j, 0] = height - coarse[j]
            extra[:, j, 1] = height - g["flow_station_m"]
        if g["local1000"]["coverage"] >= 0.75:
            extra[:, j, 2] = g["relative_m"]
            extra[:, j, 3] = g["local1000"]["std_m"]
        correction = projection.get_factors(
            r["longitude"], r["latitude"]
        ).meridian_convergence
        bearing = (np.angle(-1j * np.conj(vec[:, j]), deg=True) - correction) % 360
        ok = np.isfinite(bearing) & (abs(vec[:, j]) >= 0.5)
        sector = (np.floor((bearing[ok] + 11.25) / 22.5) % 16).astype(int)
        slopes = np.array([x["mean_deg"] for x in g["sectors"]], dtype=float)
        extra[ok, j, 4] = slopes[sector]
        extra[ok, j, 5] = slopes[(sector + 8) % 16]
        extra[ok, j, 6] = (
            slopes[(sector + 4) % 16] + slopes[(sector - 4) % 16]
        ) / 2 - slopes[sector]
    if np.isinf(base).any() or np.isinf(extra).any():
        raise ValueError("Infinite meteorological or terrain predictor")
    return base, np.concatenate([base, extra], axis=-1)


def predict(wf, time, sites, features, s, scalar):
    ids = list(sites)
    held = np.array([ids.index(k) for k in SITES])
    loc = np.array([v["x_m"] + 1j * v["y_m"] for v in sites.values()])
    train = np.array([t < START for t in time])
    valid = np.isfinite(scalar)
    fit = {}
    out = {
        m: np.full_like(scalar, np.nan)
        for m in ["regional", "gain", "weather", "terrain"]
    }
    groups = {}
    for j in range(len(ids)):
        refused = sorted(set(held) | {j})
        donors = np.min(abs(loc[:, None] - loc[refused]), axis=1) > 1000
        groups.setdefault(tuple(np.flatnonzero(donors).tolist()), []).append(j)
    for indices, test_sites in groups.items():
        donors = np.zeros(len(ids), bool)
        donors[list(indices)] = True
        trials = np.zeros(len(ids), bool)
        trials[test_sites] = True
        learn = train[:, None] & donors[None, :] & valid & np.isfinite(s)
        examine = (~train)[:, None] & trials[None, :] & valid
        require(
            not donors[held].any() and not (donors & trials).any(),
            "Station holdout failed",
        )
        require(
            not learn[~train].any() and not examine[train].any(),
            "Date exclusion failed",
        )
        require(np.min(abs(loc[donors, None] - loc[trials])) > 1000, "Geographic guard")
        # Construct the training labels by positive selection only.
        x = scalar[learn]
        y = s[learn]
        factor = float((x @ y) / (x @ x))
        nontraining = np.full_like(s, np.nan)
        nontraining[learn] = s[learn]
        out["regional"][examine] = scalar[examine]
        out["gain"][examine] = scalar[examine] * factor
        for label, values in zip(("weather", "terrain"), features, strict=True):
            guess = wf.model(values, nontraining, learn, examine, "regression_l1")
            out[label][examine] = np.maximum(guess, 0)
        for j in test_sites:
            fit[ids[j]] = dict(
                excluded=[ids[i] for i in np.flatnonzero(~donors)],
                training_hours=int(learn.sum()),
                gain=factor,
                labels_sha256=signature(y),
                paired_predictions_sha256=signature(
                    np.column_stack([p[~train, j] for p in out.values()])
                ),
            )
            print(
                "Holdout",
                ids[j],
                fit[ids[j]]["training_hours"],
                round(factor, 4),
                flush=True,
            )
    for prediction in out.values():
        np.testing.assert_array_equal(np.isfinite(prediction), valid & ~train[:, None])
    return fit, out


def score(wf, predictions, vector, raw, s, d):
    same = (
        np.isfinite(s) & np.isfinite(vector) & (abs(vector) > 1e-10) & np.isfinite(raw)
    )
    for p in predictions.values():
        same &= np.isfinite(p)
    if not same.any():
        return dict(n=0)
    # Retain the temporal cancellation within a model hour, even after scalar scaling.
    vectors = {k: vector[same] * (p[same] / raw[same]) for k, p in predictions.items()}
    y = s[same]
    bearing = d[same]
    observed = wf.as_vec(y, bearing)
    orient = np.isfinite(bearing) & (y >= 0.5)
    for v in vectors.values():
        orient &= abs(v) >= 0.5
    results = {
        k: wf.metrics(y, bearing, observed, p[same], vectors[k], orient)
        for k, p in predictions.items()
    }
    ok = same.reshape(-1, 24, same.shape[1]).all(axis=1)

    def daily(p):
        return np.sum(np.abs(p - s).reshape(-1, 24, same.shape[1]), axis=1)[ok]

    new = daily(predictions["terrain"])
    days = {}
    for k in ("regional", "gain", "weather"):
        delta = (new - daily(predictions[k])) / 24
        days[k] = dict(
            complete=len(delta),
            lower=int((delta < -1e-9).sum()),
            higher=int((delta > 1e-9).sum()),
            ties=int((abs(delta) <= 1e-9).sum()),
            median_mae_change_m_s=float(np.median(delta)) if len(delta) else None,
        )
    return dict(n=int(same.sum()), station_days_terrain_vs=days, fields=results)


def audit(project, cache):
    import lightgbm as lgb

    ico = install(project)
    import weak_flow as wf

    require(
        lgb.__version__ == "4.6.0" and wf.PRIMARY == SITES and wf.CALM == 0.5,
        "Protocol changed",
    )
    survey = read(OUT / "terrain.json")["sites"]
    sites, (s, d), _, ts = wf.read_panel(project, cache, ico / "data")
    thermal, coarse = wf.thermals(ts, sites, cache / "ICON", ico / "data")
    _, raw, lin, _ = wf.mosaic(cache / "ICON", sites, None, timestamps=ts, gaps=True)
    scalar, vector = wf.hourly(raw, lin)["linear"]
    t = ts[:-1]
    require(len(t) % 24 == 0 and t[0].hour == 0, "Incomplete UTC calendar")
    predictors = matrix(t, thermal, coarse, sites, survey, scalar, vector)
    notes, fields = predict(wf, t, sites, predictors, s, scalar)
    summary = {}
    for interval, indices in [
        ("year", [i for i, v in enumerate(t) if START <= v < LATER]),
        ("later", [i for i, v in enumerate(t) if v >= LATER]),
    ]:
        require(
            t[indices[0]].hour == 0
            and np.all(np.diff(indices) == 1)
            and len(indices) % 24 == 0,
            "Day boundaries",
        )

        def select(indices, columns):
            ix = np.ix_(indices, columns)
            return score(
                wf,
                {k: p[ix] for k, p in fields.items()},
                vector[ix],
                scalar[ix],
                s[ix],
                d[ix],
            )

        all_sites = select(indices, range(len(sites)))
        by = {k: select(indices, [j]) for j, k in enumerate(sites)}
        main = select(indices, [list(sites).index(k) for k in SITES])
        require(
            sum(p["n"] for p in by.values()) == all_sites["n"], "Station count mismatch"
        )
        summary[interval] = dict(
            start_utc=t[indices[0]].isoformat() + "Z",
            last_utc=t[indices[-1]].isoformat() + "Z",
            sites=by,
            all=all_sites,
            three=main,
        )
        print(interval, all_sites["n"], main["n"], flush=True)
    return dict(
        terrain_sha256=digest(OUT / "terrain.json"),
        training_start_utc=t[0].isoformat() + "Z",
        training_cutoff_exclusive_utc=START.isoformat() + "Z",
        estimator="LightGBM 4.6.0, L1, 100 iterations",
        parameters=wf.PARAMS,
        features_sha256=[signature(a) for a in predictors],
        fit=notes,
        panels=summary,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--write", action="store_true")
    a = parser.parse_args()
    content(OUT / "scores.json", audit(a.project, a.cache), a.write)
    print("Verified score report")


if __name__ == "__main__":
    main()
