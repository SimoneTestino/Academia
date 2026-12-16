"""Fixed-space, later-date checks for the wind reconstruction. See PROTOCOL.md."""

import argparse
from datetime import datetime, timedelta
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.spatial.distance import cdist

PRIMARY = ("ME00338", "ME00200", "ME00045")
METHODS = ("native", "regional", "anchor")
CALM = 0.5
RADIUS = 10000.0
RELIEF = 200.0


def read(path):
    return json.loads(path.read_bytes())


def numbers(values):
    return {k: (float(v) if np.isfinite(v) else None) for k, v in values.items()}


def observations(records, dates):
    def series(k):
        return np.array(
            [[(row.get(t) or {}).get(k) for row in records] for t in dates], dtype=float
        )

    s, d = series("speed_m_s"), series("from_deg")
    if (s < 0).any():
        raise ValueError("Invalid negative wind speed")
    resolved = (s >= CALM) & (d > 0) & (d <= 360)
    # A calm with unknown direction does not supply an invented vector.
    vec = np.where(
        resolved, -1j * s * np.exp(-1j * np.deg2rad(d)), np.where(s == 0, 0j, np.nan)
    )
    return s, np.where(resolved, d, np.nan), vec


def prepare(project, net, data, use_test):
    from extract import CRS, bracket_interpolate
    from surface_verification import rotation

    cc = project / "Transport/Coastal_December"
    wrf = cc / "WRF"
    stations = read(net)["stations"]
    base = read(wrf / "Network/data/stations.json")["stations"]
    if set(base) != set(stations) or len(stations) != 19:
        raise ValueError("Unexpected network")
    if use_test:
        extension = read(data / "omirl.json")["stations"]
        for code in stations:
            s = stations[code]
            if set(s["hours"]) & set(extension[code]["hours"]):
                raise ValueError("Overlapping date partitions")
            s["hours"].update(extension[code]["hours"])
    origin = datetime(2026, 12, 5)
    n = 216 if use_test else 96
    dates = [(origin + timedelta(hours=i)).isoformat() + "Z" for i in range(-1, n + 1)]
    maz = read(wrf / "Network/data/context.json")["stations"]["1043"]
    a = read(data / "valley.json")["hours"]
    ids = list(PRIMARY) + sorted(set(stations) - set(PRIMARY))
    sites = [stations[c] for c in ids] + [maz]
    for code in ids:
        for key in ("latitude", "longitude", "name", "eligible"):
            if stations[code][key] != base[code][key]:
                raise ValueError("Station attributes changed from baseline")
    lonlat = np.array([(s["longitude"], s["latitude"]) for s in sites])
    xy = np.column_stack(CRS.transform(*lonlat.T))
    rot = rotation(*lonlat.T)
    with np.load(cc / "data/mesh.npz") as mesh:
        x, y = mesh["x_m"], mesh["y_m"]
        z = mesh["ground_m"].astype(float)
    g = (z[1:, 1:] + z[1:, :-1] + z[:-1, 1:] + z[:-1, :-1]) * 0.25
    # Sparse representation of the four-cell stencil at every instrument.
    mask = np.zeros_like(g, dtype=bool)
    for xe, yn in xy:
        i, j = np.searchsorted(x, xe), np.searchsorted(y, yn)
        if not (1 <= i < len(x) and 1 <= j < len(y)):
            raise ValueError("Station outside elevation support")
        mask[j - 1 : j + 1, i - 1 : i + 1] = True
    gx, gy = np.meshgrid(x, y)
    nodes = np.c_[gx[mask], gy[mask]]
    nodes_rot = rotation(*CRS.transform(*nodes.T, direction="INVERSE"))
    coef = np.zeros((*g.shape, len(nodes)))
    coef[mask] = np.eye(len(nodes))
    stencil = RegularGridInterpolator((y, x), coef)(xy[:, ::-1])
    np.testing.assert_allclose(stencil.sum(axis=1), 1)
    h = stencil @ g[mask]
    with np.load(wrf / "data/native-5.npz") as d:
        src = np.c_[d["x_m"].ravel(), d["y_m"].ravel()]
    with np.load(wrf / "data/surface-series.npz") as d:
        times, wind = d["utc"].tolist(), d["wind"]
    if use_test:
        with np.load(data / "surface.npz") as d:
            if times[-1] != str(d["utc"][0]):
                raise ValueError("Mismatched surface archives")
            np.testing.assert_array_equal(wind[-1], d["wind"][0])
            times += d["utc"][1:].tolist()
            wind = np.concatenate((wind, d["wind"][1:]), axis=0)
        receipts = read(data / "wrf.json")
        if [r["utc"] for r in receipts] != times[96:]:
            raise ValueError("WRF provenance mismatch")
        if any(
            hashlib.sha256(w.astype("<f4").tobytes()).hexdigest() != r["wind_sha256"]
            for r, w in zip(receipts, wind[96:], strict=True)
        ):
            raise ValueError("Corrupt wind subset")
    if times != dates[1:]:
        raise ValueError("Unexpected UTC sequence")
    w = wind.reshape(n + 1, 2, -1)
    vec = w[:, 0].astype(float) + 1j * w[:, 1]
    direct = bracket_interpolate(src, vec, xy)
    remapped = bracket_interpolate(src, vec, nodes)
    base_station = (remapped * nodes_rot) @ stencil.T / rot

    def endpoints(v):
        return np.stack((v[:-1], v[1:]))

    v = endpoints(base_station)
    s, d, obs = observations([stations[k]["hours"] for k in ids], times[:-1])
    ms, md, mv = (a[:, 0] for a in observations([a], dates))
    separation = cdist(xy[:3], xy).min(axis=0)
    if np.min(separation[3:]) <= 1000:
        raise ValueError("Target exclusion radius violated")
    weights = np.exp(
        -0.5 * ((cdist(nodes, xy) / RADIUS) ** 2 + ((g[mask, None] - h) / RELIEF) ** 2)
    )

    def regional(o):
        error = o[:, 3:] - v.mean(axis=0)[:, 3:-1]
        factors = weights[:, 3:-1]
        inc = (
            np.where(np.isfinite(error), error, 0)
            @ factors.T
            / (1.0 + np.isfinite(error) @ factors.T)
        )
        return v + (inc * nodes_rot) @ stencil.T / rot

    reg = regional(obs)
    attack = obs.copy()
    attack[:, :3] = 1000 - 3000j
    np.testing.assert_array_equal(reg, regional(attack))
    anchor_weight = (weights[:, -1] * nodes_rot) @ stencil.T / rot

    def anchored(r, shift=0, local=False):
        measured = mv[1 + shift : 1 + shift + n]
        diff = (
            (measured[:, None] - r.mean(axis=0))
            if local
            else (measured - r.mean(axis=0)[:, -1])[:, None]
        )
        return r + np.where(np.isfinite(diff), diff, 0) * anchor_weight

    methods = dict(
        native=endpoints(direct),
        regional=reg,
        anchor=anchored(reg),
        earlier_label=anchored(reg, -1),
        later_label=anchored(reg, 1),
        local_wind=anchored(reg, local=True),
    )
    for k in methods:
        methods[k] = methods[k][:, :, :3]
    return (
        (s[:, :3], d[:, :3], obs[:, :3]),
        methods,
        dict(
            sites=[
                dict(
                    code=k,
                    name=stations[k]["name"],
                    elevation_m=stations[k]["elevation_m"],
                    mesh_m=float(h[i]),
                    distance_Mazzucca_m=float(np.linalg.norm(xy[i] - xy[-1])),
                    anchor_weight=float(abs(anchor_weight[i])),
                )
                for i, k in enumerate(ids[:3])
            ],
            hours=times[:-1],
            anchor=mv[1:-1],
            anchor_speed=ms[1:-1],
            anchor_direction=md[1:-1],
        ),
    )


def field_values(pair):
    return np.abs(pair).mean(axis=0), pair.mean(axis=0)


def angle_loss(vector, obs_from):
    predicted = np.degrees(np.angle(-1j * np.conj(vector))) % 360
    return np.abs((predicted - obs_from + 180) % 360 - 180)


def metrics(s, d, v, pred, vec, common):
    valid = np.isfinite(s) & np.isfinite(pred)
    error = pred[valid] - s[valid]
    if not valid.any():
        raise ValueError("No matching hourly speeds")
    orient = common & np.isfinite(vec) & (abs(vec) >= CALM)
    vector = np.isfinite(v) & np.isfinite(vec)
    calm = (s < CALM) & valid
    flag = (pred < CALM) & valid
    total = float(s[valid].sum())
    return dict(
        pairs=int(valid.sum()),
        mean_observed_m_s=float(s[valid].mean()),
        mean_estimated_m_s=float(pred[valid].mean()),
        bias_m_s=float(error.mean()),
        mae_m_s=float(np.mean(abs(error))),
        rmse_m_s=float(np.sqrt(np.mean(error**2))),
        nmae=float(abs(error).sum() / total) if total > 0 else None,
        within20=int(
            np.sum((abs(error) <= 0.20 * s[valid] + 1.0e-12) & (s[valid] > 0))
        ),
        positive=int(((s > 0) & valid).sum()),
        direction_pairs=int(orient.sum()),
        direction_mae_deg=float(angle_loss(vec[orient], d[orient]).mean())
        if orient.any()
        else None,
        vector_pairs=int(vector.sum()),
        vector_mae_m_s=float(abs(vec[vector] - v[vector]).mean())
        if vector.any()
        else None,
        observed_calms=int(calm.sum()),
        calm_hits=int((calm & flag).sum()),
        false_calms=int((~calm & flag).sum()),
        missed_calms=int((calm & ~flag).sum()),
    )


def sensitivity(daily):
    # A descriptive leave-one-day-out check, not a population confidence interval.
    blocks = np.array(
        [r["anchor"]["mae_m_s"] - r["regional"]["mae_m_s"] for r in daily]
    )
    return dict(
        days_improved=int(np.sum(blocks < 0)),
        days=len(blocks),
        delta_mae_daily_m_s=blocks.tolist(),
        delta_mae_excluding_one_day_m_s=[
            float(np.delete(blocks, i).mean()) for i in range(len(blocks))
        ],
    )


def summary(obs, methods, meta, start, end):
    s, d, v = [arr[start:end] for arr in obs]
    fields = {k: field_values(x[:, start:end]) for k, x in methods.items()}
    common = np.isfinite(d)
    for k in METHODS:
        common &= np.abs(fields[k][1]) >= CALM

    def evaluate(j, rows):
        def col(a):
            return a[rows, j]

        scores = {
            k: metrics(col(s), col(d), col(v), col(p), col(r), col(common))
            for k, (p, r) in fields.items()
        }
        if j == 0:
            scores["mazzucca"] = metrics(
                col(s),
                col(d),
                col(v),
                meta["anchor_speed"][start:end][rows],
                meta["anchor"][start:end][rows],
                col(common),
            )
        return scores

    table = {}
    for j, key in enumerate(PRIMARY):
        scores = evaluate(j, slice(None))
        days = [evaluate(j, slice(i, i + 24)) for i in range(0, end - start, 24)]
        b, c = scores["regional"], scores["anchor"]

        def enough(k):
            return b[k] is not None and c[k] is not None and c[k] < b[k]

        skill = all(
            enough(k) for k in ("mae_m_s", "vector_mae_m_s", "direction_mae_deg")
        ) and all(c[k] <= b[k] for k in ("false_calms", "missed_calms"))
        table[key] = dict(
            scores=scores,
            daily=days,
            robustness=sensitivity(days),
            improved_against_regional=skill,
        )
    return dict(
        start=meta["hours"][start],
        last=meta["hours"][end - 1],
        valid_anchor_vectors=int(np.isfinite(meta["anchor"][start:end]).sum()),
        sites=table,
    )


def run(project, net, data, test):
    sys.path.insert(0, str(project / "Transport/Coastal_December/WRF/scripts"))
    obs, methods, meta = prepare(project, net, data, test)
    earlier = read(
        project / "Transport/Coastal_December/WRF/data/surface-verification.json"
    )
    report = dict(
        stations=meta["sites"], development=summary(obs, methods, meta, 0, 96)
    )
    for code, rec in report["development"]["sites"].items():
        for key, prior in (("native", "native"), ("regional", "analysis")):
            for field in ("mae_m_s", "nmae", "bias_m_s", "rmse_m_s"):
                np.testing.assert_allclose(
                    rec["scores"][key][field],
                    earlier["stations"][code][prior][field],
                    rtol=0,
                    atol=1e-8,
                )
    if test:
        report["later_days"] = summary(obs, methods, meta, 96, 216)
    for period in ("development", "later_days"):
        if period not in report:
            continue
        print(period)
        for k, r in report[period]["sites"].items():
            print(k, "improved", r["improved_against_regional"])
            for name in (*METHODS, "mazzucca"):
                if name in r["scores"]:
                    q = r["scores"][name]
                    print(
                        name,
                        *(
                            round(x, 3) if x is not None else "–"
                            for x in [
                                q[field]
                                for field in (
                                    "mae_m_s",
                                    "nmae",
                                    "direction_mae_deg",
                                    "vector_mae_m_s",
                                    "observed_calms",
                                    "calm_hits",
                                    "false_calms",
                                    "within20",
                                )
                            ]
                        ),
                    )
    name = "scores.json" if test else "development.json"
    (data / name).write_text(
        json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    )
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("project", "network", "data"):
        p.add_argument(key, type=lambda s: Path(s).resolve())
    p.add_argument("--development-only", action="store_true")
    args = p.parse_args()
    run(args.project, args.network, args.data, not args.development_only)
