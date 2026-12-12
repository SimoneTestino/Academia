"""Spatially blocked surface-wind diagnostics. No fitted station coefficients."""

import argparse
from datetime import datetime, timedelta, timezone
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.spatial.distance import cdist
from pyproj import Proj

from extract import bracket_interpolate, CRS
from hourly import SITES

PRIMARY = {code: name for name, (_, _, code) in SITES.items()}
CALM = 0.5
UTM = Proj("EPSG:32632")


def load(p):
    return json.loads(p.read_bytes())


def rotation(lon, lat):
    return np.exp(1j * np.deg2rad(UTM.get_factors(lon, lat).meridian_convergence))


def folds(ids, xy):
    primary = np.array([s in PRIMARY for s in ids])
    if primary.sum() != len(PRIMARY):
        raise ValueError("Incomplete primary evaluation")
    return np.where(
        primary, -1, (xy[:, 0] // 10000 + 2 * (xy[:, 1] // 10000)) % 5
    ).astype(int)


def eligible_donors(ids, xy):
    groups = folds(ids, xy)
    distances = cdist(xy, xy)
    mask = np.empty_like(distances, dtype=bool)
    for i, group in enumerate(groups):
        excluded = (groups == -1) | (groups == group)
        mask[i] = distances[excluded].min(axis=0) > 1000
    if mask[:, groups == -1].any() or np.diag(mask).any():
        raise ValueError("Held observations leaked into the analysis")
    return mask


def intervening_relief(xy, ground):
    """Excess ridge height along each straight station-to-station transect."""
    result = np.zeros((len(xy), len(xy)))
    for i, a in enumerate(xy):
        for j, b in enumerate(xy[:i]):
            segments = max(1, int(np.ceil(np.linalg.norm(a - b) / 250.0)))
            h = ground(np.linspace(a, b, segments + 1)[:, ::-1])
            result[i, j] = result[j, i] = np.max(h) - max(h[0], h[-1])
    return result


def reconstruction(
    ids, xy, h, grid, grid_h, stencil, rot, grid_rot, base, obs, relief=None
):
    """Apply the same spatial operator as the 3-D run at 10 m above ground.

    A single vector innovation for the hour is applied to both endpoints.
    Each evaluation uses a distinct training set determined only by location.
    """
    allowed = eligible_donors(ids, xy)
    if relief is not None:
        allowed &= relief <= 200.0
    w = np.exp(
        -0.5 * ((cdist(grid, xy) / 10000.0) ** 2 + ((grid_h[:, None] - h) / 200.0) ** 2)
    )
    inc = obs - base.mean(axis=0)
    inc0 = np.where(np.isfinite(inc), inc, 0)
    result = base.copy()
    for i in range(len(xy)):
        ix = np.flatnonzero(stencil[i])
        weight = w[ix] * allowed[i]
        delta = (inc0 @ weight.T) / (1.0 + np.isfinite(inc) @ weight.T)
        result[:, :, i] += (delta @ (stencil[i, ix] * grid_rot[ix])) / rot[i]
    return result


def scores(s, angle, pair, directional):
    real = np.isfinite(s)
    if not real.any() or not np.isfinite(pair).all():
        raise ValueError("No matching data or bad wind vector")
    pred = np.abs(pair).mean(axis=0)
    delta = (pred - s)[real]
    calm = s < CALM
    flag = (pred < CALM) & real
    d = np.degrees(np.angle(-1j * np.conj(pair.mean(axis=0)))) % 360
    err = np.abs((d - angle + 180) % 360 - 180)
    mae = float(np.abs(delta).mean())
    mean = float(s[real].mean())
    return dict(
        hours=int(real.sum()),
        mean_m_s=float(pred[real].mean()),
        observed_m_s=mean,
        bias_m_s=float(delta.mean()),
        mae_m_s=mae,
        nmae=mae / mean if mean else None,
        rmse_m_s=float(np.sqrt((delta**2).mean())),
        over_hours=int((delta > 0).sum()),
        direction_hours=int(directional.sum()),
        direction_mae_deg=float(err[directional].mean()) if directional.any() else None,
        observed_calms=int(calm.sum()),
        calm_hits=int((flag & calm).sum()),
        false_calms=int((flag & ~calm).sum()),
        missed_calms=int((calm & ~flag).sum()),
        daily=[
            dict(
                utc_day=5 + day,
                n=int(np.sum(v)),
                mae_m_s=float(np.mean(np.abs((pred - s)[day * 24 : day * 24 + 24][v]))),
            )
            for day, v in enumerate(real.reshape(4, 24))
            if v.any()
        ],
    )


def verify(data, net, mesh):
    rows = load(net)["stations"]
    base = load(data / "hourly-input.json")
    archive = np.load(data / "surface-series.npz")
    grid = np.load(data / "native-5.npz")
    transport = np.load(mesh)
    start = datetime(2026, 12, 5, tzinfo=timezone.utc)
    times = [
        (start + timedelta(hours=i)).strftime("%Y-%m-%dT%H:%M:%SZ") for i in range(97)
    ]
    if archive["utc"].tolist() != times or [t["utc"] for t in base] != times:
        raise ValueError("UTC endpoint mismatch")
    x, y = transport["x_m"], transport["y_m"]
    ids, omitted, loc = [], {}, []
    for k, s in sorted(rows.items()):
        if not s["eligible"] or "mazzucca" in s["name"].lower():
            omitted[k] = "ineligible or neutral inlet"
            continue
        a, b = CRS.transform(s["longitude"], s["latitude"])
        if not (x[0] <= a <= x[-1] and y[0] <= b <= y[-1]):
            omitted[k] = "outside common mesh"
            continue
        if not any(
            (s["hours"].get(t) or {}).get("speed_m_s") is not None for t in times[:-1]
        ):
            omitted[k] = "no speed"
            continue
        ids.append(k)
        loc.append([a, b])
    xy = np.array(loc)
    groups = folds(ids, xy)
    ll = np.array([[rows[k]["longitude"], rows[k]["latitude"]] for k in ids])
    rot = rotation(*ll.T)
    h = transport["ground_m"].astype(float)
    g = (h[1:, 1:] + h[1:, :-1] + h[:-1, 1:] + h[:-1, :-1]) / 4
    # Retain exactly the four cell centres surrounding each instrument.
    cells = np.zeros_like(g, dtype=bool)
    for a, b in xy:
        i, j = np.searchsorted(x, a), np.searchsorted(y, b)
        i, j = max(i, 1), max(j, 1)
        cells[j - 1 : j + 1, i - 1 : i + 1] = True
    gx, gy = np.meshgrid(x, y)
    targets = np.c_[gx[cells], gy[cells]]
    rg = rotation(*CRS.transform(*targets.T, direction="INVERSE"))
    coef = np.zeros((*g.shape, len(targets)))
    coef[cells] = np.eye(len(targets))
    stencil = RegularGridInterpolator((y, x), coef)(xy[:, ::-1])
    np.testing.assert_allclose(stencil.sum(axis=1), 1)
    gh = stencil @ g[cells]
    points = np.c_[grid["x_m"].ravel(), grid["y_m"].ravel()]
    wind = archive["wind"].reshape(97, 2, -1)
    field = wind[:, 0].astype(float) + 1j * wind[:, 1]
    direct = bracket_interpolate(points, field, xy)
    heights = bracket_interpolate(points, grid["hgt"].ravel(), xy)
    mask = grid["land"].ravel()
    weight = bracket_interpolate(points, mask, xy)
    land = bracket_interpolate(points, field * mask, xy) / np.where(
        weight > 1e-8, weight, np.nan
    )
    remapped = (bracket_interpolate(points, field, targets) * rg) @ stencil.T / rot

    def series(key):
        return np.array(
            [
                [(rows[k]["hours"].get(t) or {}).get(key) for k in ids]
                for t in times[:-1]
            ],
            dtype=float,
        )

    s, d = series("speed_m_s"), series("from_deg")
    if np.any(s < 0):
        raise ValueError("Negative wind speed")
    resolved = (s >= CALM) & (d > 0) & (d <= 360)
    obs = np.where(
        resolved, -1j * s * np.exp(-1j * np.deg2rad(d)), np.where(s == 0, 0j, np.nan)
    )

    def endpoints(v):
        return np.stack((v[:-1], v[1:]))

    raw = endpoints(remapped)
    relief = intervening_relief(xy, RegularGridInterpolator((y, x), g))

    def predict(ob, ridge=None):
        return reconstruction(
            ids, xy, gh, targets, g[cells], stencil, rot, rg, raw, ob, ridge
        )

    adjusted = predict(obs)
    screened = predict(obs, relief)
    # A hostile perturbation of all withheld reports must leave held-out predictions invariant.
    for group in np.unique(groups):
        hide = (groups == group) | (groups == -1)
        other = predict(np.where(hide[None, :], 1000 + 1000j, obs))
        np.testing.assert_allclose(
            adjusted[:, :, groups == group],
            other[:, :, groups == group],
            atol=1e-12,
            rtol=0,
        )
    direct, land = endpoints(direct), endpoints(land)
    common = resolved.copy()
    for vector in [direct, raw, adjusted, screened]:
        common &= np.abs(vector.mean(axis=0)) >= CALM
    legacy = load(data / "station-scores.json")
    report = dict(
        start_utc=times[0],
        end_exclusive_utc=times[-1],
        calm_below_m_s=CALM,
        surface_only=True,
        station_invariance_test=True,
        excluded=omitted,
        stations={},
    )
    for i, key in enumerate(ids):
        row = rows[key]
        station = {
            k: row.get(k)
            for k in (
                "name",
                "network",
                "latitude",
                "longitude",
                "elevation_m",
                "anemometer_height_m",
            )
        }
        station.update(
            fold="holdout" if groups[i] == -1 else "group" + str(groups[i]),
            mesh_ground_m=float(gh[i]),
            wrf_ground_m=float(heights[i]),
            wrf_sea_weight=float(np.clip(1.0 - weight[i], 0, 1)),
        )
        station["screened_paths_m"] = {
            ids[j]: float(delta)
            for j, delta in enumerate(relief[i])
            if delta > 200.0 and eligible_donors(ids, xy)[i, j]
        }
        for name, pair in [
            ("native", direct),
            ("grid", raw),
            ("analysis", adjusted),
            ("screened", screened),
            ("land_only", land),
        ]:
            if name == "land_only" and (weight[i] < 1e-8 or weight[i] >= 1.0 - 1e-8):
                continue
            directions = common[:, i].copy()
            if name == "land_only":
                directions &= np.abs(pair[:, :, i].mean(axis=0)) >= CALM
            station[name] = scores(s[:, i], d[:, i], pair[:, :, i], directions)
        if key in PRIMARY:
            name = PRIMARY[key]
            reference = np.array([b["wind_en_m_s"][name] for b in base])
            np.testing.assert_allclose(
                direct[0, :, i],
                reference[:-1, 0] + 1j * reference[:-1, 1],
                atol=2e-6,
                rtol=0,
            )
            np.testing.assert_allclose(
                station["native"]["nmae"], legacy[name]["nmae"], atol=1e-6, rtol=0
            )
        report["stations"][key] = station
    return report


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("data", type=Path)
    ap.add_argument("network", type=Path)
    ap.add_argument("mesh", type=Path)
    args = ap.parse_args()
    result = verify(args.data, args.network, args.mesh)
    text = json.dumps(result, indent=2, allow_nan=False)
    (args.data / "surface-verification.json").write_text(text + "\n")
    for code, row in result["stations"].items():
        print(
            code,
            row["name"],
            *(
                round(row[m]["nmae"] * 100, 2)
                if row[m]["nmae"] is not None
                else "undefined"
                for m in ("native", "grid", "analysis")
            ),
        )
