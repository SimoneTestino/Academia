"""Paired wind diagnostics. See DESIGN.md. Point coefficients never enter a flow computation."""

import argparse
from datetime import datetime
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from panels import YEARS, times
from get_icon import LAT, LON, LOWER, index, read_checked

sys.path.append(str(Path(__file__).resolve().parents[2] / "scripts"))
from skill_check import metrics, CALM, PRIMARY

TRAIN = 30 * 24
MIN_PAIRS = round(0.8 * TRAIN)
SHRINK = 24.0


def bearing(vec):
    return np.angle(-1j * np.conj(vec), deg=True) % 360


def sectors(vec):
    code = np.floor(((bearing(vec) + 22.5) % 360) / 45).astype(int)
    return np.where(abs(vec) >= CALM, code, 8)


def as_vec(s, d):
    return np.where(s == 0, 0j, -1j * s * np.exp(-1j * np.deg2rad(d)))


def fit(x, vector, measured, direction, *, hours=TRAIN):
    """Fit speed and rotation independently, without a calm classifier or a free intercept."""
    if len(x) != hours or any(
        a.shape != x.shape for a in (vector, measured, direction)
    ):
        raise ValueError("A complete fitting month is required")
    valid = np.isfinite(measured) & np.isfinite(x)
    n = int(valid.sum())
    if n < int(np.ceil(0.8 * hours)):
        return None
    scale = (x[valid] ** 2).sum()
    if scale <= 0:
        return None
    pooled = (x[valid] * measured[valid]).sum() / scale
    strength = SHRINK * scale / n
    codes = sectors(vector)
    avg = np.full(9, pooled)
    angles = np.zeros(9)
    samples = []
    for i in range(8):
        mask = (codes == i) & valid
        avg[i] = (np.sum(x[mask] * measured[mask]) + pooled * strength) / (
            np.sum(x[mask] ** 2) + strength
        )
        rotate = mask & np.isfinite(direction) & (measured >= CALM)
        delta = np.deg2rad(bearing(vector[rotate]) - direction[rotate])
        angles[i] = np.angle(SHRINK + np.exp(1j * delta).sum())
        samples.append([int(mask.sum()), int(rotate.sum())])
    if not np.all(np.isfinite(avg)) or (avg < 0).any():
        raise ValueError("Invalid sensitivity coefficient")
    return dict(
        n=n,
        pooled=float(pooled),
        speed=avg.tolist(),
        rotation_deg=np.degrees(angles).tolist(),
        counts=samples,
    )


def apply(coeff, x, vec):
    sec = sectors(vec)
    k = np.array(coeff["speed"])[sec]
    angles = np.deg2rad(np.array(coeff["rotation_deg"])[sec])
    return {
        "pooled": (x * coeff["pooled"], vec * coeff["pooled"]),
        "sectors": (x * k, vec * k * np.exp(1j * angles)),
    }


def mosaic(cache, sites, year, *, timestamps=None, gaps=False):
    ts = times(year) if timestamps is None else timestamps
    xy = np.array([(r["latitude"], r["longitude"]) for r in sites.values()])
    j = np.argmin(abs(LAT[:, None] - xy[:, 0]), axis=0)
    i = np.argmin(abs(LON[:, None] - xy[:, 1]), axis=0)
    time = np.array(
        [(t - datetime(1970, 1, 1)).total_seconds() // 3600 for t in ts], dtype=int
    )
    raw = np.full((2, len(ts), len(xy)), np.nan)
    linear = np.full((len(ts), len(xy)), np.nan + 1j * np.nan)
    for num in range(index(ts[0]), index(ts[-1]) + 1):
        m = np.flatnonzero(time // 96 == num)
        q = time[m] % 96
        a, b = [read_checked(cache, k, num) for k in LOWER]
        i0, i1, j0, j1 = a[0]["crop"]
        if (
            a[0]["crop"] != b[0]["crop"]
            or not ((j >= j0) & (j < j1) & (i >= i0) & (i < i1)).all()
        ):
            raise ValueError("Station outside native data support")
        for idx, r in enumerate([a, b]):
            raw[idx, m] = r[1][j - j0, i - i0][:, q].T
        grid = as_vec(a[1].astype(float), b[1].astype(float))
        linear[m] = RegularGridInterpolator((LAT[j0:j1], LON[i0:i1]), grid)(xy)[:, q].T
    if not gaps and not (np.isfinite(raw).all() and np.isfinite(linear).all()):
        raise ValueError("Missing or incomplete ICON intervals")
    r, z = read_checked(cache, "static", 0)
    i0, _, j0, _ = r["crop"]
    h = z[j - j0, i - i0]
    surface = np.where(h == -999, 0, h)
    coords = np.c_[LAT[j], LON[i], surface, h == -999]
    # Keep the declared 0.1 m/s precision of the archive at decimal thresholds.
    # Promote to double before calculating vector means and relative errors.
    np.testing.assert_allclose(raw[0], np.round(raw[0], 1), rtol=0, atol=0.00001)
    raw[0] = np.round(raw[0], 1)
    return ts, raw, linear, coords


def crosscheck(reference, keys, ts, raw, coords):
    baseline = json.loads(reference.read_bytes())["icon"]["stations"]
    first = ts.index(datetime(2026, 12, 5))
    count = 0
    for j, k in enumerate(keys):
        req = baseline[k]
        np.testing.assert_allclose(
            coords[j, :3],
            [req[n] for n in ("latitude", "longitude", "elevation")],
            rtol=0,
            atol=0.00001,
        )
        s, d = raw[:, first : first + 97, j]
        np.testing.assert_allclose(s, req["speed_m_s"], rtol=0, atol=0.00001)
        np.testing.assert_allclose(
            (d - req["from_deg"] + 180) % 360 - 180, 0, rtol=0, atol=0.00001
        )
        count += len(s)
    return count


def exposure(project, cache, data):
    wrf = project / "Transport/Coastal_December/WRF"
    sites = json.loads((wrf / "Network/data/stations.json").read_bytes())["stations"]
    inputs = json.loads((data / "panels.json").read_bytes())
    for y in YEARS:
        ts, raw, linear, c = mosaic(cache / "ICON", sites, y)
        with np.load(cache / f"measurements-{y}.npz") as r:
            if list(sites) != r["sites"].tolist() or r["t"].tolist() != [
                t.isoformat() + "Z" for t in ts[:-1]
            ]:
                raise ValueError("Paired time or station order changed")
            speed, d = r["speed"], r["direction"]
        for j, k in enumerate(sites):
            sig = hashlib.sha256(
                np.column_stack([speed[:, j], d[:, j]]).astype("<f8").tobytes()
            ).hexdigest()
            if sig != inputs[f"{y}-{k}"]["data_sha256"]:
                raise ValueError("Observation matrix changed")
        if y == 2026:
            result = crosscheck(
                wrf / "data/alternate-input.json", list(sites), ts, raw, c
            )
            print("Replicated API vector pairs", result, flush=True)
        yield y, sites, raw, linear, c, speed, d


def hourly(raw, linear):
    def avg(a):
        return (a[:-1] + a[1:]) * 0.5

    v = as_vec(*raw)
    return {"nearest": (avg(raw[0]), avg(v)), "linear": (avg(abs(linear)), avg(linear))}


def evaluate(s, d, fields, span):
    s, d = s[span], d[span]
    if not np.isfinite(s).any():
        return dict(n=0)
    now = {k: (x[span], v[span]) for k, (x, v) in fields.items()}
    obs = as_vec(s, d)
    common = np.isfinite(d)
    for _, v in now.values():
        common &= abs(v) >= CALM
    result = {k: metrics(s, d, obs, x, v, common) for k, (x, v) in now.items()}
    out = dict(n=int(np.isfinite(s).sum()), scores=result)
    if "sectors" in now:
        prev, points = now["nearest"], now["sectors"]
        loss = abs(points[0] - s) - abs(prev[0] - s)
        valid = np.isfinite(loss)
        daily = [
            float(a[np.isfinite(a)].mean()) if np.isfinite(a).any() else None
            for a in loss.reshape(-1, 24)
        ]
        b, c = result["nearest"], result["sectors"]
        out.update(
            days_better=sum(1 for v in daily if v is not None and v < 0),
            days_observed=sum(v is not None for v in daily),
            paired_delta_mae_m_s=float(loss[valid].mean()),
            improves_all=(
                all(
                    b[k] is not None and c[k] is not None and c[k] < b[k]
                    for k in ["mae_m_s", "direction_mae_deg", "vector_mae_m_s"]
                )
                and all(c[k] <= b[k] for k in ("false_calms", "missed_calms"))
            ),
        )
    return out


def describe(s, d, forecast):
    near, v = forecast["nearest"]
    coeff = fit(near[:TRAIN], v[:TRAIN], s[:TRAIN], d[:TRAIN])
    if coeff is not None:
        forecast.update(apply(coeff, near, v))
    result = evaluate(s, d, forecast, slice(TRAIN, None))
    result["november_valid"] = int(np.isfinite(s[:TRAIN]).sum())
    result["response"] = coeff
    if not result["n"]:
        return result
    common = s.copy()
    last = np.r_[np.nan, s[:-1]]
    last_d = np.r_[np.nan, d[:-1]]
    common[~np.isfinite(last)] = np.nan
    last_d[~np.isfinite(common)] = np.nan
    current_d = np.where(np.isfinite(common), d, np.nan)
    forecasts = {**forecast, "last_hour": (last, as_vec(last, last_d))}
    result["common_persistence"] = evaluate(
        common, current_d, forecasts, slice(TRAIN, None)
    )
    if coeff is not None:
        result["daily"] = []
        for i in range(TRAIN, len(s), 24):
            day = evaluate(s, d, forecast, slice(i, i + 24))
            if day["n"]:
                result["daily"].append(
                    [
                        1 + (i - TRAIN) // 24,
                        day["n"],
                        *[day["scores"][k]["mae_m_s"] for k in ("nearest", "sectors")],
                    ]
                )
        # Jackknife estimates reweight by available hours, not by station.
        q = np.array(result["daily"])
        if len(q) > 1:
            w = q[:, 1]
            loss = w * (q[:, 3] - q[:, 2])
            excl = (loss.sum() - loss) / (w.sum() - w)
            result["without_one_day_delta_range_m_s"] = [
                float(excl.min()),
                float(excl.max()),
            ]
    return result


def pool(values):
    out = {}
    for name in ("nearest", "linear", "pooled", "sectors"):
        a = [r["scores"][name] for r in values]
        n = sum(x["pairs"] for x in a)
        obs = sum(x["pairs"] * x["mean_observed_m_s"] for x in a)
        total = sum(x["pairs"] * x["mae_m_s"] for x in a)
        out[name] = dict(
            hours=n,
            stations=len(a),
            mae_m_s=total / n,
            nmae=total / obs,
            sites_under20=sum(x["nmae"] is not None and x["nmae"] <= 0.2 for x in a),
            median_station_nmae=float(
                np.median([x["nmae"] for x in a if x["nmae"] is not None])
            ),
            **{
                k: sum(x[k] for x in a)
                for k in (
                    "positive",
                    "within20",
                    "observed_calms",
                    "calm_hits",
                    "false_calms",
                )
            },
        )
    return out


def study(a):
    rows = {}
    for y, sites, raw, linear, c, s, d in exposure(a.project, a.cache, a.data):
        fc = hourly(raw, linear)
        result = {}
        for j, k in enumerate(sites):
            values = {name: (p[:, j], v[:, j]) for name, (p, v) in fc.items()}
            out = describe(s[:, j], d[:, j], values)
            out["name"] = sites[k]["name"]
            out["grid"] = {
                "lat": c[j, 0],
                "lon": c[j, 1],
                "m": c[j, 2],
                "sea": bool(c[j, 3]),
                "station_m": sites[k]["elevation_m"],
            }
            if y == 2026 and k in PRIMARY:
                out["intervals"] = {
                    f"{f}-{t}": evaluate(
                        s[:, j],
                        d[:, j],
                        values,
                        slice(TRAIN + 24 * (f - 1), TRAIN + 24 * t),
                    )
                    for f, t in ((1, 4), (5, 8), (9, 13), (14, 15))
                }
            result[k] = out
        eligible = [r for r in result.values() if r["response"] and r["n"]]
        overall = pool(eligible)
        rows[y] = dict(test_days=YEARS[y], sites=result, overall=overall)
        print(
            y,
            "sites with training & test pairs",
            len(eligible),
            "joint gains",
            sum(r["improves_all"] for r in eligible),
        )
        for site in PRIMARY:
            r = result[site]
            print(
                site,
                r["n"],
                " | ".join(
                    f"{k}: {v['nmae']:.1%} ∠{v['direction_mae_deg']:.1f}°"
                    for k, v in r["scores"].items()
                ),
            )
        print(
            "Network",
            [(k, round(v["nmae"], 3), v["sites_under20"]) for k, v in overall.items()],
        )
    dest = a.data / "skill.json"
    dest.write_text(
        json.dumps(rows, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    )
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("project", "cache", "data"):
        p.add_argument(key, type=Path)
    study(p.parse_args())
