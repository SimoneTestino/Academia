"""Independent UTC point-sample check of WRF and OpenFOAM in Piemonte."""
import argparse
from datetime import datetime
import math
from pathlib import Path
import sys

import numpy as np
from scipy.spatial import Delaunay

from piemonte import expanded
from network import HERE, STEPS, TARGET, TRANSFORM, digest, read, save


def methods(coastal):
    private = HERE.parents[2] / "transport/coastal_december/conditioning/scripts"
    src = private if private.is_dir() else coastal / "Conditioning/scripts"
    sys.path[:0] = [str(src), str(coastal / "scripts")]
    import condition
    import regional_results
    condition.rr = regional_results
    regional_results.modules(coastal.parents[1])
    return condition


def native_samples(coastal, native, conditioned, obs):
    c = methods(coastal)
    g = c.Geometry(native, coastal)
    points = {}
    for key, row in obs["stations"].items():
        if not row["eligible"] or row["hours"][TARGET[1]]["speed_m_s"] is None:
            continue
        x, y = TRANSFORM(row["longitude"], row["latitude"])
        xy = complex(x, y)
        points[key] = dict(x_m=x, y_m=y, ground_m=float(g.sample(g.ground, xy)),
                           height_agl_m=float(g.sample(g.agl[..., 0], xy)), fields={})
    files = {"wrf_openfoam": native / "wrf-8/0/U", "rans": native / "wind-8/1300/U",
             "conditioned": conditioned / "wrf-8/0/U"}
    for mode, path in files.items():
        field = g.read(path)
        for sample in points.values():
            wind = g.wind(field, complex(sample["x_m"], sample["y_m"]))
            sample["fields"][mode] = [float(wind.real), float(wind.imag)]
    return dict(utc=TARGET[1], convention="east, north in m/s", stations=points,
                sha256={k: digest(v) for k, v in files.items()})


def weights(grid, row):
    x, y = grid["x_m"], grid["y_m"]
    pts = np.column_stack((x.ravel(), y.ravel()))
    tri = Delaunay(pts)
    xy = TRANSFORM(row["longitude"], row["latitude"])
    cell = tri.find_simplex(xy)
    if cell < 0:
        raise ValueError("Station outside native WRF grid")
    t = tri.transform[cell]
    w = t[:2] @ (xy - t[2])
    w = np.r_[w, 1 - w.sum()]
    idx = tri.simplices[cell]
    if min(w) < -1e-8:
        raise ValueError("Extrapolation")
    np.testing.assert_allclose(w @ pts[idx], xy, atol=1e-6, rtol=0)
    return idx, w


def summary(pairs):
    n = len(pairs)
    if not n:
        return {"n": 0}
    total = sum(v["speed_m_s"] for v, _ in pairs)
    err = [r["bias_m_s"] for _, r in pairs]
    direct = [r["dir_error_deg"] for _, r in pairs if r["dir_error_deg"] is not None]
    return dict(n=n, obs_mean_m_s=total/n, bias_m_s=sum(err)/n,
                mae_m_s=sum(map(abs, err))/n, rmse_m_s=math.sqrt(sum(v*v for v in err)/n),
                nmae_percent=100 * sum(map(abs, err))/total if total else None,
                nonzero_observed=sum(v["speed_m_s"] > 0 for v, _ in pairs),
                within_20pct=sum(r["abs_pct"] is not None and r["abs_pct"] <= 20 for _, r in pairs),
                matched_bearings=len(direct), mean_abs_angle_deg=sum(direct)/len(direct) if direct else None,
                obs_calm=sum(v["speed_m_s"] < .5 for v, _ in pairs),
                calm_hits=sum(v["speed_m_s"] < .5 and r["speed_m_s"] < .5 for v, r in pairs),
                calm_false_alarms=sum(v["speed_m_s"] >= .5 and r["speed_m_s"] < .5 for v, r in pairs))


def verify_fields(coastal, samples):
    """Tie the validation vectors to both transport calculations for each case."""
    for name in ("wrf", "rans", "conditioned"):
        directory = coastal / ("Conditioning/data" if name == "conditioned" else "data")
        key = "wrf_openfoam" if name == "wrf" else name
        for site in ("cengio", "ferrania"):
            data = read(directory / f"8-{site}-{name}.json")
            if data["native_wind_sha256"] != samples["sha256"][key]:
                raise ValueError(f"{site} {name} field does not match sampled OpenFOAM U")
    conditioning = read(coastal / "Conditioning/data/8-conditioned-stations.json")
    stations = read(HERE / "data/stations.json")["stations"]
    # Also check spatial separation, since different networks can reuse a mast.
    if not set(conditioning["donors"]) <= set(stations):
        raise ValueError("Unexpected conditioning inputs")
    d = min(math.hypot(s["x_m"] - stations[k]["x_m"], s["y_m"] - stations[k]["y_m"])
            for s in samples["stations"].values() for k in conditioning["donors"])
    if d <= 1000:
        raise ValueError("Station too close to a conditioning donor")
    return dict(native_wind_sha256=samples["sha256"], sources_per_field=2,
                nearest_conditioning_donor_m=round(d, 1))


def check(coastal, wrf, obs, samples, use_series):
    c = methods(coastal)
    if samples["utc"] != TARGET[1] or read(wrf / "source-8.json")["valid_utc"] != TARGET[1]:
        raise ValueError("Different WRF and OpenFOAM times")
    if len(samples["stations"]) != 6:
        raise ValueError("Verify the number of matching stations")
    identity = verify_fields(coastal, samples)
    with np.load(wrf / "native-8.npz") as grid:
        fields = np.stack([grid["u10"], grid["v10"]])[None, ...]
        times = [TARGET[1]]
        if use_series:
            with np.load(wrf / "surface-series.npz") as series:
                hours = [datetime.fromisoformat(str(v).replace("Z", "+00:00")) for v in series["utc"]]
                if (any(v.utcoffset().total_seconds() for v in hours)
                        or [v.replace(tzinfo=None) for v in hours[:96]] != list(STEPS)):
                    raise ValueError("Unexpected surface archive times")
                times = [t.isoformat() + "Z" for t in STEPS]
                wind = series["wind"][:96].astype(float)
                np.testing.assert_allclose(wind[times.index(TARGET[1])], fields[0], atol=2e-6)
                wind[times.index(TARGET[1])] = fields[0]
                fields = wind
        output, all_pairs, reasons, station_scores = {}, [], {}, {}
        flagged_zero_pairs = []
        for code, row in obs["stations"].items():
            if not row["eligible"]:
                reasons[code] = "sensor height differs from 10 m"
                continue
            idx, w = weights(grid, row)
            vectors = fields.reshape(len(times), 2, -1)[:, :, idx] @ w
            pairs = []
            for t, uv in zip(times, vectors):
                v = row["hours"][t]
                if v["speed_m_s"] is None:
                    if t in row["flagged_zero_utc"]:
                        zero = {"speed_m_s": 0.0, "from_deg": None}
                        flagged_zero_pairs.append((zero, c.diagnostics(complex(*uv), zero)))
                    if t == TARGET[1]:
                        reasons[code] = "speed flag " + v["speed_flag"]
                    continue
                stat = c.diagnostics(complex(*uv), v)
                pairs.append((v, stat))
                if t != TARGET[1]:
                    continue
                r = samples["stations"][code]
                np.testing.assert_allclose([r["x_m"], r["y_m"]], TRANSFORM(row["longitude"], row["latitude"]),
                                           rtol=0, atol=1e-6)
                output[code] = dict(name=row["name"], elevation_m=row["elevation_m"],
                    anemometer_height_m=row["anemometer_height_m"],
                    wrf_ground_m=float(grid["hgt"].ravel()[idx] @ w),
                    foam_ground_m=r["ground_m"], foam_height_agl_m=r["height_agl_m"],
                    observed=v, predicted={"wrf10": stat} | {
                        k: c.diagnostics(complex(*value), v) for k, value in r["fields"].items()})
            station_scores[code] = dict(name=row["name"], **summary(pairs))
            all_pairs.extend(pairs)
    scores = {k: summary([(r["observed"], r["predicted"][k]) for r in output.values()])
              for k in ("wrf10", "wrf_openfoam", "rans", "conditioned")}
    common = [v for v in output.values()
              if all(model["dir_error_deg"] is not None for model in v["predicted"].values())]
    for key, agg in scores.items():
        agg["shared_bearings"] = len(common)
        agg["common_mean_abs_angle_deg"] = (
            sum(v["predicted"][key]["dir_error_deg"] for v in common) / len(common)
            if common else None)
        residuals = sorted(abs(v["predicted"][key]["bias_m_s"]) for v in output.values())
        agg["top3_abs_error_share"] = sum(residuals[-3:]) / sum(residuals) if sum(residuals) else None
    return dict(utc=TARGET[1], transport_check=identity, stations=output, excluded_at_target=reasons, target_scores=scores,
                surface_first_utc=times[0], surface_last_utc=times[-1],
                wrf10_per_station=station_scores, wrf10_all_points=summary(all_pairs),
                sensitivity_including_flagged_zeros=summary(all_pairs + flagged_zero_pairs),
                extra_flagged_zero_count=len(flagged_zero_pairs))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("coastal", type=Path)
    p.add_argument("wrf", type=Path)
    p.add_argument("data", type=Path)
    p.add_argument("--native", type=Path)
    p.add_argument("--conditioned", type=Path)
    p.add_argument("--instant-only", action="store_true")
    args = p.parse_args()
    obs = expanded(read(args.data / "piemonte.json"))
    path = args.data / "piemonte-openfoam.json"
    if args.native:
        if not args.conditioned:
            p.error("--conditioned is required with --native")
        save(path, native_samples(args.coastal, args.native, args.conditioned, obs))
    save(args.data / "piemonte-check.json",
         check(args.coastal, args.wrf, obs, read(path), not args.instant_only))
