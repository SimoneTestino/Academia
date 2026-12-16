"""Independent thermal sensitivity at a fixed handoff distance in both valleys.

The diagnostic deliberately omits stack-tip downwash and the external-building wake.
The OpenFOAM flux response is a distinct calculation with buildings. Neither model
runs a regulatory dispersion assessment. See COUPLING.md for the comparison plan.
"""

from pathlib import Path
import argparse
import hashlib
import json
import math
import numpy as np
from scipy.interpolate import LinearNDInterpolator

from wind_sequence import CENTRES, setup, stamp, digest
from aloft import verify

EPA = {
    "document": "EPA-454/B-26-003",
    "section": "5.6",
    "equations": [91, 95, 96, 97, 98, 99],
    "url": "https://gaftp.epa.gov/aqmg/SCRAM/models/preferred/aermod/aermod_mfd.pdf#page=95",
    "pdf_sha256": "2552f49db15ad0c2728ab47f0806703578fb62511f3f7d28e732596c17f5c9d8",
    "release": "26135",
    "procedures": ["prise.f DELTAH, SBLRIS, CBLPRD", "calc2.f DISTF"],
    "code_url": "https://gaftp.epa.gov/Air/aqmg/SCRAM/models/preferred/aermod/aermod_source.zip",
    "code_sha256": "5092c1d68b77d9407c9f67d497b440a79d2ee746f9ed6515a63ad4a5b11cd8ed",
}
G, CP, R = 9.80665, 1005.0, 287.05
SECTION = 150.0
H = 60.0
RAD = math.sqrt(
    (100000 / 3600)
    * (413.15 / 273.15)
    * math.exp(G * H / (R * 283.15))
    / (math.pi * 7.9)
)
FROZEN = {
    3: "coarse-800-3-damped",
    4: "coarse-800-4",
    6: "coarse-800-6",
    8: "coarse-800-8",
}


def flux(t_air_K, t_stack_K=413.15, velocity=7.9, radius=RAD):
    """Fixed outlet momentum parameter [m4 s-2] and buoyancy parameter [m4 s-3]."""
    if not 200 < t_air_K < t_stack_K or not velocity > 0 or not radius > 0:
        raise ValueError("Unsupported outlet")
    return (
        t_air_K / t_stack_K * (velocity * radius) ** 2,
        G * velocity * radius**2 * (1 - t_air_K / t_stack_K),
    )


def free(speed, fm, fb, x=SECTION):
    """Unobstructed direct source, eq. 91. No indirect or penetrated contribution."""
    if min(speed, fb, x) <= 0 or fm < 0:
        raise ValueError("Require a heated jet and nonzero crosswind")
    return ((3 * fm * x / speed**2 + 1.5 * fb * x**2 / speed**3) / 0.6**2) ** (1 / 3)


def stable(speed, fm, fb, n, ust, x=SECTION):
    """Eqs. 95–99. Do not select the negative inverse tangent root in eq. 96."""
    if min(speed, fb, ust, n, x) <= 0:
        raise ValueError("Non-positive input to stable branch")
    b = 0.7 * n
    a = min(b * x / speed, math.atan2(fm * b, -fb))
    # 2 sin^2(a/2) is numerically stable where 1-cos(a) cancels.
    directed = 2.66 * (
        fb / (n * n * speed) * (b * fm / fb * math.sin(a) + 2 * math.sin(a / 2) ** 2)
    ) ** (1 / 3)
    length = fb / (speed * ust * ust)
    limits = {
        "distance": directed,
        "stable_final": 2.66 * (fb / (speed * n * n)) ** (1 / 3),
        "neutral": 1.2 * length**0.6 * (H + 1.2 * length) ** 0.4,
        "calm": 4 * fb**0.25 / n**0.75,
    }
    return limits


def diagnostic(z, theta, spd, pbl, sensible, ust, pressure):
    """Approximate the local rise, iterating between stack and half-rise levels."""
    if not (
        np.all(np.isfinite([z, theta, spd]))
        and np.all(np.diff(z) > 0)
        and z[0] < H
        and z[-1] > 500
        and np.all(spd >= 0)
        and ust > 0
        and pbl > 0
    ):
        raise ValueError("Invalid atmospheric column")
    dth = np.gradient(theta, z)

    def met(h):
        if not z[0] <= h <= z[-1]:
            raise ValueError("Plume outside available profile")
        return np.array([np.interp(h, z, f) for f in (theta, dth, spd)])

    t0, g0, u0 = base = met(H)
    if u0 < 0.5:
        raise ValueError("No direction under weak flow")
    tair = t0 * (pressure / 100000.0) ** (R / CP) - G * H / CP
    fm, fb = flux(tair)
    direct = free(u0, fm, fb)
    sh = sensible <= 0 or pbl <= H
    dh = direct
    limits = {"free": direct}
    it = 0
    start = direct
    if sh and g0 > 0:
        start = min(direct, *stable(u0, fm, fb, (G * g0 / t0) ** 0.5, ust).values())
        dh = start
        for it in range(1, 81):
            t, grad, u = 0.5 * (base + met(H + 0.5 * dh))
            limits = {"free": direct}
            if grad > 0:
                limits.update(stable(u, fm, fb, (G * grad / t) ** 0.5, ust))
            new = min(limits.values())
            if abs(dh - new) <= 0.0001 * max(1.0, new):
                dh = new
                break
            dh = 0.5 * (dh + new)
        else:
            raise ValueError("Unresolved stability iteration")
    if dh <= 0 or dh > direct * (1 + 1e-8):
        raise ValueError("Inconsistent rise limit")
    return dict(
        mean_agl_m=float(H + dh),
        free_direct_agl_m=float(H + direct),
        stack_only_agl_m=float(H + start),
        limiter=min(limits, key=limits.get),
        stable_evaluated=bool(sh and g0 > 0),
        stable_gradient_missing=bool(sh and g0 <= 0),
        iterations=it,
        theta_gradient_at_stack_K_m=float(g0),
        profile_speed_60_m_s=float(u0),
        PBLH_m=float(pbl),
        HFX_W_m2=float(sensible),
        UST_m_s=float(ust),
        ambient_60_C=float(tair - 273.15),
        fm_m4_s2=float(fm),
        fb_m4_s3=float(fb),
    )


def read(path):
    return json.loads(path.read_bytes())


def make_curve(root):
    sections = {}
    base = None
    for speed, name in FROZEN.items():
        path = root / (name + ".json")
        d = read(path)
        case = d["geometry"]
        np.testing.assert_allclose(
            [
                d["speed_m_s"],
                case["height_m"],
                case["ambient_C"],
                case["outlet_C"],
                case["radius_m"],
                case["outlet_m_s"],
                case["nominal_Nm3_h"],
            ],
            [speed, H, 10, 140, RAD, 7.9, 100000],
            rtol=1.0e-10,
        )
        last = d["records"][-1]
        plane = last["plane"]
        if (
            not d["passed"]
            or len(last["checks"]) != 10
            or not all(last["checks"].values())
        ):
            raise ValueError(f"{name} did not meet the acceptance checks")
        if base is None:
            base = (d["mesh"], plane["height_m"], d["generator"])
        if base != (d["mesh"], plane["height_m"], d["generator"]):
            raise ValueError("Mixed geometries in near-field ensemble")
        fractions = plane["flux_fraction"]
        if (
            min(fractions) < 0
            or not abs(sum(fractions) - 1) < 1.0e-10
            or plane["plane_m"] != SECTION
        ):
            raise ValueError("Unusable flux transfer")
        np.testing.assert_allclose(
            np.dot(fractions, plane["height_m"]), plane["mean_agl_m"], rtol=1.0e-9
        )
        sections[speed] = dict(
            configuration=name,
            sha256=digest(path),
            fraction=fractions,
            mean_agl_m=plane["mean_agl_m"],
            height_m=plane["height_m"],
            unobstructed_diagnostic_m=H + free(speed, *flux(283.15)),
        )
    return sections


def blend(curve, speed, thermal):
    """Only interpolate between two converged sections. No extrapolation."""
    speeds = sorted(curve)
    if speed < speeds[0] or speed > speeds[-1]:
        return dict(
            kind="rise_only",
            height_m=[thermal["mean_agl_m"]],
            fraction=[1.0],
            mean_agl_m=thermal["mean_agl_m"],
        )
    k = max(1, int(np.searchsorted(speeds, speed)))
    lo, hi = speeds[k - 1 : k + 1]
    w = (speed - lo) / (hi - lo)
    v = (1 - w) * np.array(curve[lo]["fraction"]) + w * np.array(curve[hi]["fraction"])
    levels = curve[lo]["height_m"]
    if min(v) < 0 or abs(sum(v) - 1) > 1.0e-10:
        raise ValueError("Invalid blended profile")
    return dict(
        kind="heated_CFD",
        height_m=levels,
        fraction=v.tolist(),
        mean_agl_m=float(v @ levels),
        brackets_m_s=[lo, hi],
        upper_weight=float(w),
    )


def sounding(day, hour, w0, w1, location, midpoints, receipts):
    """At each source interpolate vertically in every WRF column first, then horizontally."""
    key = stamp(day, hour)
    record, extended = receipts[key]
    if verify(record, w1) != extended:
        raise ValueError("WRF upper profile changed")
    with np.load(w0) as f, np.load(w1) as h:
        sig = hashlib.sha256()
        for k in sorted(f.files):
            if f[k].dtype.kind == "f":
                sig.update(k.encode() + b" " + f[k].astype("<f8").tobytes())
        if sig.hexdigest() != record["arrays_sha256"] or str(f["utc"]) != key:
            raise ValueError("Base profiles changed")
        np.testing.assert_array_equal(f["z"], h["z"][: len(f["z"])])
        xy = np.column_stack([f[t].ravel() for t in ("x_m", "y_m")])
        th = h["theta"].reshape(len(h["z"]), -1)
        z = h["z"].reshape(len(h["z"]), -1)
        if z[0].max() > midpoints.min() or z[-1].min() < midpoints.max():
            raise ValueError("Insufficient heights for interpolation")
        vv = np.vstack(
            [np.interp(midpoints, a, b) for a, b in zip(z.T, th.T, strict=True)]
        )
        return LinearNDInterpolator(xy, vv)(location)


def calculate(a):
    _, rr, c, geo = setup(a.project, a.native)
    positions = {
        site: read(a.case / f"tracer-5-{site}-wrf/input.json")["source_xy_m"]
        for site in ("cengio", "ferrania")
    }
    for site, xy in positions.items():
        np.testing.assert_array_equal(
            xy, read(a.case / f"tracer-8-{site}-wrf/input.json")["source_xy_m"]
        )
    receipts = {
        e["utc"]: (e, u)
        for e, u in zip(
            read(a.data / "profiles.json")["hours"],
            read(a.data / "aloft.json")["hours"],
            strict=True,
        )
    }
    curve = make_curve(a.data / "nearfield")
    rows = {}
    mid = np.arange(40, 651, 10, dtype=float)
    for day, centre in CENTRES.items():
        previous = None
        for hour in range(centre - 6, centre + 7):
            tag = f"{day:02d}-{hour:02d}.npz"
            data = sounding(
                day,
                hour,
                a.low / tag,
                a.upper / tag,
                np.array(list(positions.values())),
                mid,
                receipts,
            )
            if previous is not None:
                key = f"{day:02d}-{hour - 1:02d}"
                state = read(a.sequence / (key + ".json"))
                if (
                    state["utc"] != stamp(day, hour - 1)
                    or state["carrier"] != "regional"
                ):
                    raise ValueError("Wrong wind")
                with np.load(a.sequence / (key + ".wind.npz")) as d:
                    for idx, (site, pos) in enumerate(positions.items()):
                        p = complex(*pos)
                        z = geo.sample(geo.agl, p)
                        vec = geo.sample(d["uvw"][..., :2], p)
                        speeds = np.hypot(*[np.interp(mid, z, v) for v in vec.T])
                        reference = state["site_wind_at_60_m"][site]
                        np.testing.assert_allclose(
                            speeds[mid == H][0], reference["speed_m_s"], rtol=1e-6
                        )
                        # The scalar plume-rise proxy uses wind at the original stack, not the receptor.
                        thermal = diagnostic(
                            mid,
                            (data[idx] + previous[idx]) / 2,
                            speeds,
                            *[
                                geo.sample(d[k], p)
                                for k in ("PBLH", "HFX", "UST", "PSFC")
                            ],
                        )
                        w = np.array(reference["utm_m_s"])
                        inject = np.array(pos) + SECTION * w / np.linalg.norm(w)
                        source = blend(curve, reference["speed_m_s"], thermal)
                        row = dict(
                            site=site,
                            utc=state["utc"],
                            source_xy_m=pos,
                            injection_xy_m=inject.tolist(),
                            wind=reference,
                            diagnostic=thermal,
                            hybrid=source,
                            phi_sha256=state["projection"]["sha256"]["phi"],
                        )
                        rows[key + "-" + site] = row
            previous = data
    if len(rows) != 48:
        raise ValueError("Need all release intervals")
    report = {
        "description": "Thermal sensitivity at 150 m in the two 12 h episodes. Idealised fixed heat and geometry.",
        "reference": EPA,
        "anchors": curve,
        "releases": rows,
    }
    content = json.dumps(report, indent=2, allow_nan=False) + "\n"
    if a.check:
        if a.output.read_text() != content:
            raise ValueError("Thermal releases changed")
    else:
        a.output.write_text(content)
    for day in CENTRES:
        for site in positions:
            group = [
                d
                for d in rows.values()
                if d["site"] == site and d["utc"].startswith(f"2026-12-{day:02d}")
            ]
            print(
                day,
                site,
                sum(r["hybrid"]["kind"] == "heated_CFD" for r in group),
                "CFD, stable calculations",
                sum(r["diagnostic"]["stable_evaluated"] for r in group),
                "min/max centre",
                *[
                    round(fn(r["hybrid"]["mean_agl_m"] for r in group), 2)
                    for fn in (min, max)
                ],
            )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in (
        "project",
        "native",
        "case",
        "data",
        "low",
        "upper",
        "sequence",
        "output",
    ):
        p.add_argument(key, type=Path)
    p.add_argument("--check", action="store_true")
    calculate(p.parse_args())
