"""Time-indexed stack fluxes. Keep weak, unbracketed and resolved conditions separate."""

import argparse
from datetime import timedelta
from pathlib import Path

import numpy as np
from atmosphere_flow import ASSETS, LABELS, indexed, record, sha, tag
from window import COUNT, ROOT, file, install, read, require, save, slots, utc

# isort: split
# atmosphere_flow installs the transient solver modules.
import plume_rise as pr

SOURCES = ("ferrania", "cengio")
MID = np.arange(40, 651, 10, dtype=float)


def aliases(a):
    out = []
    for site in SOURCES:
        positions = np.array(
            [
                read(a.conditioned / f"tracer-{day}-{site}-wrf/input.json")[
                    "source_xy_m"
                ]
                for day in (5, 8)
            ]
        )
        np.testing.assert_array_equal(*positions)
        out.append(positions[0])
    return np.array(out)


def temperature(a, t, positions, first):
    reg = record(t, a.cache, first)
    return pr.sounding(
        t.day,
        t.hour,
        a.cache / "wrf-profiles" / file(t),
        a.cache / "wrf-aloft" / file(t),
        positions,
        MID,
        {utc(t): reg},
    )


def release(wind, met, temps, curve, pos):
    w = wind[MID == pr.H][0]
    spd = np.hypot(*wind.T)
    speed = float(np.linalg.norm(w))
    diagnostic = None
    issue = None
    offset = np.zeros(2) if speed < 0.5 else pr.SECTION * w / speed
    if speed < 0.5:
        issue = "weak"
    else:
        try:
            diagnostic = pr.diagnostic(MID, temps, spd, *met)
        except ValueError as exc:
            if str(exc) != "Unresolved stability iteration":
                raise
            issue = "iteration"
    if issue is not None and not min(curve) <= speed <= max(curve):
        profile = dict(
            kind="unresolved_" + issue, height_m=[pr.H], fraction=[1.0], mean_agl_m=pr.H
        )
    else:
        profile = pr.blend(curve, speed, diagnostic)
    if not issue:
        np.testing.assert_allclose(
            diagnostic["profile_speed_60_m_s"], speed, atol=1.0e-10
        )
    return dict(
        source_xy_m=pos.tolist(),
        offset_xy_m=offset.tolist(),
        injection_xy_m=(pos + offset).tolist(),
        wind_grid_m_s=w.tolist(),
        speed_m_s=speed,
        thermal=diagnostic,
        issue=issue,
        profile=profile,
    )


def shorter(q):
    p = q["profile"]
    return {
        **q,
        "profile": {k: v for k, v in p.items() if k not in ("height_m", "fraction")},
    }


def replay(curve, row):
    p = row["profile"]
    if p["kind"].startswith("unresolved"):
        require(row["issue"] and p["mean_agl_m"] == pr.H, "Unflagged unresolved row")
        return [pr.H], [1.0]
    result = pr.blend(curve, row["speed_m_s"], row["thermal"])
    require(shorter({"profile": result})["profile"] == p, "Changed release")
    return result["height_m"], result["fraction"]


def work(a):
    install(a.project)
    old = indexed()
    pos = aliases(a)
    results = {}
    curve = pr.make_curve(ROOT / "nearfield")
    prior = None
    path = a.work / "handoff"
    path.mkdir(exist_ok=True, parents=True)
    for i, t in enumerate(slots()):
        if i < a.first or i >= a.stop:
            continue
        name = tag(t)
        start = a.work / "flows" / (name + ".json")
        if not start.exists() and a.ready:
            break
        row = read(start)
        require(utc(t) == row["utc"], "Incorrect time")
        if prior is None:
            prior = temperature(a, t, pos, old)
        n = temperature(a, t + timedelta(hours=1), pos, old)
        theta = (prior + n) / 2.0
        prior = n
        weather = row["met"]["weather"]
        out = {}
        for key in LABELS:
            item = row["cases"][key]
            p = a.work / key / file(t)
            require(sha(p.read_bytes()) == item["met"], "Velocity receipt")
            with np.load(p) as data:
                np.testing.assert_array_equal(
                    np.c_[data["sites"].real, data["sites"].imag], pos
                )
                np.testing.assert_array_equal(data["z"], MID)
                fields = data["velocity"]
            result = {}
            for j, site in enumerate(SOURCES):
                met = [weather[k][j] for k in ("PBLH", "HFX", "UST", "PSFC")]
                d = release(fields[j], met, theta[j], curve, pos[j])
                np.testing.assert_allclose(
                    d["wind_grid_m_s"],
                    item["after"]["stack_grid"]["60"][j],
                    rtol=0.0,
                    atol=2.0e-14,
                )
                result[site] = shorter(d)
                levels, mass = replay(curve, result[site])
                np.testing.assert_allclose(
                    np.dot(levels, mass), d["profile"]["mean_agl_m"], rtol=1.0e-9
                )
            out[key] = dict(phi=item["sha256"]["phi"], sites=result)
        row = dict(utc=utc(t), met_sha256=row["met"]["sha256"], cases=out)
        dest = path / (name + ".json")
        if not dest.exists():
            save(dest, row)
        require(row == read(dest), "Changed handoff " + name)
        print(
            name,
            *[
                (q["profile"]["kind"], round(q["speed_m_s"], 3))
                for p in out.values()
                for q in p["sites"].values()
            ],
            flush=True,
        )
        results[name] = row
    if len(results) == COUNT:
        path = ASSETS / "handoff.json"
        if a.write:
            save(path, results)
        require(read(path) == results, "Release history mismatch")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("project", "cache", "conditioned", "work"):
        p.add_argument(k, type=Path)
    p.add_argument("--first", type=int, default=0)
    p.add_argument("--stop", type=int, default=COUNT)
    p.add_argument("--write", action="store_true")
    p.add_argument("--ready", action="store_true")
    work(p.parse_args())
