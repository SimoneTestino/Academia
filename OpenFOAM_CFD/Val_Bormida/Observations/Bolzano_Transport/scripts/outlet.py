"""Evaluate the effect of replacing published block values with outlet measurements."""

import argparse
from datetime import datetime, timedelta
from math import pi
from pathlib import Path
from zipfile import ZipFile

import basin as b
import flow
import numpy as np
from basin import ensure

DOI = "https://doi.org/10.1594/PANGAEA.898756"
DATA = b.HERE / "data"


def read_file(p, table):
    with ZipFile(p) as archive:
        content = archive.read(
            "datasets/BTEX_incinerator.tab"
            if table
            else "OriginalFiles/BTEX_Incinerator.dat"
        )
    body = [
        line.decode("ascii").split()
        for line in content.splitlines()
        if line.startswith(b"46.")
    ]
    out = {}
    for lat, lon, z, t, q, vq, temp, vt in body:
        ensure(
            (float(lon), float(lat)) == b.LOCATION and float(z) == 307,
            "Outlet coordinates",
        )
        stamp = datetime.fromisoformat(t)
        ensure(stamp not in out and float(vq) == float(vt) == 100, "Outlet data flags")
        out[stamp] = (float(q), float(temp))
    ensure(
        len(out) == 49
        and sorted(out)
        == [datetime(2017, 2, 14) + timedelta(minutes=30 * i) for i in range(49)],
        "Outlet clock",
    )
    return out, b.digest(content)


def records(archives):
    for k, d in flow.INPUT.items():
        ensure(b.sha(archives / k) == d, "Campaign archive changed")
    x, tab = read_file(archives / "series.zip", True)
    y, dat = read_file(archives / "original.zip", False)
    ensure(x == y, "Outlet data versions disagree")
    return x, dict(source=DOI, rows=len(x), published_sha=tab, original_sha=dat)


def operating(i, series, radius):
    end = b.climate((i // 3 + 1) * 3)
    ensure(
        b.climate(i) < end and (end - b.climate(i)).total_seconds() <= 1800,
        "Half-hour support",
    )
    q, temp = series[end]
    speed = q / 3600 * ((temp + 273.15) / 273.15) / (pi * radius**2)
    ensure(0 < speed < 20 and 100 < temp < 200, "Outlet range")
    return dict(velocity=speed, t_stack_K=temp + 273.15)


def compare(a):
    import pulse
    import sample
    import summarize

    b.activate(a.project)
    from plume_rise import RAD

    series, source = records(a.archives)
    inputs = {}
    for key in ("M", "A"):
        weights = np.asarray(
            [
                pulse.pulse(i, 15, True).sum() * 15 if (i < 33) == (key == "M") else 0
                for i in range(b.STEPS)
            ]
        )
        values = np.asarray(
            [
                [operating(i, series, RAD)[k] for k in ("velocity", "t_stack_K")]
                for i in range(b.STEPS)
            ]
        )
        velocity, temp = np.average(values, axis=0, weights=weights)
        inputs[key] = dict(
            kg=float(weights.sum()),
            mean_speed_m_s=float(velocity),
            mean_temperature_C=float(temp - 273.15),
        )
    result = dict(source=source, diameter_m=2 * RAD, release_weighted=inputs)
    if a.probe:
        print(result)
        return
    results = {}
    registry = []
    for test in ("outlet", "block"):
        budget, pred, scores = summarize.inputs(DATA, 250, test)
        results[test] = dict(
            budget=budget,
            results={
                ed: {
                    h: {z: summarize.compact(v) for z, v in sub.items()}
                    for h, sub in box.items()
                }
                for ed, box in scores.items()
            },
        )
        registry.append(pred)
    first, second = [
        b.read(DATA / ("pulse-" + test + "-250.json")) for test in ("outlet", "block")
    ]
    ensure(
        all(
            r["phi"] == s["phi"] and r["input_kg"] == s["input_kg"]
            for r, s in zip(first["intervals"], second["intervals"], strict=True)
        ),
        "Changed wind or tracer",
    )
    ensure(
        results["block"]["budget"]["charge"] == results["outlet"]["budget"]["charge"],
        "Changed thermal support",
    )
    result.update(
        scenarios=results,
        measured_minus_block_pptv=summarize.comparisons(
            registry, sample.read_samples(a), False
        ),
    )
    p = DATA / "operating-point.json"
    if a.write:
        b.save(p, result)
    ensure(result == b.read(p), "Updated campaign sensitivity")
    for k in ("M", "A"):
        print(k, result["measured_minus_block_pptv"]["table"][k]["cell"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("archives", type=Path)
    p.add_argument("--probe", action="store_true")
    p.add_argument("--write", action="store_true")
    compare(p.parse_args())
