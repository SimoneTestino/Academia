"""Compare scalar wind estimates at Dego with paired OMIRL hourly observations."""
import argparse
from collections import defaultdict
from datetime import datetime
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from regimes import PASS, VALLEY, parse, wind_class


def metrics(observed, estimates):
    error = np.asarray(estimates) - np.asarray(observed)
    if not len(error):
        raise ValueError("Empty comparison")
    return {
        "n": len(error), "bias": float(error.mean()), "mae": float(abs(error).mean()),
        "rmse": float(np.sqrt(np.mean(error**2))),
        "over": int((error > 1e-8).sum()), "under": int((error < -1e-8).sum()),
        "ties": int((abs(error) <= 1e-8).sum()),
    }


def station_hours(cache, intervals):
    sources, hours = {}, {}
    for period in intervals:
        paired = {}
        for code in (PASS, VALLEY):
            file = cache / f"{code}_{period}.csv"
            paired[code], _, receipt = parse(file)
            sources[file.name] = receipt["sha256"]
        intersection = paired[PASS]["speed"].keys() & paired[VALLEY]["speed"].keys()
        for time in sorted(intersection):
            assert time.year == int(period[:4]) and time not in hours
            assert "_" not in period or time.month == int(period[-2:])
            speed = paired[PASS]["speed"][time]
            local = paired[VALLEY]["speed"][time]
            sector = wind_class(speed, paired[PASS]["direction"].get(time)) or "UNKNOWN"
            local_class = wind_class(local, paired[VALLEY]["direction"].get(time)) or "UNKNOWN"
            hours[time] = (speed, local, sector, local_class)
    return hours, sources


def fit_line(rows):
    x, y = np.array(rows).T
    dx = x - x.mean()
    variance = dx @ dx
    slope = max(0.0, float(dx @ (y-y.mean()) / variance)) if variance > 1e-10 else 0.0
    return float(y.mean() - slope * x.mean()), slope


def fit(train, hours):
    groups, monthly = defaultdict(list), defaultdict(list)
    all_pairs = []
    for t in train:
        speed, local, sector, _ = hours[t]
        groups[sector, t.hour // 6].append((speed, local))
        monthly[t.month, t.hour // 6].append(local)
        all_pairs.append((speed, local))
    global_line = fit_line(all_pairs)
    lines = {k: fit_line(v) for k,v in groups.items() if len(v) >= 30}
    climate = {k: float(np.mean(v)) for k,v in monthly.items()}
    assert len(climate) == 48
    return lines, global_line, climate


def evaluated(times, hours, parameters, cases=None):
    lines, global_line, climate = parameters
    groups = defaultdict(list)
    for t in times:
        speed, local, sector, local_class = hours[t]
        intercept, slope = lines.get((sector, t.hour // 6), global_line)
        estimates = {"pass": speed, "climatology": climate[t.month, t.hour // 6],
                     "transfer": max(0.0, intercept + slope*speed)}
        if cases is not None:
            row = cases[t]
            assert local == row["dego"]["observed_speed_m_s"]
            assert speed == row["cadibona"]["observed_speed_m_s"]
            assert local_class == row["wind_class"]
            estimates["rans"] = row["dego"]["model_speed_m_s"]
        groups["all"].append((local, estimates))
        groups[local_class].append((local, estimates))
    result = {}
    for klass, rows in groups.items():
        target = [obs for obs, _ in rows]
        result[klass] = {k: metrics(target, [est[k] for _,est in rows]) for k in rows[0][1]}
    return result


def parse_time(value):
    return datetime.strptime(value, "%Y-%m-%dT%H:%MZ")


def run(cache, index):
    fields = json.loads(index.read_bytes())["cases"]
    cases = {parse_time(row["utc_start"]): row for row in fields}
    exclusion = set(cases) | {parse_time(row["selected_utc_start"]) for row in fields}
    assert len(cases) == len(fields) == 36
    hours, sources = station_hours(cache, ["2021","2022","2023","2024","2025","2026_11"])
    train = sorted(t for t in hours if t.year <= 2024 and t not in exclusion)
    test_2025 = sorted(t for t in hours if t.year == 2025 and t not in exclusion)
    test_nov = sorted(t for t in hours if t.year == 2026)
    cohorts = [set(train), set(test_2025), set(test_nov), set(cases)]
    assert all(not a & b for i,a in enumerate(cohorts) for b in cohorts[i+1:])
    parameters = fit(train, hours)
    phases = {"catalogue": evaluated(sorted(cases), hours, parameters, cases),
              "year_2025": evaluated(test_2025, hours, parameters),
              "nov_2026": evaluated(test_nov, hours, parameters)}
    for station in ["dego","cadibona"]:
        keys = ("station_elevation_m","model_agl_m","ground_model_m","cell_distance_m")
        for key in keys:
            assert len({r[station][key] for r in fields}) == 1
    return {
        "unit": "m/s", "quantity": "hourly horizontal wind speed at Dego-Girini",
        "input_sha256": {index.name: sha256(index.read_bytes()).hexdigest(), **sources},
        "catalogue_times_excluded": len(exclusion),
        "periods": {name: {"n": len(period), "first_utc": period[0].isoformat()+"Z",
                           "last_utc": period[-1].isoformat()+"Z"}
                    for name,period in [("train",train),("year_2025",test_2025),("nov_2026",test_nov)]},
        "fitted_pass_sector_utc_block_count": len(parameters[0]),
        "sampling": {station: {key: fields[0][station][key] for key in keys} for station in ["dego","cadibona"]},
        "sites": {"instrument_height_above_ground_m": None, "inlet_reference_agl_m": 10,
                  "first_layer_sampling": "horizontal speed at nearest cell centre"},
        "cases_iteration_limit": sum(r["termination"]=="iteration limit" for r in fields),
        "scores": phases,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("cache", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("--index", type=Path, default=HERE.parent/"assets/index.json")
    args = cli.parse_args()
    result = run(args.cache, args.index)
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False)+"\n")
    for phase, values in result["scores"].items():
        print(phase, json.dumps(values["all"]))
