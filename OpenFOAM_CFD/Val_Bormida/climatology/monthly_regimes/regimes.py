"""Rank monthly observed wind classes, join measured weather and select actual UTC hours."""
import argparse
import calendar
import csv
from collections import Counter, defaultdict
from datetime import datetime, timedelta
import hashlib
import io
import json
import math
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from summarise import parse, stamp

VALLEY, PASS = "ME00338", "ME00200"
SECTORS = ("N", "NE", "E", "SE", "S", "SW", "W", "NW")
YEARS = range(2021, 2026)

def read_weather(path):
    body = path.read_bytes()
    receipt = json.loads(path.with_suffix(".json").read_text())
    assert hashlib.sha256(body).hexdigest() == receipt["sha256"]
    text = body.decode("cp1252")
    assert "(W/m2)" in text and "(Gradi_C)" in text
    values = {"temperature_C": {}, "irradiance_W_m2": {}}
    key = None
    for row in csv.reader(io.StringIO(text)):
        if not row:
            continue
        if row[0] == "Stazione":
            assert row[1] == "DEGO - GIRINI"
        elif row[0] == "Parametro":
            key = {"TEMPERATURA": "temperature_C", "RADIAZIONE": "irradiance_W_m2"}[row[1].split()[0]]
        elif len(row) == 5 and row[-1] == "Sì":
            start, end = stamp(row[0]), stamp(row[1])
            val = float(row[2])
            assert start.year == receipt["year"] and end-start == timedelta(hours=1) and start.minute == 0
            assert key and row[3] == "Tutti i dati" and math.isfinite(val) and start not in values[key]
            if key == "irradiance_W_m2" and val < 0:
                continue
            values[key][start] = val
    return values

def wind_class(speed, bearing):
    if speed < 0.5:
        return "CALM"
    if bearing is None or not 0 < bearing <= 360:
        return None
    return SECTORS[int((bearing+22.5)//45) % 8]

def quartiles(values):
    return [round(float(x), 3) for x in np.percentile(values, [25, 50, 75])]

def describe(hours, label, valley, cross, weather):
    complete = sorted(t for t in hours if all(t in series for series in weather.values()))
    if not complete:
        raise ValueError(f"No paired weather for {label}")
    speed = np.array([valley["speed"][t] for t in complete])
    temp, radiation = [np.array([weather[k][t] for t in complete]) for k in ("temperature_C", "irradiance_W_m2")]
    # Use a compact angular deviation within each 45-degree sector, also for the north wrap.
    features = [speed, temp, radiation]
    min_scales = [0.1, 1.0, 25.0]
    if label != "CALM":
        centre = 45*SECTORS.index(label)
        departure = np.array([(valley["direction"][t]-centre+180) % 360-180 for t in complete])
        features.append(departure)
        min_scales.append(5.0)
    arr = np.column_stack(features)
    q25, q50, q75 = np.percentile(arr, [25, 50, 75], axis=0)
    dist = np.square((arr-q50)/np.maximum(q75-q25, min_scales)).sum(axis=1)
    order = np.argsort(dist, kind="stable")
    def record(idx):
        t = complete[idx]
        pass_speed = cross["speed"].get(t)
        pass_bearing = cross["direction"].get(t)
        if pass_speed is None or wind_class(pass_speed, pass_bearing) in ("CALM", None):
            pass_bearing = None
        return dict(utc_start=t.isoformat(timespec="minutes")+"Z", speed_m_s=valley["speed"][t],
            from_deg=None if label=="CALM" else valley["direction"][t], temperature_C=float(temp[idx]),
            irradiance_W_m2=float(radiation[idx]), cadibona_speed_m_s=pass_speed, cadibona_from_deg=pass_bearing)
    primary = record(order[0])
    result = dict(wind_class=label, wind_hours=len(hours), joint_weather_hours=len(complete),
        conditional_q25_q50_q75=dict(speed_m_s=quartiles(speed), temperature_C=quartiles(temp), irradiance_W_m2=quartiles(radiation)),
        representative=primary)
    if primary["cadibona_from_deg"] is None:
        for rank,idx in enumerate(order[1:],2):
            alternative=record(idx)
            if alternative["cadibona_from_deg"] is not None:
                result["forcing_alternative"] = {**alternative, "rank_within_joint_sample":rank,
                    "primary_score":float(dist[order[0]]),"alternative_score":float(dist[idx])}
                break
    return result

def build(cache):
    series = {code: {"speed": {}, "direction": {}} for code in (VALLEY, PASS)}
    weather = {"temperature_C": {}, "irradiance_W_m2": {}}
    hashes = {}
    for year in YEARS:
        for code in series:
            path = cache / f"{code}_{year}.csv"
            wind, _, receipt = parse(path)
            hashes[path.name] = receipt["sha256"]
            for field in wind:
                assert all(t.year == year for t in wind[field])
                series[code][field].update(wind[field])
        path = cache / f"weather-{VALLEY}-{year}.csv"
        for field, values in read_weather(path).items():
            weather[field].update(values)
        hashes[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    valley = series[VALLEY]
    months = []
    for month in range(1, 13):
        groups = defaultdict(list)
        counts = Counter()
        for instant, speed in valley["speed"].items():
            if instant.month != month:
                continue
            counts["valid_speed"] += 1
            label = wind_class(speed, valley["direction"].get(instant))
            if label:
                groups[label].append(instant)
            else:
                counts["unclassified_wind"] += 1
        ranked = sorted(groups, key=lambda k: (-len(groups[k]), k))
        total = sum(len(v) for v in groups.values())
        chosen = []
        for rank, label in enumerate(ranked[:3], start=1):
            item = describe(groups[label], label, valley, series[PASS], weather)
            item.update(rank=rank, share_of_classified=round(len(groups[label])/total, 6))
            chosen.append(item)
        assert total+counts["unclassified_wind"] == counts["valid_speed"]
        months.append(dict(month=month, expected_hours=sum(calendar.monthrange(y,month)[1]*24 for y in YEARS),
            classified_wind_hours=total, valid_speed_hours=counts["valid_speed"],
            rejected_direction_hours=counts["unclassified_wind"],
            temperature_hours=sum(t.month==month for t in weather["temperature_C"]),
            irradiance_hours=sum(t.month==month for t in weather["irradiance_W_m2"]),
            class_counts={k:len(groups[k]) for k in ranked}, regimes=chosen))
    return dict(schema_version=1, period_UTC=[2021, 2025], station=VALLEY,
        corroborating_station=PASS, wind_class_width_deg=45, calm_below_m_s=0.5,
        frequency_denominator="Hours with valid wind class, including calm. Same denominator for all classes in each month.",
        representative="Actual joint UTC hour closest to conditional marginal medians in IQR-scaled squared Euclidean distance. Minimum scales: 0.1 m/s, 1 degree C, 25 W/m2, 5 bearing degrees. Ties: earliest UTC.",
        source="ARPAL / Regione Liguria OMIRL; hourly observations, UTC start; classifiable winds and coincident weather at Dego–Girini; cross-check wind at Colle di Cadibona.",
        candidate_areas=["Ferrania","Cengio"], study_design=dict(regimes_per_month=3, weather_records=36, area_weather_combinations=72,
            completed_monthly_dispersion_runs=0, status="observed meteorological inputs only"), months=months, source_sha256=hashes)

if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("cache", type=Path)
    cli.add_argument("output", type=Path)
    opts = cli.parse_args()
    opts.output.write_text(json.dumps(build(opts.cache), indent=2, allow_nan=False)+"\n")
