"""Compare ICON-2I with the frozen WRF/OMIRL evaluation on identical UTC intervals."""

import argparse
from datetime import datetime, timedelta, timezone
import hashlib
import json
import math
from pathlib import Path
from statistics import mean
import subprocess
from urllib.parse import urlencode

from hourly import SITES


START = datetime(2026, 12, 5, tzinfo=timezone.utc)
TIMES = [START + timedelta(hours=h) for h in range(97)]
MODEL = "italia_meteo_arpae_icon_2i"
TRANSPORT_HOURS = {
    datetime(2026, 12, 5, 8, tzinfo=timezone.utc),
    datetime(2026, 12, 8, 11, tzinfo=timezone.utc),
}


def acquire(times=TIMES):
    params = dict(
        latitude=",".join(str(lat) for _, lat, _ in SITES.values()),
        longitude=",".join(str(lon) for lon, _, _ in SITES.values()),
        start_date=times[0].date().isoformat(), end_date=times[-1].date().isoformat(), timezone="UTC",
        hourly="wind_speed_10m,wind_direction_10m", wind_speed_unit="ms",
        models=MODEL, cell_selection="nearest", elevation="nan,nan,nan",
    )
    url = "https://historical-forecast-api.open-meteo.com/v1/forecast?" + urlencode(params)
    body = subprocess.check_output(["curl", "-fsSL", "--retry", "2", "--max-time", "40", url])
    locations = json.loads(body)
    if len(locations) != len(SITES):
        raise ValueError("Incomplete location set")
    data = {}
    for i, (name, site) in enumerate(SITES.items()):
        record = locations[i]
        if record.get("location_id", 0) != i or record["utc_offset_seconds"] != 0:
            raise ValueError(f"{name}: unexpected location order or UTC offset")
        if abs(record["latitude"] - site[1]) > 0.04 or abs(record["longitude"] - site[0]) > 0.04:
            raise ValueError(f"{name}: unexpected grid cell")
        if record["hourly_units"] != dict(time="iso8601", wind_speed_10m="m/s", wind_direction_10m="°"):
            raise ValueError(f"{name}: unexpected units")
        hourly = record["hourly"]
        if hourly["time"][:len(times)] != [t.strftime("%Y-%m-%dT%H:%M") for t in times]:
            raise ValueError(f"{name}: incomplete interval endpoints")
        data[name] = {k: record[k] for k in ("latitude", "longitude", "elevation")}
        data[name]["speed_m_s"] = hourly["wind_speed_10m"][:len(times)]
        data[name]["from_deg"] = hourly["wind_direction_10m"][:len(times)]
    return dict(model=MODEL, source=url, first_utc=times[0].isoformat(),
                last_utc=times[-1].isoformat(), step_hours=1, stations=data)


def interval(speeds, angles):
    if not all(x is not None and math.isfinite(x) and x >= 0 for x in speeds):
        raise ValueError("Missing or negative forecast speed")
    if not all(x is not None and math.isfinite(x) and 0 <= x <= 360 for x in angles):
        raise ValueError("Missing or invalid forecast bearing")
    east = mean(v * math.sin(math.radians(a)) for v, a in zip(speeds, angles))
    north = mean(v * math.cos(math.radians(a)) for v, a in zip(speeds, angles))
    direction = math.degrees(math.atan2(east, north)) % 360 if math.hypot(east, north) >= 0.5 else None
    return mean(speeds), direction


def compare(raw, baseline):
    if (
        set(raw["stations"]) != set(SITES)
        or raw["model"] != MODEL
        or datetime.fromisoformat(raw["first_utc"]) != TIMES[0]
        or datetime.fromisoformat(raw["last_utc"]) != TIMES[-1]
        or raw["step_hours"] != 1
    ):
        raise ValueError("Unexpected baseline or station list")
    result = {}
    for name, grid in raw["stations"].items():
        cases = baseline[name]["cases"]
        if len(cases) != 96 or len(grid["speed_m_s"]) != 97 or len(grid["from_deg"]) != 97:
            raise ValueError(f"{name}: hourly coverage changed")
        errors = {"wrf": [], "icon": []}
        directions = {"wrf": [], "icon": []}
        false_calms = {"wrf": 0, "icon": 0}
        obs = []
        transport = {}
        for i, case in enumerate(cases):
            if datetime.fromisoformat(case["start_utc"]) != TIMES[i]:
                raise ValueError(f"{name}: unmatched interval {i}")
            speed, angle = interval(grid["speed_m_s"][i:i+2], grid["from_deg"][i:i+2])
            observed = case["obs_m_s"]
            obs.append(observed)
            for model, value in (("wrf", case["wrf_m_s"]), ("icon", speed)):
                errors[model].append(value - observed)
                false_calms[model] += int(observed >= 0.5 and value < 0.5)
            if case["direction_error_deg"] is not None and angle is not None:
                delta = abs((angle - case["obs_from_deg"] + 180) % 360 - 180)
                directions["icon"].append(delta)
                directions["wrf"].append(case["direction_error_deg"])
            if TIMES[i] in TRANSPORT_HOURS:
                wrf_angle = case["wrf_from_deg"] if case["direction_error_deg"] is not None else None
                transport[case["start_utc"]] = dict(
                    observed=[observed, case["obs_from_deg"]],
                    wrf=[case["wrf_m_s"], wrf_angle],
                    icon=[speed, angle],
                )
        report = dict(
            hours=len(obs),
            observed_mean_m_s=mean(obs),
            direction_common_hours=len(directions["icon"]),
            observed_calms=sum(v < 0.5 for v in obs),
            station_file_sha256=baseline[name]["measurement_sha256"],
            transport_intervals=transport,
        )
        for model in errors:
            absolute = list(map(abs, errors[model]))
            report[model] = dict(
                bias_m_s=mean(errors[model]),
                mae_m_s=mean(absolute),
                nmae=mean(absolute) / mean(obs),
                false_calms=false_calms[model],
                direction_mae_deg=mean(directions[model]) if directions[model] else None,
            )
        if not math.isclose(report["wrf"]["nmae"], baseline[name]["nmae"], abs_tol=1e-12):
            raise ValueError(f"{name}: WRF baseline failed to replay")
        result[name] = report
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("wrf_hourly_check", type=Path)
    parser.add_argument("icon_snapshot", type=Path)
    parser.add_argument("result", type=Path)
    parser.add_argument("--fetch", action="store_true", help="Refresh the compact scientific snapshot")
    args = parser.parse_args()
    if args.fetch:
        snapshot = acquire()
        args.icon_snapshot.write_text(json.dumps(snapshot, separators=(",", ":")) + "\n")
    body = args.icon_snapshot.read_bytes()
    comparison = compare(json.loads(body), json.loads(args.wrf_hourly_check.read_bytes()))
    report = dict(model=MODEL, snapshot_sha256=hashlib.sha256(body).hexdigest(), stations=comparison)
    args.result.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
