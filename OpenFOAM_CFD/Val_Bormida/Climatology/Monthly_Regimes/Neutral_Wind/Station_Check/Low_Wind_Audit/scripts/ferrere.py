"""Verify the Cairo–Strada Ferrere public Cumulus export and intersect it with OMIRL."""
import argparse
import collections
import json
import math
import statistics
from datetime import datetime, timedelta, timezone
from pathlib import Path
from zoneinfo import ZoneInfo

from neighbors import capture, remote_json, verified_json, write_json
from raw_audit import read_export

BASE = "https://retelimet.centrometeoligure.it/stazioni/meteo-cairo-montenotte/data/cu/"
CHANGELOG = "https://github.com/cumulusmx/CumulusMX/blob/main/CHANGELOG.md"
FILES = {
    "winddata": ("wspeed", "wgust"), "wdirdata": ("bearing", "avgbearing"),
    "tempdata": ("temp", "dew"), "humdata": ("hum",), "pressdata": ("press",),
    "raindata": ("rfall", "rrate"), "solardata": ("SolarRad", "UV"),
    "alldailywinddata": ("maxGust", "maxWind", "windRun"),
    "alldailytempdata": ("minTemp", "maxTemp", "avgTemp"), "alldailyhumdata": ("minHum", "maxHum"),
    "alldailypressdata": ("minBaro", "maxBaro"), "alldailyraindata": ("rain", "maxRainRate"),
    "alldailysolardata": ("sunHours", "solarRad", "uvi"),
}
HOUR = timedelta(hours=1)


def station_clock(ms):
    return datetime.fromtimestamp(ms / 1000, timezone.utc).replace(tzinfo=None)


def series(rows, daily):
    observed = collections.defaultdict(list)
    for ms, value in rows:
        t = station_clock(ms)
        if t in observed and not daily:
            raise ValueError(f"Duplicate clock at {t}")
        observed[t].append(value)
    conflicts = [t for t, vs in observed.items() if len(set(vs)) > 1]
    values = {t: vs[0] for t, vs in observed.items() if len(set(vs)) == 1}
    valid = {t: v for t, v in values.items() if isinstance(v, (int, float)) and math.isfinite(v)}
    return valid, {"rows": len(rows), "distinct_clocks": len(observed), "finite_unambiguous": len(valid),
                   "repeated_clocks": sum(len(v) > 1 for v in observed.values()),
                   "conflicting_clocks_excluded": [t.isoformat() for t in sorted(conflicts)],
                   "first_station_clock": min(observed).isoformat(), "last_station_clock": max(observed).isoformat(),
                   "min": min(valid.values(), default=None), "max": max(valid.values(), default=None)}


def compare(speed, meteo, legacy_local):
    hours = collections.defaultdict(list)
    for clock, v in speed.items():
        if clock.second or clock.microsecond or v < 0:
            raise ValueError("Unexpected sub-minute clock or negative speed")
        t = clock
        if legacy_local:
            t = t.replace(tzinfo=ZoneInfo("Europe/Rome")).astimezone(timezone.utc).replace(tzinfo=None)
        hours[t.replace(minute=0)].append(v / 3.6)
    means = {t: statistics.mean(v) for t, v in hours.items() if len(v) == 60}
    common = set(means).intersection(*meteo.values())
    data = {"Ferrere": means, **meteo}

    def summary(times):
        return {s: {"mean_ms": round(statistics.mean(v[t] for t in times), 3),
                    "hours_lt_0p5": sum(v[t] < .5 for t in times)} for s, v in data.items()}

    nights = {}
    for start in sorted(t for t in common if t.hour == 20):
        ts = {start + i * HOUR for i in range(10)}
        if ts <= common:
            nights[start.isoformat() + "Z"] = summary(ts)
    return {"complete_Ferrere_hours": len(means), "common_hours": len(common),
            "first_common_utc": min(common).isoformat() + "Z" if common else None,
            "last_common_utc": max(common).isoformat() + "Z" if common else None,
            "paired": summary(common) if common else {}, "complete_nights_20_to_06_utc": nights}


def main(args):
    args.cache.mkdir(parents=True, exist_ok=True)
    sources, counts, speed = {}, {}, {}
    for name in ("websitedata", "graphconfig", *FILES):
        path = args.cache / (name + ".json")
        if args.acquire:
            capture(path, lambda: remote_json(BASE + path.name))
        value, receipt = verified_json(path)
        if receipt["url"] != BASE + path.name:
            raise ValueError(f"Wrong source URL for {name}")
        sources[name] = receipt
        if name == "websitedata":
            keys = ("location", "latitude", "longitude", "altitude", "stationtype", "version", "date",
                    "time", "rollovertime", "recordsbegandateISO")
            station = {k: value[k] for k in keys}
            if station["location"] != "CairoMontenotte - Strada Ferrere" or station["version"] != "3.24.2":
                raise ValueError("Verify station identity and clock convention for this export")
        elif name == "graphconfig":
            units = {k: value[k] for k in ("wind", "rain", "temp", "press", "hum")}
            if units["wind"]["units"] != "km/h":
                raise ValueError("Expected wind in km/h")
        else:
            counts[name] = {}
            for key in FILES[name]:
                values, counts[name][key] = series(value[key], name.startswith("alldaily"))
                if key == "wspeed":
                    speed = values
    omirl = {}
    omirl_sources = {}
    for label, site in (("Dego", "ME00338"), ("Cadibona", "ME00200")):
        values, meta = read_export(args.omirl / f"{site}_2026_01-10.csv", site)
        omirl_sources[label] = meta["source_sha256"]
        omirl[label] = {t: v / 10 for t, v in values["speed"].items()}
    chart = json.loads(args.chart.read_bytes())
    if chart and (chart["http_status"] != 200 or chart["response"]["result"] != "OK" or
                  chart["page"].split("?")[0].rstrip("/") != "https://retelimet.centrometeoligure.it/grafici/230"):
        raise ValueError("Unexpected 30-day chart capture")
    write_json(args.out, {
        "station": station, "units": units, "source_files": sources, "omirl_sha256": omirl_sources,
        "series": counts, "public_30_day_chart": chart,
        "clock_method": "Cumulus MX 3.24.2 graph times encode station-local wall time as pseudo-UTC. Version 4.6.0 introduced true UTC. Europe/Rome used for June; UTC interpretation retained as a sensitivity check.",
        "clock_reference": CHANGELOG, "aggregation": "Require 60 distinct minutes with finite nonnegative wspeed. Mean of posted speeds converted from km/h. The sensor threshold and smoothing window are undocumented here. These are exploratory cross-site comparisons.",
        "primary_local_clock": compare(speed, omirl, True), "utc_clock_sensitivity": compare(speed, omirl, False),
        "limits": "Daily maxWind, maxGust and windRun do not identify individual calm hours. Finite daily values can reflect partial days. Zero-only radiation channels cannot serve as observed night-time heat flux.",
    })


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("cache", type=Path)
    cli.add_argument("omirl", type=Path)
    cli.add_argument("--acquire", action="store_true")
    cli.add_argument("--chart", type=Path, default=Path(__file__).resolve().parents[1] / "data/ferrere-chart.json", help="Dated browser record of the interactive LIMET chart")
    cli.add_argument("--out", type=Path, default=Path(__file__).resolve().parents[1] / "data/ferrere.json")
    main(cli.parse_args())
