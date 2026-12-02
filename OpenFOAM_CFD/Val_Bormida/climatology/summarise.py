"""Audit OMIRL hourly wind archives and count meteorological directions by season and UTC hour."""

import csv
import hashlib
import io
import json
import re
from collections import Counter
from datetime import datetime, timedelta
from functools import lru_cache

import numpy as np
from acquire import CACHE, STATIONS
from shapely.geometry import Point, shape
from shapely.ops import unary_union

COMPASS = [
    "N",
    "NNE",
    "NE",
    "ENE",
    "E",
    "ESE",
    "SE",
    "SSE",
    "S",
    "SSW",
    "SW",
    "WSW",
    "W",
    "WNW",
    "NW",
    "NNW",
]
SEASONS = ["DJF", "MAM", "JJA", "SON"]


@lru_cache(maxsize=18000)
def stamp(text):
    return datetime.strptime(text, "%d/%m/%Y %H:%M")


def parse(path):
    data = {"speed": {}, "direction": {}}
    counts = Counter()
    src = path.read_bytes()
    receipt = json.loads(path.with_suffix(".json").read_text())
    assert hashlib.sha256(src).hexdigest() == receipt["sha256"]
    field = None
    for row in csv.reader(io.StringIO(src.decode("cp1252"))):
        if not row:
            continue
        if row[0] == "Parametro":
            if "DIREZIONE" in row[1] and "Gradi_Nord" in row[1]:
                field = "direction"
            elif "INTENSITÀ MEDIA" in row[1] and "(m/s)" in row[1]:
                field = "speed"
            else:
                raise ValueError(row)
        elif row[0] == "Stazione":
            assert row[1] == receipt["name"]
        elif len(row) == 5 and re.match(r"^\d{2}/", row[0]):
            assert field and row[3] == "Tutti i dati"
            dt, dt_end = stamp(row[0]), stamp(row[1])
            assert dt_end - dt == timedelta(hours=1) and dt.minute == 0
            counts[field + "_rows"] += 1
            if row[4] != "Sì":
                counts[field + "_unaccepted"] += 1
                continue
            val = float(row[2])
            assert np.isfinite(val) and dt not in data[field]
            if field == "speed" and val < 0:
                counts["negative_speed"] += 1
                continue
            data[field][dt] = val
    return data, dict(counts), receipt


def aligned(values, dt0, dt1):
    m = int((dt1 - dt0).total_seconds() // 3600)
    u, d = np.full(m, np.nan), np.full(m, np.nan)
    for k, target in (("speed", u), ("direction", d)):
        for t, val in values[k].items():
            idx = int((t - dt0).total_seconds() // 3600)
            assert 0 <= idx < m
            target[idx] = val
    return u, d


def qc(u, d):
    valid_u = np.isfinite(u)
    eligible = valid_u & (u >= 0.5)
    calm = valid_u & (u < 0.5)
    directional = eligible & (d > 0) & (d <= 360)
    rejected = eligible & ~directional
    assert np.sum(directional) + np.sum(rejected) + np.sum(calm) + np.sum(
        ~valid_u
    ) == len(u)
    stats = {
        "expected": len(u),
        "valid_speed": int(valid_u.sum()),
        "valid_speed_fraction": float(valid_u.mean()),
        "calm_below_0p5": int(calm.sum()),
        "eligible_speed": int(eligible.sum()),
        "eligible_direction": int(directional.sum()),
        "above_threshold_missing_direction": int((eligible & ~np.isfinite(d)).sum()),
        "above_threshold_zero_direction": int((eligible & (d == 0)).sum()),
        "above_threshold_negative_direction": int((eligible & (d < 0)).sum()),
        "above_threshold_direction_over_360": int((eligible & (d > 360)).sum()),
        "speed_median_m_s": float(np.nanmedian(u)) if valid_u.any() else None,
    }
    if np.isfinite(d).any():
        stats["reported_raw_direction_codes"] = int(np.isfinite(d).sum())
    return directional, stats


def groups(u, d):
    mask, info = qc(u, d)
    sect = ((np.floor((d[mask] + 11.25) / 22.5)).astype(int)) % 16
    bins = np.searchsorted([2.0, 4.0, 8.0], u[mask], side="right")
    table = np.bincount(sect * 4 + bins, minlength=64).reshape(16, 4)
    assert table.sum() == info["eligible_direction"]
    return {
        **info,
        "sector_hours": table.sum(axis=1).tolist(),
        "sector_speed_bin_hours": table.tolist(),
    }


def read_meta(code):
    path = CACHE / (code + "-station.html")
    s = re.sub(r"<[^>]+>", " ", path.read_bytes().decode("cp1252"))
    ss = " ".join(s.split())
    x, y = map(float, re.findall(r"Gradi.decimi di grado ([-\.\d]+)", ss))
    height = int(re.search(r"Altezza sul livello del mare \(m\) (\d+)", ss)[1])
    return x, y, height


def longest_missing(u):
    v = ~np.isfinite(u)
    ids = np.flatnonzero(np.diff(np.r_[False, v, False].astype(int)))
    if not len(ids):
        return 0
    return int(np.max(ids[1::2] - ids[::2]))


def summary():
    dfrom, dto = datetime(2021, 1, 1), datetime(2026, 1, 1)
    n = int((dto - dfrom).total_seconds() // 3600)
    assert n == 43824
    dates = [dfrom + timedelta(hours=i) for i in range(n)]
    month = np.array([dt.month for dt in dates])
    hours = np.arange(n) % 24
    season = (month % 12) // 3
    basin = json.loads((CACHE / "basin.geojson").read_text())
    bound = unary_union([shape(f["geometry"]) for f in basin["features"]])
    output = {}
    for code, name in STATIONS.items():
        series = {"speed": {}, "direction": {}}
        years = {}
        for year in range(2016, 2026):
            v, rows, receipt = parse(CACHE / f"{code}_{year}.csv")
            u, d = aligned(v, datetime(year, 1, 1), datetime(year + 1, 1, 1))
            _, info = qc(u, d)
            years[str(year)] = {
                **info,
                "longest_missing_speed_hours": longest_missing(u),
                "source_rows": rows,
                "sha256": receipt["sha256"],
            }
            if year >= 2021:
                for k, vals in v.items():
                    series[k].update(vals)
        u, d = aligned(series, dfrom, dto)
        main = groups(u, d)
        x, y, h = read_meta(code)
        output[code] = {
            "name": name,
            "longitude": x,
            "latitude": y,
            "elevation_m": h,
            "sensor_height_m": None,
            "mapped_basin_contains": bound.covers(Point(x, y)),
            "archive_audit": years,
            "overall": main,
            "by_season": {},
            "by_hour_utc": {},
            "by_season_hour_utc": {},
            "by_month": {},
        }
        for i, s in enumerate(SEASONS):
            sel = season == i
            output[code]["by_season"][s] = groups(u[sel], d[sel])
            output[code]["by_season_hour_utc"][s] = {
                str(hh): groups(u[sel & (hours == hh)], d[sel & (hours == hh)])
                for hh in range(24)
            }
        output[code]["by_hour_utc"] = {
            str(hh): groups(u[hours == hh], d[hours == hh]) for hh in range(24)
        }
        for yy in range(2021, 2026):
            for m in range(1, 13):
                idx = np.array([dt.year == yy and dt.month == m for dt in dates])
                _, v = qc(u[idx], d[idx])
                output[code]["by_month"][f"{yy}-{m:02}"] = v
        for ns in ("by_season", "by_hour_utc", "by_month"):
            assert (
                sum(v["eligible_direction"] for v in output[code][ns].values())
                == main["eligible_direction"]
            )
        for sea, vals in output[code]["by_season_hour_utc"].items():
            assert (
                sum(v["eligible_direction"] for v in vals.values())
                == output[code]["by_season"][sea]["eligible_direction"]
            )
    return {
        "schema": "skee.omirl.wind-history.1",
        "period_utc": ["2021-01-01T00:00Z", "2026-01-01T00:00Z"],
        "end_exclusive": True,
        "raw_reference_window": [2016, 2025],
        "sectors": COMPASS,
        "seasons": SEASONS,
        "speed_bins_m_s": ["[0.5,2)", "[2,4)", "[4,8)", "[8,+inf)"],
        "reference": "ARPAL / OMIRL, regional historical archive. Automatically validated hourly intervals, UTC start time.",
        "direction": "Direction from true north. 16 centred 22.5-degree sectors. Reported 360 is north. Raw 0, negative, missing and out-of-range values are withheld from directional counts. The meaning of 0/-1 is unconfirmed. Directional distributions divide by retained directional hours.",
        "season": "Northern Hemisphere meteorological seasons assigned by observation month; DJF groups all available Dec/Jan/Feb hours within the calendar window.",
        "rights": "ARPAL allows free consultation and automated processing and recommends public attribution; a specific Creative Commons licence has not been established for this archive.",
        "stations": output,
    }


if __name__ == "__main__":
    result = summary()
    (CACHE / "wind-history.json").write_text(
        json.dumps(result, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
        + "\n"
    )
    for s in result["stations"].values():
        print(
            s["name"], s["overall"]["valid_speed"], s["overall"]["eligible_direction"]
        )
