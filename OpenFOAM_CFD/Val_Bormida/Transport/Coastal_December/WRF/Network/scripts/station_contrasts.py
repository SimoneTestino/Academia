"""Check transferability of prevailing winds at Dego and Stella against screen temperature."""

import argparse
import csv
from datetime import datetime, timedelta
import hashlib
import io
import json
from pathlib import Path
from statistics import mean
from unittest.mock import patch

from network import acquire, curlopen, read_export
import temperature_sources

DEGO, STELLA = "ME00338", "ME00334"
STATIONS = {DEGO: "DEGO - GIRINI", STELLA: "STELLA - BURDONE"}
WINDOWS = [(2026, 12, 5, 8), (2026, 11, 1, 30), (2024, 1, 1, 31)]


def fetch(cache):
    cache.mkdir(parents=True, exist_ok=True)
    with (
        patch.object(acquire, "urlopen", curlopen),
        patch.object(temperature_sources, "urlopen", curlopen),
        patch.dict(temperature_sources.STATIONS, STATIONS),
    ):
        for y, m, first, last in WINDOWS:
            for code, name in STATIONS.items():
                temperature_sources.acquire(code, y, m, cache)
                path = cache / f"{code}_wind_{y}-{m:02d}.csv"
                if not path.exists():
                    body, receipt = acquire.extract(
                        code, name, y, f"{first:02d}/{m:02d}", f"{last:02d}/{m:02d}"
                    )
                    path.write_bytes(body)
                    path.with_suffix(".json").write_text(json.dumps(receipt))


def temperature(path, code):
    meta = json.loads(path.with_suffix(".json").read_bytes())
    raw = path.read_bytes()
    if (
        meta["station"] != code
        or meta["sha256"] != hashlib.sha256(raw).hexdigest()
        or "TEMPERATURA" not in meta["parameter"]
    ):
        raise ValueError("Temperature source mismatch")
    obs = {}
    for line in csv.reader(io.StringIO(raw.decode("cp1252"))):
        if line[:1] == ["Stazione"] and line[1] != STATIONS[code]:
            raise ValueError("Temperature station mismatch")
        if len(line) != 5 or line[-2:] != ["Tutti i dati", "Sì"]:
            continue
        a, b = [datetime.strptime(v, "%d/%m/%Y %H:%M") for v in line[:2]]
        if a in obs or b - a != timedelta(hours=1) or not -70 < float(line[2]) < 70:
            raise ValueError("Bad temperature")
        obs[a] = float(line[2])
    return obs


def mean_or_none(xs):
    return mean(xs) if xs else None


def summary(pairs):
    angles = [a for _, _, a in pairs if a is not None]
    return dict(
        speed_pairs=len(pairs),
        mean_dego_m_s=mean_or_none([x for x, _, _ in pairs]),
        mean_stella_m_s=mean_or_none([x for _, x, _ in pairs]),
        bearing_pairs=len(angles),
        mean_abs_angle_deg=mean_or_none(angles),
        difference_above_90_deg=sum(a > 90 for a in angles),
    )


def evaluate(cache, y, m, first, last, wind_dirs):
    temps, winds = {}, {}
    for code in STATIONS:
        temps[code] = temperature(cache / f"{code}_{y}-{m:02d}.csv", code)
        path = cache / f"{code}_wind_{y}-{m:02d}.csv"
        if wind_dirs:
            path = (
                (
                    wind_dirs[code]
                    / (code + {2024: "_2024.csv", 2026: "_2026_11.csv"}[y])
                )
                if m != 12
                else cache / f"{code}.csv"
            )
        winds[code], _ = read_export(path, code)
    both = []
    for i in range((last - first + 1) * 24):
        t = datetime(y, m, first) + timedelta(hours=i)
        if not all(t in temps[k] and t in winds[k]["speed"] for k in STATIONS):
            continue
        speeds = [winds[k]["speed"][t] / 10 for k in STATIONS]
        directions = [winds[k]["bearing"].get(t) for k in STATIONS]
        angle = None
        if min(speeds) >= 0.5 and all(
            v is not None and 0 < v <= 360 for v in directions
        ):
            angle = abs((directions[0] - directions[1] + 180) % 360 - 180)
        both.append((t, temps[STELLA][t] > temps[DEGO][t], (*speeds, angle)))
    if not both:
        raise ValueError("No matching observations")
    tests = {
        "all": lambda v, t: True,
        "dego_0.5_to_below_2": lambda v, t: 0.5 <= v < 2,
        "dego_at_least_2": lambda v, t: v >= 2,
        "night_20_to_06_utc": lambda v, t: t.hour >= 20 or t.hour < 6,
    }
    out = {
        test: {
            label: summary(
                [
                    rec
                    for t, warmer, rec in both
                    if warmer == condition and keep(rec[0], t)
                ]
            )
            for label, condition in (
                ("stella_warmer", True),
                ("stella_cooler_or_equal", False),
            )
        }
        for test, keep in tests.items()
    }

    # Match within the same UTC day to check for differences driven by
    # whole weather episodes. Each day contributes one difference.
    out["paired_days"] = {}
    for test, keep in tests.items():
        differences = []
        for day in sorted({t.date() for t, _, _ in both}):
            means = []
            for condition in (True, False):
                use = [
                    rec[2]
                    for t, warmer, rec in both
                    if t.date() == day
                    and rec[2] is not None
                    and warmer == condition
                    and keep(rec[0], t)
                ]
                means.append(mean_or_none(use))
            if None not in means:
                differences.append(means[0] - means[1])
        out["paired_days"][test] = dict(
            days=len(differences),
            positive=sum(x > 0 for x in differences),
            mean_difference_deg=mean_or_none(differences),
        )
    return out


def build(cache, wind_dirs=None):
    return {
        f"{y}-{m:02d}-{a:02d} to {y}-{m:02d}-{b:02d}": evaluate(
            cache, y, m, a, b, wind_dirs
        )
        for y, m, a, b in WINDOWS
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("cache", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--fetch", action="store_true")
    args = cli.parse_args()
    if args.fetch:
        fetch(args.cache)
    args.output.write_text(
        json.dumps(build(args.cache), indent=2, allow_nan=False) + "\n"
    )
