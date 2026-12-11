"""Fixed directional overlay for a retrospective test outside the motivating December dates."""

import argparse
import csv
from collections import Counter
from datetime import datetime, timedelta
from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import mean
import sys
import numpy as np
from urllib.parse import urlencode

from arome_wind import interval_mean, vec
from terrain_channeling import report
from wind_skill import CALM_M_S

HOUR = timedelta(hours=1)
NOV = datetime(2026, 11, 1)
DEC = datetime(2026, 12, 1)
LAST = datetime(2026, 12, 11)
NOV_URL = "https://historical-forecast-api.open-meteo.com/v1/forecast?" + urlencode(
    dict(
        latitude="44.45176",
        longitude="8.33939",
        start_date="2026-11-01",
        end_date="2026-12-01",
        hourly="wind_speed_10m,wind_direction_10m",
        timezone="GMT",
        wind_speed_unit="ms",
        models="meteofrance_arome_france_hd",
        cell_selection="nearest",
        elevation="nan",
    )
)
COLS = (
    "utc",
    "observed_m_s",
    "observed_from_deg",
    "current_m_s",
    "current_from_deg",
    "AROME_m_s",
    "AROME_from_deg",
)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read_background(path, start, end):
    payload = json.loads(path.read_bytes())
    rec = (
        payload[0] if isinstance(payload, list) else payload
    )  # Dego is first in the two-cell December archive.
    if rec["utc_offset_seconds"] != 0 or rec["hourly_units"] != {
        "time": "iso8601",
        "wind_speed_10m": "m/s",
        "wind_direction_10m": "°",
    }:
        raise ValueError("Unexpected units or time convention")
    if (
        abs(rec["latitude"] - 44.45) > 0.001
        or abs(rec["longitude"] - 8.34) > 0.001
        or rec["elevation"] != 425
    ):
        raise ValueError("Wrong Dego grid cell")
    h = rec["hourly"]
    expected = [start + i * HOUR for i in range(int((end - start) / HOUR) + 24)]
    if (
        len(set(map(len, h.values()))) != 1
        or [datetime.fromisoformat(x) for x in h["time"]] != expected
    ):
        raise ValueError("Invalid archive hours")
    vals = {}
    for t, s, a in zip(expected, h["wind_speed_10m"], h["wind_direction_10m"]):
        if s is None or a is None:
            continue
        if not math.isfinite(s) or s < 0 or not 0 <= a <= 360:
            raise ValueError("Invalid vector")
        vals[t] = (s, a)
    return {
        t: interval_mean(vals.get(t), vals.get(t + HOUR)) for t in expected if t < end
    }


def prepare(paths):
    nov, opas, dec, data, cat, arome, out = paths
    from raw_audit import read_export

    sys.path.insert(0, str(cat.resolve().parent))
    from compare import (
        field_response,
        from_deg,
        moving,
        nearest_response,
        omirl,
        sector,
        vector,
    )

    fields = json.loads(cat.read_bytes())["fields"]
    passed = [f for f in fields if f["family"] == "Cadibona"]
    valley = {f["id"][:2]: f for f in fields if f["family"] == "Mazzucca"}
    m = {}
    for row in json.loads(opas.read_bytes()):
        if row["VALIDAZIONE"] == "OPERATORE_PRIMO_LIVELLO" and all(
            row[x] is not None for x in ("VEL. VENTO", "DIR. VENTO")
        ):
            t = datetime.strptime(row["STR_DATA_OSSERVAZIONE"], "%d-%m-%Y %H")
            if t in m:
                raise ValueError("Duplicate OPAS timestamp")
            m[t] = (float(row["VEL. VENTO"]), float(row["DIR. VENTO"]) or 360)
    for k, v in json.loads((data / "december-mazzucca-wind.json").read_bytes())[
        "provider_clock_samples_m_s_from_deg"
    ].items():
        t = datetime.fromisoformat(k)
        if t in m:
            raise ValueError("Multiple records at same provider hour")
        m[t] = v
    signed_november = json.loads((cat.parent / "scores.json").read_bytes())[
        "inputs_sha256"
    ]
    signed_december = json.loads((data / "december-verification.json").read_bytes())[
        "source_sha256"
    ]
    checks = [
        (opas, signed_november["opas_1043"]),
        (cat, signed_november["model_catalog"]),
        (
            data / "december-mazzucca-wind.json",
            signed_december["december-mazzucca-wind.json"],
        ),
    ]
    for site, key in [("ME00200", "pass_nov"), ("ME00338", "dego_nov")]:
        checks.extend(
            [
                (nov / (site + "_2026_11.csv"), signed_november[key]),
                (dec / (site + ".csv"), signed_december[site]),
            ]
        )
    if any(digest(file) != expected for file, expected in checks):
        raise ValueError("An input differs from its frozen station verification")
    source = {}
    for station in ("ME00200", "ME00338"):
        source[station], _ = omirl(nov / (station + "_2026_11.csv"))
        readings, _ = read_export(dec / (station + ".csv"), station)
        for t, s in readings["speed"].items():
            if datetime(2026, 12, 5) <= t < LAST:
                source[station][t] = (s / 10, readings["bearing"].get(t))
    cross, target = source["ME00200"], source["ME00338"]
    bg = read_background(arome, NOV, DEC)
    bg.update(
        read_background(data / "december-arome.json", datetime(2026, 12, 5), LAST)
    )
    rows = []
    for t, (speed, bearing) in sorted(target.items()):
        station = m.get(t + HOUR)
        pas = cross.get(t)
        if not station or not moving(*station) or not pas or not moving(*pas):
            continue
        field = valley.get(sector(station[1]))
        if field is None or nearest_response(passed, pas[1], "boundary") is None:
            continue
        native = vector(*station) * field_response(field, "boundary")
        pred = bg.get(t)
        rows.append(
            (
                t.isoformat() + "Z",
                speed,
                bearing if bearing is not None and 0 < bearing <= 360 else None,
                abs(native),
                from_deg(native),
                *(pred or (None, None)),
            )
        )
    with out.open("w", newline="") as fp:
        w = csv.writer(fp, lineterminator="\n")
        w.writerow(COLS)
        w.writerows(rows)


def selected_bearing(base, regional):
    s, a = regional
    if s is None or a is None:
        return base[1], "missing"
    if s < CALM_M_S:
        return base[1], "weak"
    return a, "regional"


def apply_rule(rows):
    prepared = []
    reasons = Counter()
    for t, obs, base, regional in rows:
        direction, reason = selected_bearing(base, regional)
        reasons[reason] += 1
        prepared.append(
            (t, obs, {"current_response": base, "fixed_overlay": (base[0], direction)})
        )
    scored = report(prepared)
    measurable = [
        (t, o, p) for t, o, p in prepared if o[0] >= CALM_M_S and o[1] is not None
    ]
    vectors = {}
    for name in ("current_response", "fixed_overlay"):
        # Retain low predicted speeds in the vector score when the observed vector exists.
        errors = [abs(vec(p[name]) - vec(o)) for _, o, p in measurable]
        vectors[name] = {
            "mean_vector_error_m_s": round(mean(errors), 6) if errors else None,
            "vector_rmse_m_s": round(math.sqrt(mean(e * e for e in errors)), 6)
            if errors
            else None,
        }
    return {
        **scored,
        "vector_pairs": len(measurable),
        "vector_error": vectors,
        "used_regional": reasons["regional"],
        "fallback_weak": reasons["weak"],
        "fallback_missing": reasons["missing"],
    }


def error_uncertainty(rows):
    # Non-overlapping three-calendar-day clusters retain within-block serial dependence.
    blocks = {}
    anchor = rows[0][0].replace(day=1, hour=0)
    for t, obs, base, reg in rows:
        if obs[0] < CALM_M_S or obs[1] is None:
            continue
        proposed = selected_bearing(base, reg)[0]
        vector_delta = abs(vec((base[0], proposed)) - vec(obs)) - abs(
            vec(base) - vec(obs)
        )
        v = blocks.setdefault((t - anchor).days // 3, [0.0, 0, 0.0, 0])
        v[0] += vector_delta
        v[1] += 1
        if base[0] >= CALM_M_S:
            v[2] += abs((proposed - obs[1] + 180) % 360 - 180) - abs(
                (base[1] - obs[1] + 180) % 360 - 180
            )
            v[3] += 1
    b = np.array(list(blocks.values()))
    rng = np.random.default_rng(20261211)
    idx = rng.integers(len(b), size=(3000, len(b)))
    draws = b[idx].sum(axis=1)
    return {
        "days_per_block": 3,
        "blocks": len(b),
        "resamples": len(draws),
        "delta_mean_vector_error_m_s_95": np.quantile(
            draws[:, 0] / draws[:, 1], [0.025, 0.975]
        )
        .round(6)
        .tolist(),
        "delta_mean_angular_error_deg_95": np.quantile(
            draws[:, 2] / draws[:, 3], [0.025, 0.975]
        )
        .round(4)
        .tolist(),
    }


def episode_score(rows):
    s = apply_rule(rows)
    return {
        "start_utc": rows[0][0].isoformat() + "Z",
        "hours": s["hours"],
        "resolved_directions": s["identical_moving_hours"],
        "angular_MAE_deg": s.get("identical_moving_direction_mae_deg"),
        "vector_pairs": s["vector_pairs"],
        "vector": s["vector_error"],
        "regional_direction": s["used_regional"],
        "fallback_weak": s["fallback_weak"],
        "fallback_missing": s["fallback_missing"],
    }


def score(path):
    rows = []
    with path.open(newline="") as fp:
        reader = csv.reader(fp)
        assert tuple(next(reader)) == COLS
        for line in reader:
            t = datetime.fromisoformat(line[0].removesuffix("Z"))
            d = [float(x) if x else None for x in line[1:]]
            rows.append((t, d[:2], d[2:4], d[4:]))
    if len({r[0] for r in rows}) != len(rows):
        raise ValueError("Repeated target hour")
    summaries = {}
    for k in (11, 12):
        use = [r for r in rows if r[0].month == k]
        # An episode is a continuous run of eligible UTC hours, cut at every missing hour.
        episodes = []
        for r in use:
            if not episodes or r[0] - episodes[-1][-1][0] != HOUR:
                episodes.append([])
            episodes[-1].append(r)
        summaries[str(k)] = {
            "combined": apply_rule(use),
            "UTC_days": {
                str(d): episode_score([r for r in use if r[0].date() == d])
                for d in sorted({r[0].date() for r in use})
            },
            "episodes": [episode_score(ep) for ep in episodes],
        }
        if k == 11:
            summaries[str(k)]["paired_November_uncertainty"] = error_uncertainty(use)
    return {
        "rule": "Use the current Mazzucca response speed. Use the hourly regional AROME HD bearing at Dego when regional speed is at least 0.5 m/s and its direction exists. Otherwise use the current CFD-response direction.",
        "inputs_sha256": digest(path),
        "November_AROME_URL": NOV_URL,
        "months": summaries,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=["url", "prepare", "score"])
    cli.add_argument("paths", nargs="*", type=Path)
    opt = cli.parse_args()
    if opt.action == "url" and not opt.paths:
        print(NOV_URL)
    elif opt.action == "prepare" and len(opt.paths) == 7:
        prepare(opt.paths)
    elif opt.action == "score" and len(opt.paths) == 2:
        opt.paths[1].write_text(
            json.dumps(score(opt.paths[0]), indent=2, allow_nan=False) + "\n"
        )
    else:
        cli.error(
            "Use url; prepare NOV_OMIRL NOV_OPAS DEC_OMIRL PUBLIC_DATA CATALOGUE NOV_AROME PAIRED_CSV; or score PAIRED_CSV OUTPUT."
        )
