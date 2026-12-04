"""Rebuild the R44 wind catalogue from original OMIRL reports, using only Python's standard library."""

import argparse
import calendar
import csv
import hashlib
import json
import math
import re
import statistics
from collections import defaultdict
from datetime import datetime, timedelta, timezone
from functools import lru_cache
from pathlib import Path

SECTORS = "N NE E SE S SW W NW".split()
PARAMETERS = {
    "VENTO - DIREZIONE DI PROVENIENZA DEL VENTO PREVALENTE (Gradi_Nord)": "direction",
    "VENTO - INTENSITÀ MEDIA DEL VENTO (m/s)": "speed",
    "RADIAZIONE SOLARE - RADIAZIONE SOLARE MEDIA (POTENZA)": "sun",
    "TEMPERATURA - TEMPERATURA MEDIA DELL'ARIA (Gradi_C)": "temperature",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


@lru_cache(maxsize=9000)
def timestamp(raw):
    return datetime.strptime(raw, "%d/%m/%Y %H:%M").replace(tzinfo=timezone.utc)


def label(t):
    return t.strftime("%Y-%m-%dT%H:%MZ")


def read_report(path, station, name, year, hashes):
    receipt = json.loads(path.with_suffix(".json").read_text())
    with path.open("rb") as file:
        digest = hashlib.file_digest(file, "sha256").hexdigest()
    require(
        receipt["station"] == station
        and receipt["year"] == year
        and receipt["sha256"] == digest,
        path.name,
    )
    hashes[path.name] = digest
    fields = defaultdict(dict)
    parameter = None
    radiation_unit = False
    with path.open(encoding="cp1252", newline="") as file:
        for row in csv.reader(file):
            if not row:
                continue
            if row[0] == "Stazione":
                require(row[1] == name, f"{path.name}: station")
            elif row[0] == "Parametro":
                parameter = PARAMETERS[row[1]]
            elif row[0].strip() == "(W/m2)":
                radiation_unit = True
            elif row[0][:1].isdigit():
                start, end = timestamp(row[0]), timestamp(row[1])
                require(
                    start.year == year
                    and start.minute == 0
                    and end - start == timedelta(hours=1),
                    row[:2],
                )
                require(row[3] == "Tutti i dati" and len(row) == 5, row[:2])
                if row[4] != "Sì":
                    continue
                v = float(row[2])
                data = fields[parameter]
                require(math.isfinite(v) and start not in data, (path.name, row[:2]))
                if parameter in ("speed", "sun") and v < 0:
                    continue
                data[start] = v
    if "sun" in fields:
        require(radiation_unit, "solar radiation unit missing")
    return fields


def sector(speed, direction):
    if speed is None:
        return None
    if speed < 0.5:
        return "CALM"
    if direction is None or not 0 < direction <= 360:
        return None
    return SECTORS[math.floor((direction + 22.5) / 45) % 8]


def reference_order(hours, kind, valley, weather):
    features = {}
    for t in hours:
        if t not in weather["temperature"] or t not in weather["sun"]:
            continue
        x = [valley["speed"][t], weather["temperature"][t], weather["sun"][t]]
        if kind != "CALM":
            x.append(
                (valley["direction"][t] - 45 * SECTORS.index(kind) + 180) % 360 - 180
            )
        features[t] = x
    columns = list(zip(*features.values()))
    qs = [statistics.quantiles(col, n=4, method="inclusive") for col in columns]
    scales = [max(q3 - q1, floor) for (q1, _, q3), floor in zip(qs, (0.1, 1, 25, 5))]

    def distance(t):
        return sum(((x - q[1]) / s) ** 2 for x, q, s in zip(features[t], qs, scales))

    return sorted(features, key=lambda t: (distance(t), t))


def verify_inlets(directory, t, speed, bearing):
    spec = json.loads((directory / "input.json").read_text())
    forcing = spec["forcing"]
    require(
        (forcing["station"], forcing["utc"], forcing["speed_m_s"], forcing["from_deg"])
        == ("ME00200", label(t), speed, bearing),
        directory.name,
    )
    # Compare vectors with the observed meteorological FROM bearing in true coordinates.
    # Grid convergence is native mesh metadata, not an independent geodetic measurement.
    target = (bearing + 180 - forcing["grid_convergence_deg"]) % 360
    preamble, block = (directory / "0/U").read_text().split("boundaryField", 1)
    require(
        "dimensions [0 1 -1 0 0 0 0]" in preamble, f"{directory.name}: U dimensions"
    )
    require(bool(spec["inlet_sides"]), f"{directory.name}: no inlet")
    max_angle = 0.0
    for side in spec["inlet_sides"]:
        match = re.search(
            rf"\b{side}\s*\{{\s*type fixedValue;\s*value nonuniform List<vector>\s+(\d+)\s+\((.*?)\n\)",
            block,
            re.S,
        )
        require(bool(match), f"{directory.name}: missing {side} velocity patch")
        vectors = re.findall(r"\(([-+\d.eE]+) ([-+\d.eE]+) ([-+\d.eE]+)\)", match[2])
        require(len(vectors) == int(match[1]), f"{directory.name}: patch length")
        for east, north, vertical in vectors:
            east, north = float(east), float(north)
            require(
                math.hypot(east, north) > 0 and float(vertical) == 0,
                "non-horizontal inlet vector",
            )
            angle = math.degrees(math.atan2(east, north))
            max_angle = max(max_angle, abs((angle - target + 180) % 360 - 180))
    require(max_angle < 1e-4, (directory.name, max_angle))
    return max_angle


def run(catalog_file, raw, cases):
    wind = json.loads(catalog_file.read_bytes())["wind"]
    hashes, valley, mountain, weather = (
        {},
        defaultdict(dict),
        defaultdict(dict),
        defaultdict(dict),
    )
    years = range(2021, 2026)
    for year in years:
        files = [
            (f"ME00338_{year}", "ME00338", "DEGO - GIRINI", valley),
            (f"ME00200_{year}", "ME00200", "COLLE DI CADIBONA", mountain),
            (f"weather-ME00338-{year}", "ME00338", "DEGO - GIRINI", weather),
        ]
        for stem, station, name, destination in files:
            for k, values in read_report(
                raw / f"{stem}.csv", station, name, year, hashes
            ).items():
                destination[k].update(values)
    cohorts = defaultdict(list)
    for t, speed in valley["speed"].items():
        kind = sector(speed, valley["direction"].get(t))
        if kind:
            cohorts[t.month, kind].append(t)
    substitutions, readings, bearings = [], [], []
    require(
        len(wind) == len({row["id"] for row in wind}) == 36,
        "duplicate or missing cases",
    )
    for row in wind:
        month, rank = row["month"], row["rank"]
        counts = {k: len(v) for (m, k), v in cohorts.items() if m == month}
        kind = sorted(counts, key=lambda k: (-counts[k], k))[rank - 1]
        require(
            row["id"] == f"M{month:02}-R{rank}"
            and kind == row["sector"]
            and row["hours"] == counts[kind]
            and row["classified"] == sum(counts.values()),
            (row["id"], "class, count or denominator"),
        )
        ordered = reference_order(cohorts[month, kind], kind, valley, weather)
        first = ordered[0]
        t = next(
            h
            for h in ordered
            if sector(mountain["speed"].get(h), mountain["direction"].get(h))
            not in (None, "CALM")
        )
        require(
            label(first) == row["primaryUtc"] and label(t) == row["utc"],
            (row["id"], "UTC selection", label(first), label(t)),
        )
        speed, bearing = mountain["speed"][t], mountain["direction"][t]
        require(
            (speed, bearing, valley["speed"][t])
            == (row["inletSpeed"], row["inletBearing"], row["observed"]),
            (row["id"], "observations"),
        )
        bearings.append(verify_inlets(cases / row["id"], t, speed, bearing))
        readings.append(
            {
                "id": row["id"],
                "primary_utc": label(first),
                "used_utc_start": label(t),
                "used_utc_end": label(t + timedelta(hours=1)),
                "dego_speed_m_s": valley["speed"][t],
                "dego_from_raw_deg": valley["direction"].get(t),
                "dego_class": kind,
                "cadibona_speed_m_s": speed,
                "cadibona_from_deg": bearing,
            }
        )
        if t != first:
            substitutions.append(
                {
                    "id": row["id"],
                    "requested_utc": label(first),
                    "used_utc": label(t),
                    "candidate_rank": ordered.index(t) + 1,
                    "pass_speed_at_original_m_s": mountain["speed"].get(first),
                    "pass_direction_at_original_deg": mountain["direction"].get(first),
                    "pass_speed_used_m_s": speed,
                    "pass_from_used_deg": bearing,
                    "dego_speed_used_m_s": valley["speed"][t],
                }
            )
    require(
        {s["id"] for s in substitutions} == {"M07-R1", "M07-R2", "M07-R3"},
        "July controls",
    )
    expected_ids = {f"M{m:02}-R{r}" for m in range(1, 13) for r in range(1, 4)}
    require(
        {v["id"] for v in readings} == expected_ids
        and len({v["used_utc_start"] for v in readings}) == 36,
        "ID/hour coverage",
    )
    n_classified = sum(len(v) for v in cohorts.values())
    return {
        "status": "passed",
        "catalogue_sha256": hashlib.sha256(catalog_file.read_bytes()).hexdigest(),
        "annual_csv_sha256": hashes,
        "catalogue_records": len(readings),
        "station_hours_checked": 2 * len(readings),
        "primary_hours_reproduced": len(readings),
        "used_hours_reproduced": len(readings),
        "represented_hours": sum(r["hours"] for r in wind),
        "classified_hours": n_classified,
        "calendar_hours": sum(
            24 * calendar.monthrange(y, m)[1] for y in years for m in range(1, 13)
        ),
        "max_native_inlet_downstream_direction_error_deg": max(bearings),
        "july_substitutions": substitutions,
        "records": readings,
        "source": "Regione Liguria / ARPAL OMIRL, annual CSV, quality flag Sì. UTC labels are interval starts, wind directions are meteorological FROM degrees clockwise from north, speeds are hourly means in m/s.",
        "independence": "New CSV parser and class/rank/percentile/timestamp reconstruction. No imports from publication or selection code. Same archived observations and declared selection method; this is a reproducibility check, not an independent instrument or validation of predicted velocities.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--raw",
        required=True,
        type=Path,
        help="directory of the 15 annual OMIRL reports and their acquisition receipts",
    )
    parser.add_argument(
        "--cases",
        required=True,
        type=Path,
        help="directory containing M01-R1 to M12-R3, each with input.json and 0/U",
    )
    parser.add_argument(
        "--catalogue",
        required=True,
        type=Path,
        help="path to val-bormida-model-cases.json",
    )
    parser.add_argument(
        "--output",
        required=True,
        type=Path,
        help="destination for the JSON verification report",
    )
    args = parser.parse_args()
    if args.output.resolve() == args.catalogue.resolve():
        parser.error("The output and input catalogue must be different files")
    outcome = run(args.catalogue, args.raw, args.cases)
    args.output.write_text(
        json.dumps(outcome, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(
        f"Verified {outcome['catalogue_records']} cases from {len(outcome['annual_csv_sha256'])} original annual exports."
    )


if __name__ == "__main__":
    main()
