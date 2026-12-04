"""Audit the anonymous ARPAL/ISPRA Dataview GMT export. Summarise each native series by month."""
import argparse
import csv
import hashlib
import io
import json
import math
import re
import statistics
import zipfile
from collections import Counter, defaultdict
from datetime import datetime, timedelta
from pathlib import Path

STATIONS = {"1043": "Mazzucca", "1044": "Bragno", "1187": "Sanguinetti",
            "1045": "Nazionale", "1047": "Rio Parasacco"}
SOURCE = "https://opas.isprambiente.it/str_dataview_download"


def decode_member(body, code, parameter, start, end):
    head, series = body.decode("cp1252").replace("\r\n", "\n").split("\n\n", 1)
    meta = dict(line.split(": ", 1) for line in head.splitlines())
    if (STATIONS[code] not in meta["Stazione"] or meta["Parametro"] != parameter or
            datetime.fromisoformat(meta["Data inizio"]) != start or
            datetime.fromisoformat(meta["Data fine"]) != end or
            meta["Unità misura"] not in ("µg/m³", "mg/m³", "nSv/h")):
        raise ValueError(f"Unexpected metadata: {meta}")
    times, hours = set(), Counter()
    values, negative, rows = defaultdict(list), Counter(), Counter()
    for row in csv.reader(io.StringIO(series), delimiter=";"):
        if not row:
            continue
        stamp, cell = row
        t = datetime.fromisoformat(stamp)
        if t in times or t < start or t > end or t.minute or t.second:
            raise ValueError(f"Invalid timestamp: {stamp}")
        times.add(t)
        month = t.strftime("%Y-%m")
        rows[month] += 1
        if cell.strip() == "":
            continue
        value = float(cell.replace(",", "."))
        if not math.isfinite(value):
            raise ValueError(f"Invalid observation: {cell}")
        if value < 0:
            negative[month] += 1
        else:
            values[month].append(value)
            hours[t.hour] += 1
    expected = int((end-start).total_seconds() // 3600) + 1
    total = sum(hours.values())
    n_negative = sum(negative.values())
    months = {m: {"rows": n, "nonnegative": len(values[m]), "negative": negative[m],
                  "blank": n-len(values[m])-negative[m],
                  "median_nonnegative": statistics.median(values[m]) if values[m] else None}
              for m, n in sorted(rows.items())}
    return {"station": meta["Stazione"], "parameter": parameter, "unit": meta["Unità misura"],
            "member_sha256": hashlib.sha256(body).hexdigest(), "expected_hour_slots": expected,
            "rows": len(times), "nonnegative": total, "negative": n_negative,
            "blank": len(times)-total-n_negative, "absent_hour_rows": expected-len(times),
            "reporting_hours_GMT_nonnegative": dict(sorted(hours.items())),
            "populated_only_at_midnight": bool(total) and set(hours) == {0}, "months": months}


def audit(directory, start, end):
    stations = {}
    for path in sorted(directory.glob("*.zip")):
        with zipfile.ZipFile(path) as archive:
            channels = {}
            for entry in archive.infolist():
                match = re.fullmatch(r"Dati_(\d+)-([^/]+)\.csv", entry.filename)
                if not match or entry.file_size > 32_000_000:
                    raise ValueError(f"Unexpected file in {path.name}: {entry.filename}")
                code, parameter = match.groups()
                if code not in STATIONS or parameter in channels:
                    raise ValueError(entry.filename)
                channels[parameter] = decode_member(archive.read(entry), code, parameter, start, end)
                if any(c["station"] != channels[parameter]["station"] for c in channels.values()):
                    raise ValueError(f"Mixed stations in {path.name}")
            if not channels or code in stations:
                raise ValueError(f"Empty or repeated station: {path.name}")
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            receipt = path.with_suffix(".json")
            if receipt.exists():
                requested = json.loads(receipt.read_bytes())
                if (requested["sha256"] != digest or requested["code"] != code or
                        set(requested["parameters"]) != set(channels)):
                    raise ValueError(f"Acquisition receipt differs: {path.name}")
            stations[code] = {"zip_sha256": digest, "series": channels}
    if set(stations) != set(STATIONS):
        raise ValueError(f"Missing stations: {set(STATIONS)-set(stations)}")
    return {"source": SOURCE, "station_and_measurement_information": "https://opas.isprambiente.it/ws/",
            "start": start.isoformat(), "end": end.isoformat(), "display_frequency": "Orario (GMT)",
            "quality": "The export supplies no per-row validation flag. Finite negative values are counted separately. Empty and absent slots are never filled. Median uses reported nonnegative values only. A PM series stamped exclusively at midnight cannot be treated as an hourly measured concentration.",
            "nonnegative_station_parameter_values": sum(c["nonnegative"] for s in stations.values() for c in s["series"].values()),
            "stations": stations}


def sample_year(directory, year):
    prefix = f"{year:04d}-".encode()
    records = {}
    for path in sorted(directory.glob("*.zip")):
        with zipfile.ZipFile(path) as archive:
            for entry in archive.infolist():
                if not re.fullmatch(r"Dati_\d+-[^/]+\.csv", entry.filename) or entry.file_size > 32_000_000:
                    raise ValueError(f"Unexpected archive member: {entry.filename}")
                if entry.filename in records:
                    raise ValueError(f"Duplicated channel in archive: {entry.filename}")
                data = archive.read(entry).replace(b"\r\n", b"\n").split(b"\n\n", 1)[1]
                records[entry.filename] = [row for row in data.splitlines() if row.startswith(prefix)]
    return records


def verify_overlap(multiyear, separate, year=2024):
    left, right = sample_year(multiyear, year), sample_year(separate, year)
    channels = left.keys() & right.keys()
    if not channels or any(not left[name] or left[name] != right[name] for name in channels):
        raise ValueError("Shared year has missing or differing channel rows")
    print(f"{year} check: {len(channels)} shared channels, {sum(len(left[name]) for name in channels)} identical rows.")

if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("directory", type=Path)
    cli.add_argument("first_date", type=datetime.fromisoformat)
    cli.add_argument("last_date", type=datetime.fromisoformat)
    cli.add_argument("out", type=Path)
    cli.add_argument("--overlap-2024-cache", type=Path, help="Independent calendar-2024 station ZIP capture")
    args = cli.parse_args()
    result = audit(args.directory, args.first_date, args.last_date + timedelta(days=1, seconds=-1))
    if args.overlap_2024_cache:
        verify_overlap(args.directory, args.overlap_2024_cache)
    args.out.write_text(json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
