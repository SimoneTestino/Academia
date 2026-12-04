"""Count hourly wind-origin classes at Dego–Girini and Colle di Cadibona."""
import argparse
from calendar import monthrange
from collections import Counter, defaultdict
from datetime import datetime
import hashlib
import json
from pathlib import Path
import sys

from regimes import PASS, SECTORS, VALLEY, YEARS, parse, wind_class


def case_index(catalogue):
    by_year = defaultdict(list)
    checked = {}
    if catalogue:
        for record in json.loads(catalogue.read_text())["wind"]:
            hour = datetime.strptime(record["utc"], "%Y-%m-%dT%H:%MZ")
            if hour.month != record["month"] or record["id"] in checked:
                raise ValueError(f"Invalid case ID or month: {record['id']}")
            by_year[hour.year].append((hour, record))
            checked[record["id"]] = {"id": record["id"], "utc": record["utc"]}
    return by_year, checked


def build(archive, catalogue=None, verification=None):
    if (catalogue is None) != (verification is None):
        raise ValueError("Both --catalogue and --case-verification are required for an hourly case audit.")
    by_year, checked = case_index(catalogue)
    sectors = (*SECTORS, "CALM")
    stations = {}
    for station in (VALLEY, PASS):
        counts = {month: Counter() for month in range(1, 13)}
        digests = []
        for year in YEARS:
            path = archive / f"{station}_{year}.csv"
            wind, _, receipt = parse(path)
            if receipt["station"] != station or receipt["year"] != year:
                raise ValueError(f"Station or year mismatch: {path.name}")
            digests.append(receipt["sha256"])
            for hour, speed in wind["speed"].items():
                if hour.year != year:
                    raise ValueError(f"Unexpected UTC year in {path.name}: {hour}")
                sector = wind_class(speed, wind["direction"].get(hour))
                if sector is not None:
                    counts[hour.month][sector] += 1
            for hour, record in by_year[year]:
                speed = wind["speed"][hour]
                bearing = wind["direction"].get(hour)
                label = wind_class(speed, bearing)
                if station == VALLEY:
                    match = record["observed"] == speed and record["sector"] == label
                    checked[record["id"]]["valleyClass"] = label
                else:
                    match = record["inletSpeed"] == speed and record["inletBearing"] == bearing
                    checked[record["id"]]["passClass"] = label
                if not match:
                    raise ValueError(f"Case {record['id']} disagrees with {station} at {hour} UTC")
        months = []
        for month, hours in counts.items():
            expected = sum(monthrange(year, month)[1] * 24 for year in YEARS)
            if sum(hours.values()) > expected:
                raise ValueError(f"Excess classified hours for {station}, month {month}")
            months.append({"expected": expected, "hours": [hours[s] for s in sectors]})
        stations[station] = {"months": months, "sourceSha256": digests}
    if verification:
        if not checked or any("valleyClass" not in row or "passClass" not in row for row in checked.values()):
            raise ValueError("Incomplete paired station audit")
        verification.write_text(json.dumps({
            "modelCatalogueSha256": hashlib.sha256(catalogue.read_bytes()).hexdigest(),
            "checkedCases": len(checked),
            "evidence": "OMIRL hourly records at the representative UTC timestamp for each run. Valley class and speed plus pass bearing and speed compared directly to the display catalogue.",
            "cases": list(checked.values()),
        }, indent=2) + "\n")
    return {"periodUtc": [YEARS.start, YEARS.stop - 1], "sectors": list(sectors), "stations": stations}


def check_release(result):
    reference = json.loads(Path(__file__).with_name("wind-rose.json").read_text())
    if result["periodUtc"] != reference["periodUtc"] or result["sectors"] != reference["sectors"]:
        raise ValueError("The period or sector definitions differ from the release")
    for station, record in result["stations"].items():
        released = reference["stations"][station]
        if record["months"] != released["months"]:
            raise ValueError(f"Monthly counts for {station} differ from the release")
        if record["sourceSha256"] != released["sourceSha256"]:
            print(f"{station}: counts match, archive file digests differ.", file=sys.stderr)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", required=True, type=Path, help="Cache containing annual CSVs and acquisition receipts")
    cli.add_argument("--out", required=True, type=Path, help="Write the compact aggregate JSON here")
    cli.add_argument("--check", action="store_true", help="Compare monthly classes and calendar-hour counts with the release")
    cli.add_argument("--catalogue", type=Path, help="Optional wind-case catalogue for matching the two station observations")
    cli.add_argument("--case-verification", type=Path, help="Write the optional hourly case audit to this file")
    args = cli.parse_args()
    result = build(args.archive, args.catalogue, args.case_verification)
    if args.check:
        check_release(result)
    args.out.write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
