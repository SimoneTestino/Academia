"""Audit the published monthly table, optionally rereading every OMIRL hourly extract."""
import argparse
import csv
from collections import Counter
import hashlib
import json
from pathlib import Path
import math
from datetime import datetime, timedelta

def observed(path):
    blocks = {}
    kind = None
    with path.open(encoding="cp1252") as stream:
        for record in csv.reader(stream):
            if record and record[0] == "Parametro":
                family, description = record[1].split(" - ", 1)
                kind = description.split()[0] if family == "VENTO" else family
                blocks[kind] = {}
            elif len(record) == 5 and record[-1] == "Sì":
                start = datetime.strptime(record[0], "%d/%m/%Y %H:%M")
                assert start + timedelta(hours=1) == datetime.strptime(record[1], "%d/%m/%Y %H:%M")
                assert start not in blocks[kind]
                blocks[kind][start] = float(record[2])
    return blocks

def audit(doc, cache):
    assert [m["month"] for m in doc["months"]] == list(range(1,13))
    assert len(doc["source_sha256"]) == 15
    groups = Counter()
    observations = {}
    if cache:
        for name, expected in doc["source_sha256"].items():
            data = cache / name
            assert hashlib.sha256(data.read_bytes()).hexdigest() == expected
            if not name.startswith("ME00200"):
                for kind, values in observed(data).items():
                    observations.setdefault(kind, {}).update(values)
        angles = "N NE E SE S SW W NW".split()
        speeds = next(v for k,v in observations.items() if k.startswith("INTENSIT"))
        bearings = next(v for k,v in observations.items() if k.startswith("DIREZIONE"))
        for t, speed in speeds.items():
            bearing = bearings.get(t, -1)
            if 0 <= speed < 0.5:
                groups[t.month, "CALM"] += 1
            elif speed >= .5 and 0 < bearing <= 360:
                groups[t.month, angles[math.floor((bearing+22.5)/45)%8]] += 1
    for m in doc["months"]:
        denom = m["classified_wind_hours"]
        assert sum(m["class_counts"].values()) == denom
        assert denom+m["rejected_direction_hours"] == m["valid_speed_hours"] <= m["expected_hours"]
        ranked = sorted(m["class_counts"], key=lambda k: (-m["class_counts"][k],k))
        assert [x["wind_class"] for x in m["regimes"]] == ranked[:3]
        if cache:
            assert all(groups[m["month"],key] == count for key,count in m["class_counts"].items())
        for record in m["regimes"]:
            assert record["wind_hours"] == m["class_counts"][record["wind_class"]]
            assert 0 < record["joint_weather_hours"] <= record["wind_hours"]
            assert abs(record["share_of_classified"] - record["wind_hours"]/denom) <= 5.0001e-7
            rep = record["representative"]
            when = datetime.fromisoformat(rep["utc_start"][:-1])
            assert when.month == m["month"] and 2021 <= when.year <= 2025
            assert (record["wind_class"]=="CALM") == (rep["from_deg"] is None)
            if cache:
                assert rep["speed_m_s"] == speeds[when]
                assert rep["from_deg"] is None or rep["from_deg"] == bearings[when]
                assert rep["temperature_C"] == observations["TEMPERATURA"][when]
                assert rep["irradiance_W_m2"] == observations["RADIAZIONE SOLARE"][when]
    totals = {k:sum(m[k] for m in doc["months"]) for k in ("expected_hours","valid_speed_hours",
        "classified_wind_hours","temperature_hours","irradiance_hours")}
    assert totals["expected_hours"] == 43824
    print(json.dumps({"monthly_groups":36,"candidate_area_pairs":72,"hourly_checks":bool(cache),**totals}))

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=Path, default=Path(__file__).with_name("monthly-regimes.json"))
    parser.add_argument("--cache", type=Path)
    args = parser.parse_args()
    audit(json.loads(args.table.read_text()), args.cache)
