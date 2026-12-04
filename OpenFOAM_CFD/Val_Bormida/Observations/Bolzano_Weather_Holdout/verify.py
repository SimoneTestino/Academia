"""Recalculate the score from the original author file with independent vector arithmetic."""

import argparse
import cmath
import csv
from collections import defaultdict
from datetime import datetime
import hashlib
import io
import json
from math import acos, cos, pi, sin, sqrt
from pathlib import Path
from statistics import mean
from zipfile import ZipFile

import compare


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archives", type=Path)
    parser.add_argument("comparison", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    saved = json.loads(args.comparison.read_bytes())
    # Tabular edition supplies the availability mask: the DAT has variable-length
    # records at some sites with missing channels. Never positionally reinterpret those rows.
    with ZipFile(args.archives / "series.zip") as fp:
        primary = fp.read(compare.TABLE).decode().split("*/\n", 1)[1]
    eligible = {
        (r["Event"], datetime.fromisoformat(r["Date/Time"]))
        for r in csv.DictReader(io.StringIO(primary), delimiter="\t")
        if r["ff [m/s]"]
        and (
            float(r["ff [m/s]"]) == 0
            or r["dd [deg]"]
            and 0 <= float(r["dd [deg]"]) <= 360
        )
        and compare.START < datetime.fromisoformat(r["Date/Time"]) <= compare.END
    }
    with ZipFile(args.archives / "original.zip") as fp:
        raw = fp.read(compare.ORIGINAL).decode()
    data, coordinates = defaultdict(dict), {}
    for r in csv.DictReader(io.StringIO(raw), delimiter="\t"):
        station, at = r["ID"], datetime.fromisoformat(r["DataTime[UTC+1]"])
        if (station, at) not in eligible:
            continue
        lat, lon = (float(r[k]) * pi / 180 for k in ("Lat.[E]", "Lon.[N]"))
        coordinates[station] = (cos(lat) * cos(lon), cos(lat) * sin(lon), sin(lat))
        speed, bearing = float(r["WG[ms-1]"]), float(r["WR[degN]"])
        # Real axis east, imaginary axis north. Air moves away from its named origin.
        data[at][station] = cmath.rect(speed, -(90 + bearing) * pi / 180)
    assert (
        len(eligible)
        == sum(map(len, data.values()))
        == saved["matched_station_intervals"]
    )
    residuals, speed_errors = defaultdict(list), defaultdict(list)
    station_error = defaultdict(list)
    for field in data.values():
        for target in field:
            donor_ids = sorted(set(field) - {target})
            assert target not in donor_ids
            angles = {
                i: acos(
                    max(
                        -1,
                        min(
                            1,
                            sum(
                                a * b
                                for a, b in zip(coordinates[target], coordinates[i])
                            ),
                        ),
                    )
                )
                for i in donor_ids
            }
            selected = sorted(donor_ids, key=angles.get)[:3]
            weights = [angles[i] ** -2 for i in selected]
            reference = sum(field[i] * w for i, w in zip(selected, weights)) / sum(
                weights
            )
            for name, predicted in (
                ("nearest", field[selected[0]]),
                ("three_neighbours", reference),
            ):
                error = abs(predicted - field[target])
                residuals[name].append(error**2)
                speed_errors[name].append(abs(abs(predicted) - abs(field[target])))
                station_error[target, name].append(error**2)
    discrepancies = []
    for name in residuals:
        for expected, reproduced in (
            (saved["aggregate"][name]["vector_rmse_m_s"], sqrt(mean(residuals[name]))),
            (saved["aggregate"][name]["speed_mae_m_s"], mean(speed_errors[name])),
        ):
            discrepancies.append(abs(expected - reproduced))
        for station, spec in saved["by_station"].items():
            sample = station_error[station, name]
            assert len(sample) == spec["count"]
            discrepancies.append(
                abs(spec["metrics"][name]["vector_rmse_m_s"] - sqrt(mean(sample)))
            )
    assert max(discrepancies) < 1e-8
    for bearing, expected in ((0, -1j), (90, -1 + 0j), (180, 1j), (270, 1 + 0j)):
        got = complex(*compare.vector(1, bearing))
        assert abs(got - expected) < 1e-12
    assert compare.vector(0, None) == (0, 0) and compare.vector(0, 364) == (0, 0)
    assert compare.vector(1, 364) is None
    result = {
        "comparison_sha256": hashlib.sha256(args.comparison.read_bytes()).hexdigest(),
        "native_station_interval_pairs_replayed": len(eligible),
        "pooled_and_per_site_score_checks": len(discrepancies),
        "max_absolute_score_difference_m_s": max(discrepancies),
        "cardinal_wind_and_zero_speed_checks": True,
        "withheld_id_excluded_all_predictions": True,
    }
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
