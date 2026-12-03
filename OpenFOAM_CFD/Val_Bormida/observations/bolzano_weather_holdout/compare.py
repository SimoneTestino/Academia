"""Verify a spatial wind background at completely withheld BTEX surface stations."""

import argparse
import csv
from collections import Counter, defaultdict
from datetime import datetime, timedelta
from hashlib import sha256
import io
import json
from math import asin, cos, fsum, hypot, radians, sin, sqrt
from pathlib import Path
from statistics import median
from zipfile import ZipFile

TABLE = "datasets/BTEX_Import_weatherSt.tab"
ORIGINAL = "OriginalFiles/BTEX_GroudWeatherStations.dat"
METADATA = "OriginalFiles/Falocchi_etal_BTEX_DataSet_Metadata.pdf"
START = datetime(2017, 2, 14)
END = START + timedelta(days=1)


def digest(data):
    return sha256(data).hexdigest()


def distance(a, b):
    """Great-circle horizontal distance (metres), IUGG mean Earth radius."""
    phi1, lon1 = map(radians, a[:2])
    phi2, lon2 = map(radians, b[:2])
    h = (
        sin((phi2 - phi1) / 2) ** 2
        + cos(phi1) * cos(phi2) * sin((lon2 - lon1) / 2) ** 2
    )
    return 2 * 6371008.8 * asin(sqrt(h))


def vector(speed, direction):
    if speed == 0:
        return (0.0, 0.0)
    if direction is None or speed < 0 or not 0 <= direction <= 360:
        return None
    azimuth = radians(direction)
    return (-speed * sin(azimuth), -speed * cos(azimuth))


def load_day(folder):
    with ZipFile(folder / "series.zip") as archive:
        raw = archive.read(TABLE)
    with ZipFile(folder / "original.zip") as archive:
        original = archive.read(ORIGINAL)
        metadata = archive.read(METADATA)
    native = {
        (r["ID"], r["DataTime[UTC+1]"]): r
        for r in csv.DictReader(io.StringIO(original.decode()), delimiter="\t")
    }
    rows = csv.DictReader(io.StringIO(raw.decode().split("*/\n", 1)[1]), delimiter="\t")
    stations, records, seen = {}, defaultdict(dict), set()
    quality = Counter()
    for row in rows:
        at = datetime.fromisoformat(row["Date/Time"])
        if not START < at <= END:
            continue
        station = row["Event"]
        assert (at, station) not in seen
        seen.add((at, station))
        location = tuple(
            float(row[k]) for k in ("Latitude", "Longitude", "Elevation [m a.s.l.]")
        )
        assert location == stations.setdefault(station, location)
        if not row["ff [m/s]"]:
            quality["missing_speed"] += 1
            continue
        speed = float(row["ff [m/s]"])
        direction = float(row["dd [deg]"]) if row["dd [deg]"] else None
        src = native[station, at.isoformat(timespec="seconds")]
        assert speed == float(src["WG[ms-1]"])
        if direction is not None:
            assert direction == float(src["WR[degN]"])
        combined = vector(speed, direction)
        if combined is None:
            quality["rejected_wind_pair"] += 1
            continue
        if speed == 0:
            quality["zero_speed"] += 1
            if direction is None or not 0 <= direction <= 360:
                quality["zero_speed_without_valid_direction"] += 1
        records[at][station] = combined
        quality["matching_original_native_values"] += 1
    assert len(records) == 144 and len(seen) == len(stations) * 144
    assert set(records) == {START + timedelta(minutes=10 * k) for k in range(1, 145)}
    hashes = {
        TABLE: digest(raw),
        ORIGINAL: digest(original),
        METADATA: digest(metadata),
    }
    return stations, records, quality, hashes


def metrics(rows):
    # Every sample is a paired held-out station and ten-minute interval.
    out = {}
    for method in ("nearest", "three_neighbours"):
        speed_error, east_error, north_error = [], [], []
        for row in rows:
            u, v = row["observed"]
            x, y = row[method]
            speed_error.append(hypot(x, y) - hypot(u, v))
            east_error.append(x - u)
            north_error.append(y - v)
        n = len(rows)
        vector_error = [hypot(a, b) for a, b in zip(east_error, north_error)]
        out[method] = {
            "vector_rmse_m_s": sqrt(fsum(e * e for e in vector_error) / n),
            "mean_vector_error_m_s": fsum(vector_error) / n,
            "median_vector_error_m_s": median(vector_error),
            "speed_mae_m_s": fsum(map(abs, speed_error)) / n,
            "speed_bias_m_s": fsum(speed_error) / n,
            "east_bias_m_s": fsum(east_error) / n,
            "north_bias_m_s": fsum(north_error) / n,
        }
    return out


def evaluate(stations, records):
    separations = {
        s: {other: distance(x, y) for other, y in stations.items() if other != s}
        for s, x in stations.items()
    }
    predictions, per_station = [], {}
    for target in sorted(stations):
        subset = []
        # The target is removed before selecting donors. No model parameters are fitted.
        for at, field in sorted(records.items()):
            if target not in field:
                continue
            candidates = sorted(
                (separations[target][s], s) for s in field if s != target
            )
            if len(candidates) < 3:
                continue
            nearest = candidates[:3]
            weights = [1 / d**2 for d, _ in nearest]
            u, v = [
                fsum(w * field[s][axis] for (_, s), w in zip(nearest, weights))
                / fsum(weights)
                for axis in (0, 1)
            ]
            subset.append(
                {
                    "station": target,
                    "at": at,
                    "observed": field[target],
                    "nearest": field[nearest[0][1]],
                    "three_neighbours": (u, v),
                    "closest_km": nearest[0][0] / 1000,
                    "third_km": nearest[-1][0] / 1000,
                }
            )
        if subset:
            per_station[target] = {
                "station_elevation_asl_m": stations[target][2],
                "count": len(subset),
                "median_nearest_distance_km": median(r["closest_km"] for r in subset),
                "median_third_distance_km": median(r["third_km"] for r in subset),
                "metrics": metrics(subset),
            }
            predictions.extend(subset)
    canonical = [
        {
            "station": r["station"],
            "end": r["at"].isoformat(),
            "observed": r["observed"],
            "nearest": r["nearest"],
            "three_neighbours": r["three_neighbours"],
        }
        for r in predictions
    ]
    return {
        "target_stations": len(per_station),
        "matched_station_intervals": len(predictions),
        "ten_minute_windows": len(records),
        "aggregate": metrics(predictions),
        "by_station": per_station,
        "station_without_usable_wind": sorted(set(stations) - set(per_station)),
        "predictions_sha256": digest(json.dumps(canonical, allow_nan=False).encode()),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archives", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    stations, records, quality, hashes = load_day(args.archives)
    result = evaluate(stations, records)
    result.update(
        source_doi="10.1594/PANGAEA.898760",
        licence="CC BY 4.0",
        units="m/s",
        nominal_wind_instrument_height_agl_m=10,
        individual_actual_heights_agl_m=None,
        surface_stations_in_archive=len(stations),
        expected_site_windows=len(stations) * 144,
        time_label="10-minute interval end; identical labels in native file labelled UTC+1",
        measurements=dict(quality),
        archive_member_sha256=hashes,
    )
    args.output.write_text(
        json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )
    print(
        json.dumps(
            {
                k: result[k]
                for k in (
                    "target_stations",
                    "matched_station_intervals",
                    "aggregate",
                    "measurements",
                )
            }
        )
    )


if __name__ == "__main__":
    main()
