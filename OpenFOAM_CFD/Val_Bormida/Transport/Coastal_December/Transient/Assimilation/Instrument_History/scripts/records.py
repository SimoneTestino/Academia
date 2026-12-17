"""Join the OMIRL record on complete UTC calendar supports with explicit missingness."""

import argparse
import json
import sys
import time
from datetime import datetime, timedelta
from pathlib import Path
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parents[1]
GEO = HERE.parent / "data/geography.json"
ORIGINAL = {
    "ME00045",
    "ME00055",
    "ME00199",
    "ME00200",
    "ME00214",
    "ME00270",
    "ME00310",
    "ME00334",
    "ME00338",
}
HOUR = timedelta(hours=1)
BEGIN = datetime(2021, 1, 1)
END = datetime(2026, 12, 1)
N = (END - BEGIN) // HOUR
WRF = "Transport/Coastal_December/WRF/Network/scripts"


def read(p):
    return json.loads(p.read_bytes())


def require(test, reason):
    if not test:
        raise ValueError(reason)


def compare(obj, name, write):
    path = HERE / "data" / (name + ".json")
    b = (
        json.dumps(
            obj,
            sort_keys=True,
            ensure_ascii=False,
            allow_nan=False,
            separators=(",", ":"),
        )
        + "\n"
    ).encode()
    if write:
        path.write_bytes(b)
    require(path.read_bytes() == b, "Unexpected revision: " + name)


def periods(station, a):
    # Reuse the original windows even when other extracts include the same dates.
    if station in ORIGINAL:
        for y in range(2021, 2026):
            yield (
                a.nine / f"{station}_{y}.csv",
                datetime(y, 1, 1),
                datetime(y + 1, 1, 1),
            )
        yield (
            a.nine / f"{station}_2026_01-10.csv",
            datetime(2026, 1, 1),
            datetime(2026, 11, 1),
        )
        yield a.nine / f"{station}_2026_11.csv", datetime(2026, 11, 1), END
    else:
        for y in range(2021, 2025):
            yield (
                a.inputs / f"{station}-{y}.csv",
                datetime(y, 1, 1),
                datetime(y + 1, 1, 1),
            )
        yield (
            a.inputs / f"{station}-2025-Q1-Apr.csv",
            datetime(2025, 1, 1),
            datetime(2025, 5, 1),
        )
        yield (
            a.icon / "additional" / ("2025-" + station + ".csv"),
            datetime(2025, 5, 1),
            datetime(2025, 11, 1),
        )
        yield (
            a.icon / "2025" / (station + ".csv"),
            datetime(2025, 11, 1),
            datetime(2026, 1, 1),
        )
        yield (
            a.icon / "additional" / (station + ".csv"),
            datetime(2026, 1, 1),
            datetime(2026, 11, 1),
        )
        yield a.icon / "2026" / (station + ".csv"), datetime(2026, 11, 1), END


def get(p, network, station, name, first, last):
    require(
        not p.exists() and not p.with_suffix(".json").exists(),
        "Orphan input, review before retry",
    )
    p.parent.mkdir(parents=True, exist_ok=True)
    require(first.year == (last - HOUR).year, "Single year only")
    for step in range(3):
        try:
            with patch.object(network.acquire, "urlopen", network.curlopen):
                body, receipt = network.acquire.extract(
                    station,
                    name,
                    first.year,
                    first.strftime("%d/%m"),
                    (last - HOUR).strftime("%d/%m"),
                )
            break
        except Exception:
            if step == 2:
                raise
            time.sleep(8 * (step + 1))
    p.write_bytes(body)
    network.save(p.with_suffix(".json"), receipt)
    time.sleep(2)


def stamp(t):
    return t.isoformat(timespec="minutes") + "Z"


def site(a, network, key, name):
    x = np.full(N, -99, dtype=np.int16)
    d = np.full(N, -99, dtype=float)
    meta = []
    at = BEGIN
    for p, start, end in periods(key, a):
        require(at == start, "Coverage gap")
        stop = datetime(2026, 12, 16) if key not in ORIGINAL and end == END else end
        if not p.exists() and a.get:
            get(p, network, key, name, start, stop)
        rows, rec = network.read_export(p, key)
        require(
            rec["station_name"] == name
            and rec["requested_first_utc"] == stamp(start)
            and rec["requested_last_utc"] == stamp(stop - HOUR)
            and rec["expected_hours"] == (stop - start) // HOUR,
            "Unexpected archive window " + p.name,
        )
        rec["analysis_end_exclusive"] = stamp(end)
        for column, source in ((x, "speed"), (d, "bearing")):
            for t, value in rows[source].items():
                require(start <= t < stop and value != -99, "Timestamp or flag")
                if t >= end:
                    continue
                column[(t - BEGIN) // HOUR] = value
        meta.append(rec)
        at = end
        print(p.name, len(rows["speed"]), flush=True)
    require(
        at == END and np.all((x == -99) | ((x >= 0) & (x <= 1000))),
        "Unexpected support or speeds",
    )
    return x, d, meta


def load(a):
    sys.path.insert(0, str(a.project / WRF))
    import network

    a.work.mkdir(parents=True, exist_ok=True)
    loc = read(GEO)["liguria"]["locations"]
    require(len(loc) == 19 and ORIGINAL < loc.keys(), "Network changed")
    result = {}
    for key, point in loc.items():
        name = point["name"].upper()
        x, d, meta = site(a, network, key, name)
        speed, angle = 0, 0
        # Independently retrieved observations from the ICON benchmark.
        if key in ORIGINAL:
            checks = [
                (
                    a.icon / "additional" / ("2025-" + key + ".csv"),
                    datetime(2025, 5, 1),
                    datetime(2025, 11, 1),
                ),
                (
                    a.icon / "2025" / (key + ".csv"),
                    datetime(2025, 11, 1),
                    datetime(2026, 1, 1),
                ),
                (
                    a.icon / "additional" / (key + ".csv"),
                    datetime(2026, 1, 1),
                    datetime(2026, 11, 1),
                ),
                (
                    a.icon / "2026" / (key + ".csv"),
                    datetime(2026, 11, 1),
                    datetime(2026, 12, 16),
                ),
            ]
            for path, start, stop in checks:
                if not path.exists() and a.get:
                    get(path, network, key, name, start, stop)
                extra, rec = network.read_export(path, key)
                first = datetime.fromisoformat(rec["requested_first_utc"].rstrip("Z"))
                require(
                    first == start and rec["requested_last_utc"] == stamp(stop - HOUR),
                    "Overlap dates",
                )
                last = min(
                    datetime.fromisoformat(rec["requested_last_utc"].rstrip("Z")),
                    END - HOUR,
                )
                for col, label in ((x, "speed"), (d, "bearing")):
                    overlap = col[(first - BEGIN) // HOUR : (last - BEGIN) // HOUR + 1]
                    other = [
                        extra[label].get(first + j * HOUR, -99)
                        for j in range(len(overlap))
                    ]
                    require(
                        np.array_equal(overlap, other), f"Revised {label} {key} {first}"
                    )
                speed += sum(t <= last for t in extra["speed"])
                angle += sum(t <= last for t in extra["bearing"])
        result[key] = dict(
            name=name,
            series=meta,
            accepted_speed=int((x >= 0).sum()),
            accepted_bearing=int((d != -99).sum()),
            checked_speed=speed,
            checked_direction=angle,
        )
        np.savez_compressed(a.work / (key + ".npz"), speed=x, bearing=d)
    require(sum(len(r["series"]) for r in result.values()) == 153, "Archive list")
    previous = read(
        a.project
        / "Climatology/Monthly_Regimes/Neutral_Wind/Station_Check/Low_Wind_Audit/data/regional-wind.json"
    )
    changes = []
    for k in sorted(ORIGINAL):
        periods_by_start = {
            rec["requested_first_utc"]: rec for rec in result[k]["series"]
        }
        for ref in previous["stations"][k]["periods"].values():
            now = periods_by_start[ref["first_utc"]]
            if now["source_sha256"] != ref["source_sha256"]:
                changes.append(
                    (k, ref["first_utc"], ref["source_sha256"], now["source_sha256"])
                )
    require(
        changes
        == [
            (
                "ME00200",
                "2023-01-01T00:00Z",
                "a190a30763f020c8a1458b370d2f37fb4c85363ee3240b8ebdbb3c7a826166ad",
                "6824f68f5c21ddfd97ecb60235ad76748b0f9166e8b0dc26132002216324802d",
            )
        ],
        "Unexplained revision",
    )
    require(
        sum(result[k]["accepted_speed"] for k in ORIGINAL)
        == previous["valid_speed_station_hours"] + 16
        == 460324,
        "Expected the repeat extract of Cadibona 2023 to add 16 valid speed hours",
    )
    if a.earlier:
        old, ref = network.read_export(a.earlier / "ME00200_2023.csv", "ME00200")
        require(ref["source_sha256"] == changes[0][2], "Earlier extract")
        with np.load(a.work / "ME00200.npz", allow_pickle=False) as files:
            s, d = files["speed"].copy(), files["bearing"].copy()
        for array, col in ((s, "speed"), (d, "bearing")):
            start = (datetime(2023, 1, 1) - BEGIN) // HOUR
            arr = np.array(
                [
                    old[col].get(datetime(2023, 1, 1) + i * HOUR, -99)
                    for i in range(8760)
                ]
            )
            original = array[start : start + 8760]
            require(
                np.count_nonzero((arr != -99) & (original != -99) & (arr != original))
                == 1
                and np.count_nonzero((arr != -99) & (original == -99)) == 0
                and np.count_nonzero((arr == -99) & (original != -99)) == 16,
                "Check one revised record and 16 additions",
            )
            array[start : start + 8760] = arr
        np.savez_compressed(a.work / "earlier.npz", speed=s, bearing=d)
    compare(result, "receipts", a.write)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("project", "nine", "icon", "inputs", "work"):
        p.add_argument(name, type=Path)
    p.add_argument(
        "--get", action="store_true", help="Retrieve missing archive windows, serially"
    )
    p.add_argument(
        "--earlier",
        type=Path,
        help="Directory containing the earlier Cadibona 2023 extract, if kept",
    )
    p.add_argument("--write", action="store_true")
    load(p.parse_args())
