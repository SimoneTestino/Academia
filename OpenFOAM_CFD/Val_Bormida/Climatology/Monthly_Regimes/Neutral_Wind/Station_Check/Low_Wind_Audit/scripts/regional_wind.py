"""Reconcile wind records across the nine OMIRL anemometers in the terrain-map extent."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta
import json
from pathlib import Path
import time

from neighbors import capture, extract, write_json
from raw_audit import PERIODS, read_export

SITES = {
    "ME00338": "DEGO - GIRINI", "ME00200": "COLLE DI CADIBONA", "ME00334": "STELLA - BURDONE",
    "ME00214": "MONTE SETTEPANI", "ME00045": "SAVONA - ISTITUTO NAUTICO", "ME00055": "CASTELLARI",
    "ME00199": "PASSO DEL TURCHINO", "ME00270": "MARINA LOANO", "ME00310": "ARENZANO-PORTO",
}


def describe_windows(speeds, year):
    """Use equal 70-day windows with the same calendar bounds at every station and year."""
    split = datetime(year, 7, 10)
    span = timedelta(days=70)
    result = {}
    for label, start, end in (("before", split - span, split), ("after", split, split + span)):
        rows = sorted((t, v) for t, v in speeds.items() if start <= t < end)
        weak = [t for t, v in rows if v <= 2]
        result[label] = {"start_utc_inclusive": start.isoformat() + "Z", "end_utc_exclusive": end.isoformat() + "Z",
                         "expected_hours": 1680, "observed_hours": len(rows), "hours_at_most_0p2_ms": len(weak),
                         "hours_below_0p5_ms": sum(v < 5 for t, v in rows),
                         "first_at_most_0p2_utc": weak[0].isoformat() + "Z" if weak else None,
                         "last_at_most_0p2_utc": weak[-1].isoformat() + "Z" if weak else None}
    return result


def report_site(task):
    site, args = task
    result = {"name": SITES[site], "periods": {}}
    for period in PERIODS:
        filename = f"{site}_{period}.csv"
        path = next((p / filename for p in (args.existing, args.controls, args.cache)
                     if (p / filename).is_file()), args.cache / filename)
        if not path.is_file() and args.acquire:
            year = int(period[:4])
            first, last = {"2026_11": ("01/11", "30/11"), "2026_01-10": ("01/01", "31/10")}.get(period, ("01/01", "31/12"))
            for attempt in range(3):
                try:
                    capture(path, lambda: extract(site, SITES[site], year, first, last))
                    break
                except (ValueError, RuntimeError, OSError):
                    if attempt == 2:
                        raise
                    time.sleep(2)
        values, meta = read_export(path, site)
        if meta["station_name"] != SITES[site]:
            raise ValueError(f"Wrong station in {path}")
        local = values["speed"]
        dirs = values["bearing"]
        if period in ("2023", "2024", "2025"):
            result.setdefault("july_windows", {})[period] = describe_windows(local, int(period))
        result["periods"][period] = {
            "file": filename, "source_sha256": meta["source_sha256"], "requested_hours": meta["expected_hours"],
            "first_utc": meta["requested_first_utc"], "last_utc": meta["requested_last_utc"],
            "valid_speed_hours": len(local), "calm_hours_below_0p5": sum(s < 5 for s in local.values()),
            "moving_hours_with_direction": sum(s >= 5 and 0 < dirs.get(t, -1) <= 360 for t, s in local.items()),
        }
        print(site, period, len(local), flush=True)
    return site, result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("existing", type=Path)
    cli.add_argument("controls", type=Path)
    cli.add_argument("cache", type=Path)
    cli.add_argument("--acquire", action="store_true")
    cli.add_argument("--out", type=Path, default=Path(__file__).resolve().parents[1] / "data/regional-wind.json")
    args = cli.parse_args()
    args.cache.mkdir(exist_ok=True, parents=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        stations = dict(pool.map(report_site, ((s, args) for s in SITES)))
    write_json(args.out, {
        "scope": "OMIRL wind stations in the extended terrain rectangle, 7.99–8.76 E and 44.12–44.96 N, on the 2 December 2026 station layer. The terrain rectangle exceeds the solved CFD domain.",
        "source": "https://ambientepub.regione.liguria.it/SiraQualMeteo/script/",
        "observations": "Hourly UTC interval starts; accepted mean horizontal speeds in m/s; missing hours kept missing.",
        "units_of_count": "Station-hours; parallel observations at different sites are counted separately.",
        "valid_speed_station_hours": sum(p["valid_speed_hours"] for s in stations.values() for p in s["periods"].values()),
        "stations": stations,
    })
