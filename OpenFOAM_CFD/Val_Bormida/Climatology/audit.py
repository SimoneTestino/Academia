"""Independently recount the common-period data with Python's standard library."""

import argparse
import csv
import hashlib
import io
import json
from collections import Counter, defaultdict
from statistics import median

from acquire import CACHE, STATIONS, extract


def run(redownload=False):
    archive = json.loads((CACHE / "wind-history.json").read_text())
    out = {
        "sites": {},
        "aggregates_sha256": hashlib.sha256(
            (CACHE / "wind-history.json").read_bytes()
        ).hexdigest(),
    }
    for code in STATIONS:
        records = {"D": {}, "U": {}}
        for year in range(2021, 2026):
            data = (CACHE / f"{code}_{year}.csv").read_bytes()
            assert (
                hashlib.sha256(data).hexdigest()
                == archive["stations"][code]["archive_audit"][str(year)]["sha256"]
            )
            field = None
            for row in csv.reader(io.StringIO(data.decode("cp1252"))):
                if not row:
                    continue
                if row[0] == "Parametro":
                    field = "D" if "Gradi_Nord" in row[1] else "U"
                if len(row) == 5 and row[-1] == "Sì":
                    assert row[0] not in records[field]
                    records[field][row[0]] = float(row[2])
        roles = defaultdict(Counter)
        for t, spd in records["U"].items():
            if spd < 0.5:
                continue
            deg = records["D"].get(t, -1.0)
            if not (0 < deg <= 360):
                continue
            m = int(t[3:5])
            hour = t[-5:-3]
            sea = (
                "DJF"
                if m in (12, 1, 2)
                else "MAM"
                if m < 6
                else "JJA"
                if m < 9
                else "SON"
            )
            sec = int((deg + 11.25) // 22.5) % 16
            bin_id = sum(spd >= v for v in (2.0, 4.0, 8.0))
            roles[(sea, int(hour))][(sec, bin_id)] += 1
        ref = archive["stations"][code]
        checked = 0
        for season, byhour in ref["by_season_hour_utc"].items():
            for hour, stats in byhour.items():
                for sec, counts in enumerate(stats["sector_speed_bin_hours"]):
                    for bin_id, n in enumerate(counts):
                        assert n == roles[(season, int(hour))][(sec, bin_id)]
                        checked += 1
        med = median(records["U"].values())
        assert med == ref["overall"]["speed_median_m_s"]
        out["sites"][code] = {
            "valid_speed": len(records["U"]),
            "checked_season_hour_sector_speed_bins": checked,
            "computed_median_m_s": med,
        }
    if redownload:
        code = "ME00338"
        data, receipt = extract(code, STATIONS[code], 2023)
        assert data == (CACHE / f"{code}_2023.csv").read_bytes()
        out["independent_redownload"] = receipt
    else:
        existing = CACHE / "audit.json"
        if existing.exists():
            earlier = json.loads(existing.read_text()).get("independent_redownload")
            if (
                earlier
                and earlier["sha256"]
                == archive["stations"]["ME00338"]["archive_audit"]["2023"]["sha256"]
            ):
                out["independent_redownload"] = earlier
    (CACHE / "audit.json").write_text(
        json.dumps(out, ensure_ascii=False, indent=2) + "\n"
    )
    print(out["sites"])


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--redownload", action="store_true")
    run(ap.parse_args().redownload)
