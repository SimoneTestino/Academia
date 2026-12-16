"""Audit the two winters at the original 19 site identifiers without publishing raw station series."""

import argparse
from datetime import datetime, timedelta
from pathlib import Path
import numpy as np
from unittest.mock import patch
import time
import sys
import json
import hashlib

YEARS = {2025: 31, 2026: 15}


def times(year):
    start = datetime(year, 11, 1)
    return [start + timedelta(hours=i) for i in range((30 + YEARS[year]) * 24 + 1)]


def acquire(wrf, cache, save):
    sys.path.insert(0, str(wrf / "Network/scripts"))
    import network as n

    reference = n.read(wrf / "Network/data/stations.json")
    metadata = {}
    registered = list(n.from_reference(reference))
    for year, last in YEARS.items():
        folder = cache / str(year)
        folder.mkdir(exist_ok=True, parents=True)
        ts = times(year)
        speed = np.full((len(ts) - 1, len(registered)), np.nan)
        direction = np.full_like(speed, np.nan)
        for j, (k, _, name) in enumerate(registered):
            path = folder / (k + ".csv")
            if not path.exists():
                with patch.object(n.acquire, "urlopen", n.curlopen):
                    csv, rec = n.acquire.extract(k, name, year, "01/11", f"{last}/12")
                n.save(path.with_suffix(".json"), rec)
                path.write_bytes(csv)
                time.sleep(1.0)
            values, qa = n.read_export(path, k)
            if (
                qa["station_name"] != name
                or qa["requested_first_utc"] != f"{year}-11-01T00:00Z"
                or qa["expected_hours"] != len(speed)
            ):
                raise ValueError(f"{year} {k} metadata or window mismatch")
            for i, t in enumerate(ts[:-1]):
                s = values["speed"].get(t)
                if s is None:
                    continue
                r = n.pair(s / 10, values["bearing"].get(t))
                if not 0 <= r["speed_m_s"] < 100:
                    raise ValueError("Invalid speed")
                speed[i, j], direction[i, j] = r["speed_m_s"], r["from_deg"]
            metadata[f"{year}-{k}"] = dict(
                accepted=int(np.isfinite(speed[:, j]).sum()),
                eligible_directions=int(np.isfinite(direction[:, j]).sum()),
                requested=len(speed),
                data_sha256=hashlib.sha256(
                    np.column_stack([speed[:, j], direction[:, j]])
                    .astype("<f8")
                    .tobytes()
                ).hexdigest(),
            )
            print(year, k, metadata[f"{year}-{k}"]["accepted"], len(speed), flush=True)
        np.savez_compressed(
            cache / f"measurements-{year}.npz",
            sites=[k for k, _, _ in registered],
            speed=speed,
            direction=direction,
            t=[t.isoformat() + "Z" for t in ts[:-1]],
        )
    save.mkdir(exist_ok=True, parents=True)
    (save / "panels.json").write_text(json.dumps(metadata, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("project", "cache", "out"):
        p.add_argument(key, type=Path)
    a = p.parse_args()
    acquire(a.project.resolve() / "Transport/Coastal_December/WRF", a.cache, a.out)
