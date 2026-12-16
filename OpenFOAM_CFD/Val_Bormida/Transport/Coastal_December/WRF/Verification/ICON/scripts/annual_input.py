"""Acquire the ten missing calendar months. Reuse the two previously verified winter panels."""

from datetime import datetime, timedelta
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
from unittest.mock import patch
import numpy as np


def annual_hours():
    first = datetime(2025, 11, 1)
    end = datetime(2026, 12, 1)
    return [first + i * timedelta(hours=1) for i in range((end - first).days * 24 + 1)]


def acquire(wrf, cache, folder):
    sys.path.insert(0, str(wrf / "Network/scripts"))
    import network as n

    records = n.read(wrf / "Network/data/stations.json")
    keys = list(n.from_reference(records))
    expected = [k for k, _, _ in keys]
    dates = annual_hours()[:-1]
    sub = [h for h in dates if datetime(2026, 1, 1) <= h < datetime(2026, 11, 1)]
    assert len(sub) == 304 * 24 and len(dates) == 395 * 24
    root = cache / "additional"
    root.mkdir(exist_ok=True, parents=True)
    metadata = {}
    s = np.full((len(dates), len(keys)), np.nan)
    d = np.full_like(s, np.nan)
    proven = n.read(folder / "panels.json")
    for year in (2025, 2026):
        sl = slice(0, 61 * 24) if year == 2025 else slice(-720, None)
        with np.load(cache / f"measurements-{year}.npz") as r:
            if r["sites"].tolist() != expected or r["t"][: len(dates[sl])].tolist() != [
                h.isoformat() + "Z" for h in dates[sl]
            ]:
                raise ValueError("Panel order mismatch")
            for j, k in enumerate(expected):
                vals = np.column_stack([r["speed"][:, j], r["direction"][:, j]]).astype(
                    "<f8"
                )
                if (
                    hashlib.sha256(vals.tobytes()).hexdigest()
                    != proven[f"{year}-{k}"]["data_sha256"]
                ):
                    raise ValueError("Changed winter panel")
            s[sl] = r["speed"][: len(dates[sl])]
            d[sl] = r["direction"][: len(dates[sl])]
    for j, (k, _, name) in enumerate(keys):
        path = root / (k + ".csv")
        if not path.exists():
            for step in (0, 1, 2):
                try:
                    with patch.object(n.acquire, "urlopen", n.curlopen):
                        body, rec = n.acquire.extract(k, name, 2026, "01/01", "31/10")
                    path.write_bytes(body)
                    n.save(path.with_suffix(".json"), rec)
                    break
                except Exception:
                    if step == 2:
                        raise
                    time.sleep(6 * (step + 1))
            time.sleep(1.5)
        rows, check = n.read_export(path, k)
        if (
            check["station_name"] != name
            or check["requested_first_utc"] != "2026-01-01T00:00Z"
            or check["expected_hours"] != len(sub)
        ):
            raise ValueError("Archive interval mismatch")
        for idx, h in enumerate(sub, start=61 * 24):
            v = rows["speed"].get(h)
            if v is None:
                continue
            rec = n.pair(v / 10, rows["bearing"].get(h))
            if not 0 <= rec["speed_m_s"] < 100:
                raise ValueError("Speed outside range")
            s[idx, j], d[idx, j] = rec["speed_m_s"], rec["from_deg"]
        metadata[k] = dict(
            accepted=int(np.isfinite(s[61 * 24 : -720, j]).sum()),
            directions=int(np.isfinite(d[61 * 24 : -720, j]).sum()),
            sha256=hashlib.sha256(
                np.column_stack([s[:, j], d[:, j]]).astype("<f8").tobytes()
            ).hexdigest(),
        )
        print(k, metadata[k]["accepted"], "/", len(sub), flush=True)
    np.savez_compressed(
        root / "annual.npz",
        sites=expected,
        t=[h.isoformat() + "Z" for h in dates],
        speed=s,
        direction=d,
    )
    n.save(
        folder / "annual-inputs.json",
        dict(
            utc=[dates[0].isoformat() + "Z", dates[-1].isoformat() + "Z"],
            new_hours=len(sub),
            digest_variable_order=["speed_m_s", "bearing_deg"],
            stations=metadata,
        ),
    )


def weather(cache, folder):
    from get_icon import index, LOWER, tile
    from concurrent.futures import ThreadPoolExecutor

    hours = annual_hours()
    tasks = [
        (k, i) for i in range(index(hours[0]), index(hours[-1]) + 1) for k in LOWER
    ]

    def get(job):
        k, num = job
        for step in (0, 1, 2):
            try:
                return tile(cache / "ICON", k, num)
            except Exception:
                if step == 2:
                    raise
                time.sleep(4 * (1 + step))

    with ThreadPoolExecutor(max_workers=2) as pool:
        rows = list(pool.map(get, tasks))
    (folder / "annual-weather.json").write_text(
        json.dumps(rows, allow_nan=False, indent=2) + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("project", "cache", "out"):
        p.add_argument(k, type=Path)
    p.add_argument("group", choices=["met", "local"])
    a = p.parse_args()
    a.out.mkdir(exist_ok=True, parents=True)
    if a.group == "met":
        sys.path.insert(0, str(a.project / "Transport/Coastal_December/WRF/scripts"))
        weather(a.cache, a.out)
    else:
        acquire(a.project / "Transport/Coastal_December/WRF", a.cache, a.out)
