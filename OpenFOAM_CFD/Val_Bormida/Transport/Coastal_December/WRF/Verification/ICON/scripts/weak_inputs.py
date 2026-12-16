"""Assemble the extended local archive for the pre-specified weak-flow test."""

from pathlib import Path
from datetime import datetime, timedelta
import argparse
import sys
import time
import json
import hashlib
import shutil
import numpy as np
from unittest.mock import patch
from concurrent.futures import ThreadPoolExecutor

F = [
    "temperature_2m",
    "temperature_925hPa",
    "geopotential_height_925hPa",
    "relative_humidity_2m",
    "pressure_msl",
]


def hours():
    first = datetime(2025, 5, 1)
    end = datetime(2026, 12, 16)
    return [first + i * timedelta(hours=1) for i in range((end - first).days * 24 + 1)]


def met(project, cache, folder):
    sys.path.insert(0, str(project / "Transport/Coastal_December/WRF/scripts"))
    from get_icon import index, LOWER, tile

    dates = hours()
    tasks = [
        (k, i) for i in range(index(dates[0]), index(dates[-1]) + 1) for k in LOWER + F
    ]

    def get(job):
        k, num = job
        for retry in range(24):
            if shutil.disk_usage(cache).free >= 2100 * 1024**2:
                break
            time.sleep(5.0)
        else:
            raise OSError("Resume after checking the data volume")
        for step in range(4):
            try:
                return tile(cache / "ICON", k, num)
            except Exception:
                if step == 3:
                    raise
                time.sleep(4 * (1 + step))

    with ThreadPoolExecutor(max_workers=2) as pool:
        rows = list(pool.map(get, tasks))
    (folder / "thermal-inputs.json").write_text(
        json.dumps(rows, allow_nan=False, indent=2) + "\n"
    )


def readings(project, cache, folder):
    wrf = project / "Transport/Coastal_December/WRF"
    sys.path.insert(0, str(wrf / "Network/scripts"))
    import network as n

    records = n.read(wrf / "Network/data/stations.json")
    keyset = list(n.from_reference(records))
    expected = [k for k, _, _ in keyset]
    dates = hours()[:-1]
    sub = [h for h in dates if h < datetime(2025, 11, 1)]
    root = cache / "additional"
    s = np.full((len(dates), len(expected)), np.nan)
    d = np.full_like(s, np.nan)
    source = n.read(folder / "annual-inputs.json")["stations"]
    winter = n.read(folder / "panels.json")
    with (
        np.load(root / "annual.npz") as a,
        np.load(cache / "measurements-2026.npz") as w,
    ):
        if a["sites"].tolist() != expected or w["sites"].tolist() != expected:
            raise ValueError("Station order")
        stamps = a["t"].tolist() + w["t"].tolist()[720:]
        if stamps != [t.isoformat() + "Z" for t in dates[len(sub) :]]:
            raise ValueError("Noncontiguous hours")
        for j, k in enumerate(expected):
            for r, chk in [
                (a, source[k]["sha256"]),
                (w, winter["2026-" + k]["data_sha256"]),
            ]:
                if (
                    hashlib.sha256(
                        np.c_[r["speed"][:, j], r["direction"][:, j]]
                        .astype("<f8")
                        .tobytes()
                    ).hexdigest()
                    != chk
                ):
                    raise ValueError(f"{k} changed")
        for k, r in [("speed", s), ("direction", d)]:
            r[len(sub) :] = np.vstack([a[k], w[k][720:]])
    metadata = {}
    for j, (k, _, name) in enumerate(keyset):
        path = root / ("2025-" + k + ".csv")
        if not path.exists():
            for step in range(3):
                try:
                    with patch.object(n.acquire, "urlopen", n.curlopen):
                        body, rec = n.acquire.extract(k, name, 2025, "01/05", "31/10")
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
            or check["requested_first_utc"] != "2025-05-01T00:00Z"
            or check["expected_hours"] != len(sub)
        ):
            raise ValueError("Archive interval mismatch")
        for idx, h in enumerate(sub):
            v = rows["speed"].get(h)
            if v is None:
                continue
            rec = n.pair(v / 10, rows["bearing"].get(h))
            if not 0 <= rec["speed_m_s"] < 100:
                raise ValueError("Bad speed")
            s[idx, j], d[idx, j] = rec["speed_m_s"], rec["from_deg"]
        metadata[k] = dict(
            accepted=int(np.isfinite(s[: len(sub), j]).sum()),
            directions=int(np.isfinite(d[: len(sub), j]).sum()),
            sha256=hashlib.sha256(
                np.c_[s[:, j], d[:, j]].astype("<f8").tobytes()
            ).hexdigest(),
        )
        print(k, metadata[k]["accepted"], "/", len(sub), flush=True)
    np.savez_compressed(
        root / "weak.npz",
        sites=expected,
        t=[h.isoformat() + "Z" for h in dates],
        speed=s,
        direction=d,
    )
    n.save(
        folder / "weak-inputs.json",
        dict(
            utc=[dates[0].isoformat() + "Z", dates[-1].isoformat() + "Z"],
            new_hours=len(sub),
            digest_variable_order=["speed_m_s", "bearing_deg"],
            stations=metadata,
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("project", "cache", "out"):
        p.add_argument(k, type=Path)
    p.add_argument("group", choices=["met", "local"])
    a = p.parse_args()
    (met if a.group == "met" else readings)(a.project.resolve(), a.cache, a.out)
