"""Fetch only the ICON-2I study area from Open-Meteo's public S3 archive.

Derived crops in cache are disposable. Record the original ETag and a SHA-256
of the ordered, decoded study values, independent of the compression wrapper.
"""

import argparse
from datetime import datetime
import hashlib
import json
from pathlib import Path
import sys
import threading
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from omfiles import OmFileReader
from panels import YEARS, times

ROOT = "https://openmeteo.s3.amazonaws.com/data/italia_meteo_arpae_icon_2i/"
LON = 3.0 + np.arange(761) * 0.025
LAT = 33.7 + np.arange(761) * 0.02
START = datetime(1970, 1, 1)
DAYS = (5198, 5199, 5200)
GRID = (176, 245, 502, 572)
STATIONS = (193, 242, 512, 543)
UPPER = [
    k + f"_{z}hPa"
    for z in [1000, 925, 850, 700, 500]
    for k in ["wind_speed", "wind_direction", "geopotential_height"]
]
LOWER = ["wind_speed_10m", "wind_direction_10m"]


def index(t):
    return int((t - START).total_seconds() // (96 * 3600))


def digest(arr):
    return hashlib.sha256(arr.astype("<f4").tobytes()).hexdigest()


class Range:
    """Small fsspec-compatible read adapter. Byte ranges use a pinned HTTP ETag."""

    def __init__(self, url):
        from hourly import RemoteNC

        self.r = RemoteNC(url)
        self.lock = threading.Lock()

    def size(self, path):
        return self.r.size

    def cat_file(self, path, start=None, end=None):
        with self.lock:
            self.r.seek(start or 0)
            return self.r.read((end or self.r.size) - (start or 0))


def spec(key, num):
    static = key == "static"
    path = "static/HSURF" if static else f"{key}/chunk_{num}"
    return ROOT + path + ".om", GRID if static or num in DAYS else STATIONS


def read_checked(cache, k, j):
    url, region = spec(k, j)
    path = cache / f"{k}-{j}.npz"
    with np.load(path) as a:
        r = json.loads(str(a["metadata"]))
        x = a["field"]
    if r["url"] != url or tuple(r["crop"]) != region or r["digest"] != digest(x):
        raise ValueError(f"{path.name} changed")
    return r, x


def tile(cache, k, j):
    path = cache / f"{k}-{j}.npz"
    if not path.exists():
        url, region = spec(k, j)
        i0, i1, j0, j1 = region
        b = Range(url)
        with OmFileReader.from_fsspec(b, url) as v:
            if tuple(v.shape) != ((761, 761) if k == "static" else (761, 761, 96)):
                raise ValueError(f"Unknown grid {v.shape}")
            x = v[j0:j1, i0:i1] if k == "static" else v[j0:j1, i0:i1, :]
            meta = dict(
                url=url,
                etag=b.r.etag,
                bytes=b.r.size,
                shape=list(v.shape),
                scale=v.scale_factor,
                crop=region,
                digest=digest(x),
                finite=int(np.isfinite(x).sum()),
                count=x.size,
            )
        if k.startswith("wind"):
            # The OM pressure-level angular quantiser is not an integer divisor of 360.
            # Its closest representable north may lie slightly above a full revolution.
            if not np.isfinite(meta["scale"]) or meta["scale"] <= 0:
                raise ValueError("Invalid archive quantisation scale")
            top = 360 + 0.5 / meta["scale"] + 1e-4 if "direction" in k else 140
            if np.nanmin(x) < 0 or np.nanmax(x) > top:
                raise ValueError(
                    f"{k} range {x.min()}–{x.max()} with scale {meta['scale']}"
                )
            meta["maximum"] = float(np.nanmax(x))
            meta["above_360"] = int((x > 360).sum())
        tmp = path.with_suffix(".tmp.npz")
        np.savez_compressed(tmp, field=x, metadata=json.dumps(meta))
        tmp.replace(path)
        print(path.name, meta["finite"], meta["count"], flush=True)
    return read_checked(cache, k, j)[0]


def get(cache, group, out, n):
    cache.mkdir(exist_ok=True, parents=True)
    out.mkdir(exist_ok=True, parents=True)
    tasks = [("static", 0)]
    if group == "stations":
        for yr in YEARS:
            seq = times(yr)
            for j in range(index(seq[0]), index(seq[-1]) + 1):
                tasks.extend((key, j) for key in LOWER)
    else:
        tasks.extend((key, j) for j in DAYS[:1] for key in UPPER)
        # Both selected twelve-hour intervals (5 and 8 Dec) fit into chunk 5198.
    tasks.sort(key=lambda kj: 0 if kj[0] == "static" or kj[1] in DAYS else 1)
    with ThreadPoolExecutor(max_workers=n) as pool:
        report = list(pool.map(lambda kj: tile(cache, *kj), tasks))
    (out / f"{group}-inputs.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("project", "cache", "out"):
        p.add_argument(key, type=Path)
    p.add_argument("group", choices=["stations", "pressure"])
    p.add_argument("--workers", type=int, choices=[1, 2], default=2)
    a = p.parse_args()
    sys.path.insert(
        0, str(a.project.resolve() / "Transport/Coastal_December/WRF/scripts")
    )
    get(a.cache / "ICON", a.group, a.out, a.workers)
