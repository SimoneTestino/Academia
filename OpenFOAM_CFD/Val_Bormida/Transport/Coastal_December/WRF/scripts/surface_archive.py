"""Rebuild the four-day regional surface archive without retaining full WRF files."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timedelta, timezone
import json
from pathlib import Path

import h5py
import numpy as np

from hourly import CRS, RemoteNC


def extract_hour(task):
    row, folder, cache = task
    valid = datetime.fromisoformat(row["utc"])
    destination = cache / f"{valid:%Y%m%d%H}.npz"
    if destination.exists():
        with np.load(destination) as d:
            if str(d["etag"]) == row["etag"]:
                return destination
    source = json.loads((folder / "source-5.json").read_text())
    i0, i1, j0, j1 = source["crop_native_ij_exclusive"]
    remote = RemoteNC(row["url"])
    try:
        if remote.etag != row["etag"] or remote.size != row["bytes"]:
            raise ValueError(f"{valid}: WRF object changed")
        with h5py.File(remote) as f, np.load(folder / "native-5.npz") as grid:
            if f["Times"][0].tobytes().decode() != valid.strftime("%Y-%m-%d_%H:00:00"):
                raise ValueError("Unexpected WRF time")

            def plane(name):
                return f[name][0, j0:j1, i0:i1].astype(float)

            x, y = CRS.transform(plane("XLONG"), plane("XLAT"))
            np.testing.assert_allclose(x, grid["x_m"], atol=0.2, rtol=0)
            np.testing.assert_allclose(y, grid["y_m"], atol=0.2, rtol=0)
            u, v = plane("U10"), plane("V10")
            c, s = plane("COSALPHA"), plane("SINALPHA")
            wind = np.stack((u * c - v * s, v * c + u * s))
            if not np.isfinite(wind).all():
                raise ValueError("Missing or invalid surface field")
        temporary = destination.with_suffix(".tmp.npz")
        np.savez_compressed(
            temporary, wind=wind.astype("f4"), etag=row["etag"], utc=row["utc"]
        )
        temporary.replace(destination)
        return destination
    finally:
        remote.block.cache_clear()


def assemble(folder, cache, workers):
    rows = json.loads((folder / "hourly-input.json").read_bytes())
    start = datetime(2026, 12, 5, tzinfo=timezone.utc)
    if [datetime.fromisoformat(r["utc"]) for r in rows] != [
        start + timedelta(hours=i) for i in range(97)
    ]:
        raise ValueError("Unexpected WRF endpoints")
    cache.mkdir(parents=True, exist_ok=True)
    frames = []
    with ProcessPoolExecutor(workers) as pool:
        for i, file in enumerate(
            pool.map(extract_hour, [(r, folder, cache) for r in rows])
        ):
            with np.load(file) as record:
                if str(record["utc"]) != rows[i]["utc"]:
                    raise ValueError("Unexpected cached time")
                frames.append(record["wind"])
            if i % 12 == 0:
                print(i + 1, "of", len(rows), flush=True)
    for day, index in ((5, 8), (8, 83)):
        with np.load(folder / f"native-{day}.npz") as original:
            np.testing.assert_allclose(
                frames[index], [original["u10"], original["v10"]], atol=2e-6, rtol=1e-7
            )
    out = folder / "surface-series.npz"
    np.savez_compressed(
        out.with_suffix(".tmp.npz"), wind=frames, utc=[r["utc"] for r in rows]
    )
    out.with_suffix(".tmp.npz").replace(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    assemble(args.data, args.cache, args.workers)
