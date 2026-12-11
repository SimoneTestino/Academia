"""Reconstruct hourly diagnostics from WRF 10-m winds and timed OMIRL reports."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta
from functools import lru_cache
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess
import sys

import h5py
import numpy as np
from scipy.spatial import Delaunay
from extract import CRS

SITES = {
    "Dego": (8.33939, 44.45176, "ME00338"),
    "Cadibona": (8.38289, 44.33297, "ME00200"),
    "Savona": (8.48305, 44.30620, "ME00045"),
}


class RemoteNC(io.RawIOBase):
    """Seekable read-only HTTP range access for HDF5, pinned to one ETag."""

    def __init__(self, url):
        self.url = url
        self.position = 0
        head = subprocess.check_output(
            ["curl", "-fsSI", "--retry", "2", "--max-time", "20", url]
        ).decode()
        self.size = int(re.findall(r"(?im)^content-length:\s*(\d+)", head)[-1])
        self.etag = re.findall(r'(?im)^etag:\s*("[^"]+")', head)[-1]
        self.block = lru_cache(maxsize=32)(self.read_block)

    def read_block(self, key):
        start = key * 262144
        end = min(start + 262144, self.size) - 1
        data = subprocess.check_output(
            [
                "curl",
                "-fsS",
                "--retry",
                "2",
                "--max-time",
                "25",
                "--range",
                f"{start}-{end}",
                "-H",
                "If-Match: " + self.etag,
                self.url,
            ]
        )
        if len(data) != end - start + 1:
            raise OSError("Unexpected HTTP range length")
        return data

    def seek(self, offset, whence=0):
        self.position = (0, self.position, self.size)[whence] + offset
        return self.position

    def tell(self):
        return self.position

    def readinto(self, buf):
        n = min(len(buf), self.size - self.position)
        done = 0
        while done < n:
            block, offset = divmod(self.position + done, 262144)
            fragment = self.block(block)[offset : offset + n - done]
            buf[done : done + len(fragment)] = fragment
            done += len(fragment)
        self.position += n
        return done


def geometry(path, receipt):
    with np.load(path) as a:
        x, y = a["x_m"], a["y_m"]
    points = np.column_stack((x.ravel(), y.ravel()))
    tri = Delaunay(points)
    g = {}
    i0, _, j0, _ = json.loads(receipt.read_text())["crop_native_ij_exclusive"]
    for name, (lon, lat, _) in SITES.items():
        xy = np.array(CRS.transform(lon, lat))
        cell = tri.find_simplex(xy)
        assert cell >= 0
        transform = tri.transform[cell]
        weights = transform[:2] @ (xy - transform[2])
        weights = np.r_[weights, 1 - weights.sum()]
        j, i = np.unravel_index(tri.simplices[cell], x.shape)
        g[name] = (j + j0, i + i0, weights, points[tri.simplices[cell]])
    return g


def get_hour(args):
    t, geo = args
    url = f"https://data.meteo.uniparthenope.it/files/wrf5/d02/history/{t:%Y/%m/%d}/wrf5_d02_{t:%Y%m%dZ%H}00.nc"
    remote = RemoteNC(url)
    try:
        with h5py.File(remote) as f:
            stamp = f["Times"][0].tobytes().decode()
            if stamp != t.strftime("%Y-%m-%d_%H:00:00"):
                raise ValueError(stamp)
            pts = {}
            # A single small rectangle covers all station vertices and verifies the grid at each time.
            j0 = min(v[0].min() for v in geo.values())
            i0 = min(v[1].min() for v in geo.values())
            js = slice(j0, max(v[0].max() for v in geo.values()) + 1)
            ix = slice(i0, max(v[1].max() for v in geo.values()) + 1)
            lat, lon, u, v, c, s = (
                f[k][0, js, ix].astype(float)
                for k in ("XLAT", "XLONG", "U10", "V10", "COSALPHA", "SINALPHA")
            )
            ex, ny = CRS.transform(lon, lat)
            for name, (j, i, weights, pos) in geo.items():
                jy, jx = j - j0, i - i0
                np.testing.assert_allclose(
                    np.column_stack((ex[jy, jx], ny[jy, jx])), pos, atol=0.2, rtol=0
                )
                pts[name] = [
                    float(weights @ (u * c - v * s)[jy, jx]),
                    float(weights @ (v * c + u * s)[jy, jx]),
                ]
            return {
                "utc": t.isoformat() + "Z",
                "etag": remote.etag,
                "url": url,
                "bytes": remote.size,
                "init": f.attrs["SIMULATION_START_DATE"].decode(),
                "wind_en_m_s": pts,
            }
    finally:
        remote.block.cache_clear()


def assess(rows, folder, archive, parser_folder):
    sys.path.insert(0, str(parser_folder))
    from raw_audit import read_export

    out = {}
    for name, (_, _, code) in SITES.items():
        f = (
            next(folder.glob(code + "*.csv"))
            if name == "Savona"
            else archive / (code + ".csv")
        )
        obs, _ = read_export(f, code)
        cases = []
        for a, b in zip(rows, rows[1:]):
            t = datetime.fromisoformat(a["utc"].removesuffix("Z"))
            if t not in obs["speed"]:
                continue
            u, v = np.array([a["wind_en_m_s"][name], b["wind_en_m_s"][name]]).T
            speed = np.hypot(u, v).mean()
            observed = obs["speed"][t] / 10
            bearing = float(np.degrees(np.arctan2(-u.mean(), -v.mean())) % 360)
            angle = obs["bearing"].get(t)
            diff = (
                None
                if angle is None
                or not 0 < angle <= 360
                or min(observed, np.hypot(u.mean(), v.mean())) < 0.5
                else abs((bearing - angle + 180) % 360 - 180)
            )
            cases.append(
                dict(
                    start_utc=a["utc"],
                    obs_m_s=observed,
                    wrf_m_s=speed,
                    obs_from_deg=angle,
                    wrf_from_deg=bearing,
                    direction_error_deg=diff,
                    different_runs=a["init"] != b["init"],
                )
            )
        out[name] = scores(cases)
        single_run = [c for c in cases if not c["different_runs"]]
        out[name].update(
            within_cycle=scores(single_run),
            measurement_sha256=hashlib.sha256(f.read_bytes()).hexdigest(),
            cases=cases,
        )
    return out


def scores(cases):
    ref = np.array([c["obs_m_s"] for c in cases])
    pred = np.array([c["wrf_m_s"] for c in cases])
    delta = pred - ref
    dirs = [
        c["direction_error_deg"] for c in cases if c["direction_error_deg"] is not None
    ]
    return dict(
        hours=len(cases),
        bias_m_s=float(delta.mean()),
        mae_m_s=float(abs(delta).mean()),
        nmae=float(abs(delta).sum() / ref.sum()),
        direction_hours=len(dirs),
        mean_direction_error_deg=float(np.mean(dirs)),
        observed_mean_m_s=float(ref.mean()),
        forecast_mean_m_s=float(pred.mean()),
        calm_hits=int(((ref < 0.5) & (pred < 0.5)).sum()),
        calm_false=int(((ref >= 0.5) & (pred < 0.5)).sum()),
        observed_calms=int((ref < 0.5).sum()),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("coastal", type=Path)
    p.add_argument("network", type=Path)
    p.add_argument("parser", type=Path)
    p.add_argument("--workers", type=int, default=3)
    a = p.parse_args()
    geo = geometry(a.output / "native-5.npz", a.output / "source-5.json")
    start = datetime(2026, 12, 5)
    times = [start + timedelta(hours=i) for i in range(97)]
    cache = a.output / "hourly-input.json"
    bytime = (
        {r["utc"]: r for r in json.loads(cache.read_text())} if cache.exists() else {}
    )
    missing = [t for t in times if t.isoformat() + "Z" not in bytime]
    with ThreadPoolExecutor(a.workers) as pool:
        for record in pool.map(get_hour, [(t, geo) for t in missing]):
            bytime[record["utc"]] = record
            cache.with_suffix(".tmp").write_text(
                json.dumps([bytime[k] for k in sorted(bytime)], separators=(",", ":"))
                + "\n"
            )
            cache.with_suffix(".tmp").replace(cache)
    rows = [bytime[t.isoformat() + "Z"] for t in times]
    report = assess(rows, a.coastal, a.network, a.parser)
    (a.output / "hourly-check.json").write_text(json.dumps(report, indent=2) + "\n")
    compact = {
        name: {k: n for k, n in v.items() if k != "cases"} for name, v in report.items()
    }
    (a.output / "station-scores.json").write_text(json.dumps(compact, indent=2) + "\n")
    for name, v in compact.items():
        print(name, v)
