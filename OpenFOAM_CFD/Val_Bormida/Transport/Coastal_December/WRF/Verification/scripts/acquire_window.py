"""Reproduce the additional OMIRL hours and WRF surface windows from public providers."""

import argparse
from datetime import datetime, timedelta
import hashlib
import json
from pathlib import Path
import sys
import time
from unittest.mock import patch

import h5py
import numpy as np

START = datetime(2026, 12, 9)
PERIODS = 120
OPAS = "https://opas.isprambiente.it/ws/val/SV-MAZZUCCA-MONTENOTTE.json"


def times(n=PERIODS):
    return [START + timedelta(hours=i) for i in range(n)]


def acquire_stations(wrf, cache, out):
    import network as station

    sites = station.read(wrf / "Network/data/stations.json")
    data = {}
    folder = cache / "omirl"
    folder.mkdir(exist_ok=True, parents=True)
    for code, metadata, name in station.from_reference(sites):
        csv = folder / (code + ".csv")
        if not csv.exists():
            with patch.object(station.acquire, "urlopen", station.curlopen):
                raw, hist = station.acquire.extract(code, name, 2026, "09/12", "13/12")
            station.save(csv.with_suffix(".json"), hist)
            csv.write_bytes(raw)
            time.sleep(0.5)
        values, qa = station.read_export(csv, code)
        qa.pop("provider_request")
        if (
            qa["station_name"] != name
            or qa["requested_first_utc"] != "2026-12-09T00:00Z"
            or qa["expected_hours"] != PERIODS
        ):
            raise ValueError(f"{code}: time or site changed")
        rows = {}
        for step in times():
            s = values["speed"].get(step)
            rows[step.isoformat() + "Z"] = station.pair(
                None if s is None else s / 10, values["bearing"].get(step)
            )
        data[code] = {"hours": rows, "qa": qa}
        print(code, qa["absent_speed_rows"], flush=True)
    station.save(
        out / "omirl.json",
        dict(
            stations=data,
            site_reference="Network/data/stations.json",
            interval="2026-12-09/13 UTC starts",
        ),
    )


def acquire_valley(cache, out):
    import network as station

    path = cache / "mazzucca-opas.json"
    if not path.exists():
        path.write_bytes(station.curlopen(OPAS).read())
    rows, seen = {}, set()
    start = datetime(2026, 12, 5) - timedelta(hours=1)
    end = START + timedelta(hours=PERIODS)
    for r in station.read(path):
        if r["NOME_STAZIONE"] != "SV-MAZZUCCA-MONTENOTTE":
            raise ValueError("Unexpected OPAS station")
        t = datetime.strptime(r["STR_DATA_OSSERVAZIONE"], "%d-%m-%Y %H") - timedelta(
            hours=1
        )
        if not start <= t <= end:
            continue
        if t in seen:
            raise ValueError("Duplicate OPAS timestamp")
        seen.add(t)
        if (
            r["VALIDAZIONE"] != "OPERATORE_PRIMO_LIVELLO"
            or r["VEL. VENTO"] is None
            or r["DIR. VENTO"] is None
        ):
            continue
        s, d = float(r["VEL. VENTO"]), float(r["DIR. VENTO"])
        if not (0 <= s < 100 and 0 <= d <= 360):
            raise ValueError("Invalid OPAS sample")
        rows[t.isoformat() + "Z"] = station.pair(s, d)
    if len(seen) != 218:
        raise ValueError(
            "The live OPAS rolling window no longer covers the study interval. Use frozen data."
        )
    station.save(
        out / "valley.json",
        dict(
            source=OPAS,
            sha256=station.digest(path),
            timezone_assumed="CET start",
            hours=rows,
        ),
    )


def download_step(step, cache, wrf):
    from hourly import RemoteNC, CRS

    stamp = step.isoformat() + "Z"
    path = cache / f"{step:%Y%m%d%H}.npz"
    url = f"https://data.meteo.uniparthenope.it/files/wrf5/d02/history/{step:%Y/%m/%d}/wrf5_d02_{step:%Y%m%dZ%H}00.nc"
    if not path.exists():
        i0, i1, j0, j1 = json.loads((wrf / "data/source-5.json").read_text())[
            "crop_native_ij_exclusive"
        ]
        with (
            RemoteNC(url) as remote,
            h5py.File(remote) as f,
            np.load(wrf / "data/native-5.npz") as grid,
        ):
            if f["Times"][0].tobytes().decode() != step.strftime("%Y-%m-%d_%H:00:00"):
                raise ValueError("Unexpected WRF timestamp")

            def crop(k):
                return f[k][0, j0:j1, i0:i1].astype(float)

            x, y = CRS.transform(crop("XLONG"), crop("XLAT"))
            for k, v in (("x_m", x), ("y_m", y)):
                np.testing.assert_allclose(grid[k], v, atol=0.2, rtol=0)
            u, v, c, s = (crop(k) for k in ("U10", "V10", "COSALPHA", "SINALPHA"))
            np.testing.assert_allclose(c * c + s * s, 1, atol=3e-7)
            w = np.array([u * c - v * s, v * c + u * s], dtype="<f4")
            init = f.attrs["SIMULATION_START_DATE"].decode()
            if (
                not np.isfinite(w).all()
                or datetime.strptime(init, "%Y-%m-%d_%H:%M:%S") > step
            ):
                raise ValueError("Invalid WRF forecast")
            record = dict(
                utc=stamp,
                etag=remote.etag,
                url=url,
                bytes=remote.size,
                init=init,
                wind_sha256=hashlib.sha256(w.tobytes()).hexdigest(),
            )
            temp = path.with_suffix(".tmp.npz")
            np.savez_compressed(temp, receipt=json.dumps(record), wind=w)
            temp.replace(path)
    with np.load(path) as a:
        r = json.loads(str(a["receipt"]))
        if (
            r["url"] != url
            or r["utc"] != stamp
            or r["wind_sha256"] != hashlib.sha256(a["wind"].tobytes()).hexdigest()
        ):
            raise ValueError("Inconsistent cached hour")
        return r, a["wind"]


def acquire_wrf(wrf, cache, out, workers):
    from concurrent.futures import ThreadPoolExecutor
    import hourly

    _ = hourly.RemoteNC
    folder = cache / "wrf"
    folder.mkdir(exist_ok=True, parents=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        results = []
        for n, item in enumerate(
            pool.map(lambda t: download_step(t, folder, wrf), times(PERIODS + 1))
        ):
            results.append(item)
            if n % 6 == 0:
                print(item[0]["utc"], flush=True)
    with np.load(wrf / "data/surface-series.npz") as prev:
        np.testing.assert_array_equal(results[0][1], prev["wind"][-1])
    np.savez_compressed(
        out / "surface.npz",
        wind=[r[1] for r in results],
        utc=[r[0]["utc"] for r in results],
    )
    (out / "wrf.json").write_text(json.dumps([r[0] for r in results], indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("cache", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--provider", choices=["omirl", "opas", "wrf", "all"], default="all")
    p.add_argument("--workers", type=int, choices=[1, 2, 3], default=2)
    a = p.parse_args()
    ref = a.project.resolve() / "Transport/Coastal_December/WRF"
    sys.path[:0] = [str(ref / "Network/scripts"), str(ref / "scripts")]
    a.output.mkdir(exist_ok=True, parents=True)
    a.cache.mkdir(exist_ok=True, parents=True)
    if a.provider in ("opas", "all"):
        acquire_valley(a.cache, a.output)
    if a.provider in ("omirl", "all"):
        acquire_stations(ref, a.cache, a.output)
    if a.provider in ("wrf", "all"):
        acquire_wrf(ref, a.cache, a.output, a.workers)
