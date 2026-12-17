"""Pin atmospheric inputs for 3 to 9 December, one cropped WRF file at a time."""

import argparse
import hashlib
import json
import shutil
import subprocess
import sys
import time
from contextlib import nullcontext
from datetime import datetime, timedelta
from pathlib import Path

import h5py
import numpy as np

HERE = Path(__file__).resolve().parents[1]
COAST = Path("Transport/Coastal_December")
ROOT = HERE.parent / "data"
START = datetime(2026, 12, 3)
COUNT = 144
WEB = "https://data.meteo.uniparthenope.it/files/wrf5/d02/history/"
GRID = [76, 106, 212, 244]


def require(ok, problem):
    if not ok:
        raise ValueError(problem)


def utc(t):
    return t.isoformat() + "Z"


def slots():
    return [START + timedelta(hours=i) for i in range(COUNT)]


def file(t):
    return t.strftime("%d-%H") + ".npz"


def read(p):
    return json.loads(p.read_bytes())


def save(p, item):
    stage = p.with_suffix(".pending")
    stage.write_text(
        json.dumps(
            item,
            ensure_ascii=False,
            allow_nan=False,
            sort_keys=True,
            separators=(",", ":"),
        )
        + "\n"
    )
    stage.replace(p)


def install(project):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    root = project / COAST / "WRF"
    sys.path[:0] = [str(HERE.parent / "scripts"), str(root / "scripts")]
    return root / "data"


def fingerprint(d):
    h = hashlib.sha256()
    for k in sorted(d.files):
        if d[k].dtype.kind == "f":
            a = d[k].astype("<f8")
            require(np.isfinite(a).all(), "Non-finite array")
            h.update(k.encode() + b" " + a.tobytes())
    return h.hexdigest()


def acquire(t, project, cache, station, baseline):
    import aloft
    import profiles
    from hourly import RemoteNC

    root = install(project)
    path = cache / "wrf-profiles" / file(t)
    upper = cache / "wrf-aloft" / file(t)
    receipt = cache / "wrf-receipts" / (file(t)[:-4] + ".json")
    url = WEB + t.strftime("%Y/%m/%d/wrf5_d02_%Y%m%dZ%H00.nc")
    if baseline:
        require(
            baseline["url"] == url and baseline["utc"] == utc(t),
            "Wrong public WRF source",
        )
    if not path.exists() or not upper.exists():
        require(
            shutil.disk_usage(cache).free > 4096 * 1024**2, "Stop before disk pressure"
        )
        # A single pinned object is shared by the low and high crops. Cache
        # only repeated byte ranges for this hour and release them at close.
        with profiles.ranges(url, RemoteNC) as remote:
            blocks = {}
            original = remote.readinto

            def reuse(buf):
                begin = remote.position
                key = (begin, len(buf))
                if key in blocks:
                    b = blocks[key]
                    buf[: len(b)] = b
                    remote.position += len(b)
                    return len(b)
                n = original(buf)
                if len(buf) >= 262144:
                    blocks[key] = bytes(buf[:n])
                return n

            remote.readinto = reuse

            def reopen(address, _):
                require(remote.url == address, "URL mismatch")
                remote.seek(0)
                return nullcontext(remote)

            row = dict(
                utc=utc(t), etag=remote.etag, url=url, bytes=remote.size, file=file(t)
            )
            with h5py.File(remote) as src:
                require(
                    src["Times"][0].tobytes().decode()
                    == t.strftime("%Y-%m-%d_%H:00:00"),
                    "WRF time",
                )
                row["init"] = src.attrs["SIMULATION_START_DATE"].decode()
                require(
                    datetime.strptime(row["init"], "%Y-%m-%d_%H:%M:%S") <= t,
                    "Lead time",
                )
                i0, i1, j0, j1 = GRID

                def crop(name):
                    return src[name][0, j0:j1, i0:i1].astype(float)

                u, v, c, s = map(crop, ("U10", "V10", "COSALPHA", "SINALPHA"))
                check = np.stack([u * c - v * s, u * s + v * c])
                if station is not None:
                    np.testing.assert_allclose(check, station, atol=2.0e-6, rtol=1.0e-7)
            if baseline:
                require(
                    all(row[k] == baseline[k] for k in ("etag", "bytes", "init")),
                    "Earlier archive changed",
                )
            if not path.exists():
                profiles.collect(row, check, root, path, opener=reopen)
            with np.load(path) as a:
                require(
                    str(a["etag"]) == remote.etag and str(a["utc"]) == utc(t),
                    "Mismatched surface file",
                )
                row["arrays_sha256"] = fingerprint(a)
            if not upper.exists():
                aloft.collect(row, path, upper, GRID, opener=reopen)
            save(receipt, row)
            blocks.clear()
            remote.block.cache_clear()
            remote.readinto = original
    if receipt.exists():
        row = read(receipt)
    else:
        require(
            baseline is not None and "arrays_sha256" in baseline,
            "Missing ingestion record",
        )
        row = baseline
    with np.load(path) as a:
        require(
            row["utc"] == str(a["utc"]) == utc(t)
            and row["url"] == str(a["source"]) == url,
            "Input date",
        )
        require(
            str(a["etag"]) == row["etag"] and fingerprint(a) == row["arrays_sha256"],
            "Corrupt surface",
        )
        if station is not None:
            np.testing.assert_allclose(
                [a["u10"], a["v10"]], station, atol=2.0e-6, rtol=1.0e-7
            )
    if baseline:
        require(
            all(row[k] == baseline[k] for k in ("etag", "bytes", "init")),
            "Weather snapshot changed",
        )
    result = aloft.verify(row, upper)
    require(result["pbl"] == 1, "PBL parametrisation changed")
    return dict(low=row, upper=result)


def inputs(a):
    root = install(a.project)
    old = {r["utc"]: r for r in read(root / "hourly-input.json")}
    with np.load(root / "surface-series.npz") as x:
        winds = dict(zip(x["utc"], x["wind"], strict=True))
    previous = read(ROOT / "profiles.json")
    require(previous["crop_native_ij_exclusive"] == GRID, "Different native grid")
    inherited = {r["utc"]: r for r in previous["hours"]}
    prior_aloft = {r["utc"]: r for r in read(ROOT / "aloft.json")["hours"]}
    for folder in ("wrf-profiles", "wrf-aloft", "wrf-receipts"):
        (a.cache / folder).mkdir(exist_ok=True, parents=True)
    windows = slots() + [START + timedelta(hours=COUNT)]
    out = []
    for i, t in enumerate(windows[: a.limit]):
        stamp = utc(t)
        baseline = inherited.get(stamp, old.get(stamp))
        pending = not (a.cache / "wrf-aloft" / file(t)).is_file()
        if pending and a.offline:
            raise FileNotFoundError(stamp)
        for retry in range(3):
            try:
                pair = acquire(t, a.project, a.cache, winds.get(stamp), baseline)
                break
            except (subprocess.CalledProcessError, OSError) as exc:
                if retry == 2:
                    raise
                print(stamp, str(exc)[:143], flush=True)
                time.sleep(2 ** (retry + 1))
        if stamp in inherited:
            require(
                pair["low"] == inherited[stamp] and pair["upper"] == prior_aloft[stamp],
                "Mismatch on common hours",
            )
        out.append(pair)
        print(i, stamp, pair["upper"]["nlev"], pair["low"]["init"], flush=True)
        if pending:
            time.sleep(1)
    if a.limit:
        return
    require(
        len(out) == 145 and sum(v["low"]["utc"] in inherited for v in out) == 26,
        "Missing edges",
    )
    record = dict(
        provider=previous["provider"], crop_native_ij_exclusive=GRID, hours=out
    )
    path = HERE / "data" / "atmosphere.json"
    if a.write:
        save(path, record)
    require(record == read(path), "Shifted or changed meteorology")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("cache", type=Path)
    p.add_argument("--limit", type=int)
    p.add_argument("--write", action="store_true")
    p.add_argument("--offline", action="store_true")
    inputs(p.parse_args())
