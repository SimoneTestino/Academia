"""Audit summer maxima against independently archived hourly means."""

import argparse
import sys
import time
from datetime import datetime
from pathlib import Path
from unittest.mock import patch
from urllib.parse import urlparse

import numpy as np
from records import BEGIN, HERE, HOUR, WRF, compare, read, require

MONTHS = (6, 7, 8)
YEARS = (2023, 2024, 2025)
SLOTS = 92 * 24


def read_one(archive, network, station, name, year, directory, get):
    path = directory / f"{station}_{year}_06-08.csv"
    if not path.exists() and get:

        def retrieve(url, **kwargs):
            require(
                urlparse(url).hostname == "ambientepub.regione.liguria.it",
                "Distribution host",
            )
            return network.curlopen(url, **kwargs)

        for retry in range(3):
            try:
                with (
                    patch.object(network.acquire, "STATIONS", {station: name}),
                    patch.object(archive, "YEARS", [year]),
                    patch.object(network.acquire, "urlopen", network.curlopen),
                    patch.object(archive, "urlopen", retrieve),
                ):
                    archive.capture(directory)
                break
            except Exception:
                if retry == 2:
                    raise
                time.sleep(8 + retry * 6)
        time.sleep(2)
    require(read(path.with_suffix(".json"))["name"] == name, "Wrong site header")
    body, doc = archive.parse(path, station, year)
    x = np.full((SLOTS, 2), -99, dtype=np.int16)
    for i, channel in enumerate(["mean", "maximum"]):
        for t, v in body[channel].items():
            require(v * 10 == int(v * 10) and 0 <= v <= 100, "Unexpected wind value")
            x[(t - datetime(year, 6, 1)) // HOUR, i] = int(v * 10)
    return x, doc


def observe(a):
    sys.path.insert(0, str(a.project / WRF))
    # The network module registers the canonical raw_audit and maxima directory.
    from importlib import import_module

    import network

    maxima = import_module("maxima")
    require(Path(maxima.__file__).parent == network.AUDIT, "Maximum-speed parser")

    sources = read(HERE / "data/receipts.json")
    eligible = read(HERE / "data/change.json")["comparison"]["all"]["eligible"]
    meta = {}
    for station in eligible:
        directory = a.old if station in ("ME00200", "ME00338") else a.more
        name = sources[station]["name"]
        matrices = []
        with np.load(a.work / (station + ".npz"), allow_pickle=False) as z:
            checked = z["speed"]
        meta[station] = {}
        for year in YEARS:
            x, doc = read_one(maxima, network, station, name, year, directory, a.get)
            s = (datetime(year, 6, 1) - BEGIN) // HOUR
            other = checked[s : s + SLOTS]
            ok = (x[:, 0] >= 0) & (other >= 0)
            valid = (x >= 0).all(axis=1)
            doc.update(
                checked=int(ok.sum()),
                disagreement=int((ok & (other != x[:, 0])).sum()),
                absent_mean_here=int(((x[:, 0] < 0) & (other >= 0)).sum()),
                absent_mean_in_annual=int(((x[:, 0] >= 0) & (other < 0)).sum()),
                mean_above_maximum=int((valid & (x[:, 0] > x[:, 1])).sum()),
                valid=int(valid.sum()),
            )
            meta[station][str(year)] = doc
            matrices.append(x)
            print(
                station,
                year,
                doc["valid"],
                doc["disagreement"],
                doc["mean_above_maximum"],
                flush=True,
            )
        np.savez_compressed(
            a.work / (station + "-summer.npz"), observed=np.stack(matrices)
        )
    compare(meta, "maxima", a.write)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("project", "old", "more", "work"):
        p.add_argument(name, type=Path)
    p.add_argument("--get", action="store_true")
    p.add_argument("--write", action="store_true")
    observe(p.parse_args())
