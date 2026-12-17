"""Fetch only the bounded surfaces used for the Bolzano terrain, by explicit opt-in."""

import argparse
import hashlib
import tempfile
from pathlib import Path
from urllib.request import urlopen

from basin import DTM_URL, ensure, sha
from extend import GLO, TERRAIN_URL

TILES = (
    (
        "bolzano-grid.tif",
        DTM_URL,
        "9738b4301225c25c5daffb25ed6f1674fd927661117208aadb5ad6f3ecf4cd14",
    ),
    (
        "bolzano-wide.tif",
        TERRAIN_URL,
        "1d26441e28e8221d2a48cb352b69030b0ea32911b90ddbd1d4fa5bc7055aae1e",
    ),
    (
        "GLO30_N46E011.tif",
        GLO,
        "eaf59e0a1c97c8be53ff38c7ebca4ed1cfd3ba491c4c6dea3302ffe2a5ccb5bb",
    ),
)


def fetch(p, url, expected):
    p.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=p.parent) as tmp:
        target = Path(tmp) / "source.tif"
        digest = hashlib.sha256()
        with urlopen(url, timeout=150) as source, target.open("xb") as dest:
            while chunk := source.read(1 << 20):
                ensure(
                    dest.tell() + len(chunk) <= 120_000_000,
                    "Unexpected response length",
                )
                dest.write(chunk)
                digest.update(chunk)
        ensure(
            digest.hexdigest() == expected,
            "Check source revision before repeating the solver: " + p.name,
        )
        ensure(not p.exists(), "File already present")
        target.replace(p)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--get", action="store_true")
    args = parser.parse_args()
    for name, url, expected in TILES:
        p = args.folder / name
        if not p.exists() and args.get:
            fetch(p, url, expected)
        ensure(sha(p) == expected, "File differs: " + name)
        print(name, expected)


if __name__ == "__main__":
    main()
