"""Sample four complete blocks. See DESIGN.md for the frozen selection."""

import argparse
import json
import shutil
import sys
import time
from datetime import datetime, timedelta
from pathlib import Path
from unittest.mock import patch

HERE = Path(__file__).resolve().parents[1]
COAST = Path("Transport/Coastal_December")
MONTHS = (2, 5, 8, 12)
SITES = ("ME00338", "ME00200", "ME00045")
METHODS = ("P", "S", "H", "L")


def calendar():
    stamps = [
        datetime(2026, m, 5 if m != 12 else 1) + timedelta(hours=h)
        for m in MONTHS
        for h in range(72 if m != 12 else 360)
    ]
    if not len(stamps) == len(set(stamps)) == 576:
        raise ValueError("Block calendar")
    return stamps


def require(test, reason):
    if not test:
        raise ValueError(reason)


def install(project):
    if not __debug__:
        raise RuntimeError("Run with checks enabled")
    weather = project / COAST / "WRF"
    ico = weather / "Verification/ICON"
    sys.path[:0] = [
        str(HERE.parent / "scripts"),
        str(ico / "scripts"),
        str(weather / "Verification/scripts"),
        str(weather / "scripts"),
    ]
    return ico


def where(cache, key, num):
    import get_icon as g

    orig = cache / "ICON" / f"{key}-{num}.npz"
    return (
        orig.parent
        if orig.is_file() and (num in g.DAYS or key == "static")
        else cache / "pressure-panel"
    )


def read(path):
    return json.loads(Path(path).read_bytes())


def encode(record):
    return (
        json.dumps(
            record,
            separators=(",", ":"),
            ensure_ascii=False,
            allow_nan=False,
            sort_keys=True,
        )
        + "\n"
    ).encode()


def save(path, record):
    dest = path.with_suffix(".tmp")
    dest.write_bytes(encode(record))
    dest.replace(path)


def tile(cache, k, num, download):
    import get_icon as g

    folder = where(cache, k, num)
    folder.mkdir(exist_ok=True)
    spec = g.spec

    # Same upstream object, but a larger extraction than the point-only study.
    def whole(key, index):
        return spec(key, index)[0], g.GRID

    with patch.object(g, "spec", whole):
        if download:
            g.tile(folder, k, num)
        return g.read_checked(folder, k, num)


def acquire(cache, data, dates=None):
    import get_icon as g

    epochs = calendar() if dates is None else dates
    chunks = sorted({g.index(t + timedelta(hours=h)) for t in epochs for h in (0, 1)})
    rec = []
    # Intercept the archive bounding box in this process only. Avoid overlapping patches.
    for num, k in [(0, "static")] + [
        (num, k) for num in chunks for k in g.LOWER + g.UPPER
    ]:
        for attempt in range(4):
            try:
                require(
                    shutil.disk_usage(cache).free > 1700 * 1024**2,
                    "insufficient free disk",
                )
                row, arr = tile(cache, k, num, True)
                break
            except Exception:
                if attempt == 3:
                    raise
                time.sleep(2 ** (attempt + 1))
        require(row["crop"] == list(g.GRID), "wrong support")
        print(k, num, row["finite"], row["count"], flush=True)
        rec.append(dict(key=k, chunk=num, **row))
    save(data / "profiles.json", rec)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("cache", type=Path)
    p.add_argument("--data", type=Path, default=HERE / "data")
    a = p.parse_args()
    install(a.project)
    a.data.mkdir(exist_ok=True, parents=True)
    acquire(a.cache, a.data)
