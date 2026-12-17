"""Reproduce the calendar-based additional panel without altering parent records."""

import argparse
import sys
from datetime import datetime, timedelta
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
PARENT = HERE.parent
sys.path.insert(0, str(PARENT / "scripts"))
import panel
import prior


def dates():
    out = [
        datetime(2026, m, 5) + timedelta(hours=h)
        for m in (3, 6, 9, 11)
        for h in range(72)
    ]
    panel.require(
        len(set(out)) == 288 and not set(out) & set(panel.calendar()),
        "New dates overlap",
    )
    return out


def args():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("project", "cache", "stage", "native"):
        p.add_argument(name, type=Path)
    p.add_argument("--data", type=Path, default=HERE / "data")
    return p


if __name__ == "__main__":
    p = args()
    p.add_argument("--get", action="store_true")
    p.add_argument("--fit", action="store_true")
    a = p.parse_args()
    panel.install(a.project)
    a.data.mkdir(exist_ok=True, parents=True)
    a.stage.mkdir(exist_ok=True, parents=True)
    if a.fit:
        prior.derive(a.project, a.cache, a.stage, a.data, dates())
    if a.get:
        panel.acquire(a.cache, a.data, dates())
