"""Extract only simultaneous OPAS measurements for two non-overlapping intervals."""

import argparse
from datetime import datetime, timedelta
from pathlib import Path
import math
import hashlib
import json
from collections import Counter

DATA = Path(__file__).resolve().parents[1] / "data"
NAMES = {
    "1043": "SV-MAZZUCCA-MONTENOTTE",
    "1044": "SV-BRAGNO-MONTENOTTE",
    "1187": "SV-CAIRO-SANGUINETTI",
}
AIR = ("NO2", "BENZENE")
WIND = ("VEL. VENTO", "DIR. VENTO")
HELD = ("01-11-2026 00", "15-11-2026 00")
KEY = "STR_DATA_OSSERVAZIONE"


def read(path, station, idx):
    bits = path.read_bytes()
    rows = json.loads(bits)
    if len(rows) != 720 or rows[0][KEY] != HELD[idx]:
        raise ValueError(f"{path}: wrong export period")
    found = {}
    for i, r in enumerate(rows):
        if r["NOME_STAZIONE"] != NAMES[station]:
            raise ValueError("Station changed")
        t = datetime.strptime(r[KEY], "%d-%m-%Y %H")
        if t != datetime.strptime(HELD[idx], "%d-%m-%Y %H") + timedelta(hours=i):
            raise ValueError(f"{path}: missing or repeated timestamp")
        values = {}
        if station != "1043" and any(r[q] is not None for q in WIND):
            raise ValueError("Review additional anemometer")
        for q in AIR + (WIND if station == "1043" else ()):
            val = None if r[q] is None else float(r[q])
            if val is not None and not math.isfinite(val):
                raise ValueError("Nonfinite value in provider file")
            values[q] = val
        found[t] = values
    info = dict(
        sha256=hashlib.sha256(bits).hexdigest(),
        feed="https://opas.isprambiente.it/ws/val/" + NAMES[station] + ".json",
        station=station,
        from_label=rows[0][KEY],
        through_label=rows[-1][KEY],
        status=dict(Counter(r["VALIDAZIONE"] for r in rows)),
    )
    return found, info


def join(first, later):
    source = {}
    joined = {}
    stamps = None
    for station, name in NAMES.items():
        a, qa = read(first / (station + ".json"), station, 0)
        b, qb = read(
            later / ("mazzucca-opas.json" if station == "1043" else name + ".json"),
            station,
            1,
        )
        shared = set(a) & set(b)
        if len(shared) != 16 * 24:
            raise ValueError("Unexpected overlap")
        edits = {
            k: sum(a[t][k] != b[t][k] for t in shared) for k in next(iter(a.values()))
        }
        source[station] = dict(
            first=qa, second=qb, shared_hours=len(shared), revisions=edits
        )
        full = b | a  # keep the earliest snapshot for each interval
        if stamps is not None and set(full) != stamps:
            raise ValueError("Inconsistent clocks between feeds")
        stamps = set(full)
        for t, r in sorted(full.items()):
            row = joined.setdefault(t, {})
            if station == "1043":
                row["speed"] = r["VEL. VENTO"]
                row["from_deg"] = r["DIR. VENTO"]
            for k in AIR:
                row[station + "_" + k] = r[k]
    columns = ["speed", "from_deg"] + [n + "_" + k for n in NAMES for k in AIR]
    return dict(
        authority="ARPAL via ISPRA OPAS",
        units=["m/s", "°"] + ["µg/m³"] * 6,
        first="2026-11-01T00",
        last="2026-12-14T23",
        interval="OPAS local labels, hourly, oldest snapshot first",
        columns=columns,
        source=source,
        values=[[row[k] for k in columns] for t, row in sorted(joined.items())],
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("november", type=Path)
    p.add_argument("december", type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    pairs = join(args.november, args.december)
    out = DATA / "pairs.json"
    if args.write:
        out.write_text(
            json.dumps(
                pairs, ensure_ascii=False, allow_nan=False, separators=(",", ":")
            )
            + "\n"
        )
    elif json.loads(out.read_text()) != pairs:
        raise ValueError("Re-extracted pairs differ from checked snapshot")
    print(len(pairs["values"]), [s["revisions"] for s in pairs["source"].values()])
