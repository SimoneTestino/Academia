"""Cross-check the November rolling feed against an older export by OPAS station ID.

Compare the timestamps as published, without choosing an offset to improve agreement.
The CSV supplies different precision and completeness from the provisional feed.
"""

import argparse
from datetime import datetime, timedelta
from pathlib import Path
from zipfile import ZipFile
from hashlib import sha256
import json
import numpy as np

from compare import DATA, CODES, VARIABLES, run


def collate(path, stamps):
    checked = json.loads((DATA.parent.parent / "opas-2021-2026.json").read_bytes())[
        "stations"
    ]
    registry = {}
    for ix, key in enumerate(CODES):
        f = path / (key + ".zip")
        digest = sha256(f.read_bytes()).hexdigest()
        if digest != checked[key]["zip_sha256"]:
            raise ValueError(f"{key} historical OPAS archive changed")
        with ZipFile(f) as z:
            for code in VARIABLES:
                name = "Benzene" if code == "BENZENE" else "NO2"
                csv = z.read(f"Dati_{key}-{name}.csv")
                if (
                    sha256(csv).hexdigest()
                    != checked[key]["series"][name]["member_sha256"]
                ):
                    raise ValueError("Wrong historical export")
                text = csv.decode("latin1").splitlines()
                if "Parametro: " + name not in text or not any(
                    "µg/m³" in line for line in text[:5]
                ):
                    raise ValueError("Expected pollutant and unit")
                rows = [line.split(";") for line in text if line.startswith("2026-11-")]
                if [r[0] for r in rows] != stamps:
                    raise ValueError("Time mismatch")
                registry[key + "_" + code] = [
                    float(v.replace(",", ".")) if v else None for _, v in rows
                ]
    return registry


def audit(frozen, archive):
    cols = frozen["columns"]
    vals = np.array(frozen["values"][:720], dtype=float)
    speed, d = vals[:, :2].T
    output = {}
    for gas in VARIABLES:
        names = [key + "_" + gas for key in CODES]
        full = np.array([archive[k] for k in names], dtype=float)
        m = (
            np.isfinite(speed)
            & (speed >= 0)
            & ((full >= 0) & np.isfinite(full)).all(axis=0)
        )
        for key, b in zip(names, full, strict=True):
            a = vals[:, cols.index(key)]
            shared = (
                np.isfinite(b)
                & (b >= 0)
                & np.isfinite(a)
                & (a >= 0)
                & np.isfinite(speed)
                & (speed >= 0)
            )
            diff = abs(a[shared] - b[shared])
            r = run(b, speed, d, m)
            gap_everything = r["calm"]["median"] - r["other"]["median"]
            u = run(np.where(shared, a, np.nan), speed, d, m & shared)
            v = run(np.where(shared, b, np.nan), speed, d, m & shared)
            output[key] = dict(
                same_slot_n=int(shared.sum()),
                within_005=int((diff <= 0.0050001).sum()),
                within_01=int((diff <= 0.0100001).sum()),
                median_absolute_difference=float(np.median(diff)),
                max_absolute_difference=float(diff.max()),
                archive_n=r["paired_n"],
                archive_calm=r["calm"],
                archive_other=r["other"],
                archive_delta=gap_everything,
                archive_delta_paired=v["calm"]["median"] - v["other"]["median"],
                feed_delta_paired=u["calm"]["median"] - u["other"]["median"],
                archive_negative_n=r["negative_air"],
                archive_missing_n=r["missing_air"],
            )
    return output


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    file = DATA / "november-archive.json"
    if args.source:
        stamps = [str(datetime(2026, 11, 1) + timedelta(hours=i)) for i in range(720)]
        a = collate(args.source, stamps)
        if args.write:
            file.write_text(
                json.dumps(a, separators=(",", ":"), allow_nan=False) + "\n"
            )
        elif a != json.loads(file.read_bytes()):
            raise ValueError("Wrong historic subset")
    a = json.loads(file.read_bytes())
    o = audit(json.loads((DATA / "pairs.json").read_bytes()), a)
    file = DATA / "channel-audit.json"
    if args.write:
        file.write_text(json.dumps(o, indent=2, allow_nan=False) + "\n")
    elif o != json.loads(file.read_bytes()):
        raise ValueError("Wrong cross-check")
    for key, v in o.items():
        print(
            key,
            "n",
            v["same_slot_n"],
            "median, max disagreement",
            round(v["median_absolute_difference"], 4),
            v["max_absolute_difference"],
            "archive / feed matched difference",
            round(v["archive_delta_paired"], 3),
            round(v["feed_delta_paired"], 3),
        )
