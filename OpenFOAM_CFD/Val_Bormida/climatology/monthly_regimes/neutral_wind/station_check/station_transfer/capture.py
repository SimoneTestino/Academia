"""Capture the previously unused 2026 verification months from the regional archive."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3]))
from acquire import STATIONS, extract


def capture(directory):
    directory.mkdir(parents=True, exist_ok=True)
    for code, name in STATIONS.items():
        path = directory / f"{code}_2026_01-10.csv"
        receipt = path.with_suffix(".json")
        if path.exists() or receipt.exists():
            if not (path.exists() and receipt.exists() and
                    sha256(path.read_bytes()).hexdigest() == json.loads(receipt.read_text())["sha256"]):
                raise ValueError(f"Incomplete or changed capture: {path}")
            continue
        data, info = extract(code, name, 2026, first="01/01", last="31/10")
        tmp = path.with_suffix(".part")
        tmp.write_bytes(data)
        receipt.write_text(json.dumps(info, indent=2) + "\n")
        tmp.replace(path)
        print(f"Captured {code}, {len(data)} bytes.", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive", type=Path)
    capture(cli.parse_args().archive)
