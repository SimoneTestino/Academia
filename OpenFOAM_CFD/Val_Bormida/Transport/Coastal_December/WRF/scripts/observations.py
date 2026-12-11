"""Reacquire the three hourly OMIRL series using the existing regional adapter."""

import argparse
import json
from pathlib import Path
import sys


def fetch(project, dest):
    sys.path.insert(0, str(project / "Climatology"))
    from acquire import extract

    dest.mkdir(parents=True, exist_ok=True)
    for code, name, last in [
        ("ME00045", "SAVONA - ISTITUTO NAUTICO", "08/12"),
        ("ME00338", "DEGO - GIRINI", "10/12"),
        ("ME00200", "COLLE DI CADIBONA", "10/12"),
    ]:
        body, receipt = extract(code, name, 2026, "05/12", last)
        (dest / (code + ".csv")).write_bytes(body)
        (dest / (code + ".json")).write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    fetch(a.project, a.output)
