"""Reconcile benzo[a]pyrene in the local and regional reports, including the narrative discrepancy."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def extract(path, page):
    raw = subprocess.check_output(
        ["pdftotext", "-layout", "-f", str(page), "-l", str(page), str(path), "-"],
        text=True,
    )
    return " ".join(raw.split())


def verify(directory):
    sys.path.insert(0, str(HERE.parent))
    from annual import read_report

    meta = HERE.parent / "annual-inputs.json"
    d = json.loads(
        (meta if meta.exists() else HERE.parent / "sources.json").read_bytes()
    )
    for key in ("arpal25.pdf", "region25.pdf"):
        if sha256((directory / key).read_bytes()).hexdigest() != d[key]["sha256"]:
            raise ValueError(f"{key} does not match the cited edition")
    local = directory / "arpal25.pdf"
    region = directory / "region25.pdf"
    keys = ("Bragno", "Mazzucca", "Villa Sanguinetti")
    series = {k: {} for k in keys}
    for s, k, m, y, v, u, src, p in read_report(local):
        if k == "BaP" and s in keys and u == "ng/m³" and p == 41:
            if str(y) in series[s]:
                raise ValueError("Duplicate BaP reading")
            series[s][str(y)] = v
    prose = extract(local, 10)
    tab = extract(local, 26)
    page = extract(region, 76)
    if not re.search(
        r"2025 è risultata pari a 2,5 ng/m3 presso la postazione di Bragno", prose
    ):
        raise ValueError("Check local report p. 10")
    if not re.search(
        r"3\.8 ng/ m3 2\.3 ng/ m3 3\.1 ng/ m3 2\.0 ng/ m3 1\.8 ng/ m3 2\.4 ng/ m3 BRAGNO",
        tab,
    ):
        raise ValueError("Check local report table 6")
    for s, token in zip(keys, ("BRAGNO", "MAZZUCCA", "SANGUINETTI"), strict=True):
        number = str(series[s]["2025"]).replace(".", ",")
        if not re.search(token + r".{0,95}?\b" + re.escape(number) + r"\b", page):
            loc = page.index(token)
            if (
                s != "Villa Sanguinetti"
                or "Urbana Fondo 0,8" not in page[loc - 65 : loc]
            ):
                raise ValueError(f"Cross-check the table on PDF p. 76 for {s}")
    return dict(
        unit="ng/m³",
        source=d["arpal25.pdf"]["url"],
        comparison_source=d["region25.pdf"]["url"],
        source_table="A5",
        pdf_page=41,
        target_annual=1.0,
        values=series,
        discrepancy=dict(
            station="Bragno",
            year=2025,
            prose_pdf_10=2.5,
            table6_pdf_26=2.4,
            tableA5_pdf_41=2.4,
            region_pdf_76=2.4,
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("reports", type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    o = verify(args.reports)
    f = HERE / "bap.json"
    if args.write:
        f.write_text(json.dumps(o, indent=2, ensure_ascii=False) + "\n")
    elif o != json.loads(f.read_bytes()):
        raise ValueError("BaP time series not reproduced")
    print(o["discrepancy"])
