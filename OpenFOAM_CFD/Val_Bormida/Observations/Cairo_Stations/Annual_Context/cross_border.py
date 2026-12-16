"""Verify Saliceto's 2025 air indicators against their source PDF and the regional data service."""

from pathlib import Path
from hashlib import sha256
import subprocess
import argparse
import re
import json

REPORT = "https://www.arpa.piemonte.it/media/10087"
HASH = "4e97eaf140b5ed0051cec12a1808c44dba7cc2f0b33b8e1c45010c203753f072"
ROOT = Path(__file__).resolve().parent


def read_page(path, number):
    n = str(number)
    return subprocess.check_output(
        ["pdftotext", "-f", n, "-l", n, "-layout", str(path.resolve()), "-"],
        text=True,
    )


def compare(pdf, data):
    if sha256(pdf.read_bytes()).hexdigest() != HASH:
        raise ValueError("Check tables and page numbers for a new report")
    site = json.loads(data.read_bytes())["piemonte"]
    if site["eoi"] != "IT1519A" or site["regional_key"] != "004201.800":
        raise ValueError("Unexpected Saliceto site")
    rec = site["by_year"]["2025"]
    values = {}
    for key, ident, page, table, unit in [
        ("PM10", "PM10_GBV", 25, 9, "µg/m³"),
        ("BaP", "M3_034", 57, 17, "ng/m³"),
    ]:
        text = read_page(pdf, page)
        rows = re.findall(r"Saliceto\s*-\s*Moizo\s+FR\s+(.+)", text)
        if len(rows) != 1 or f"Tabella {table}:" not in text or "2025" not in text:
            raise ValueError(f"Check extraction at page {page}")
        cells = rows[0].replace(",", ".").split()
        if len(cells) != 16:
            raise ValueError("2010–2025 series is incomplete")
        value = float(cells[-1])
        references = [x for x in rec["annual_means"] if x["parameter"] == ident]
        if (
            len(references) != 1
            or references[0]["value"] != value
            or references[0]["unit"] != unit
        ):
            raise ValueError("Different metadata or annual values")
        values[key] = dict(observed=value, unit=unit, page=page, table=table)
    # A missing last cell must not be interpreted as the previous year's result.
    no2 = read_page(pdf, 42)
    row = re.findall(r"Saliceto\s*-\s*Moizo\s+FR\s+(.+)", no2)
    if len(row) != 1 or len(row[0].split()) != 14:
        raise ValueError("Recheck incomplete NO2 series")
    note = " ".join(read_page(pdf, 118).split())
    if not re.search("Saliceto,.*inferiore all.85%.*non sono stati riportati", note):
        raise ValueError("Recheck NO2 coverage note")
    return dict(
        station="Saliceto–Moizo",
        eoi=site["eoi"],
        year=2025,
        report=REPORT,
        report_sha256=HASH,
        methods="Annual indicators in the report and regional service, aggregation 711",
        annual=values,
        missing=dict(
            NO2=dict(page=118, reason="Less than 85% availability, table 12 incomplete")
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pdf", type=Path)
    p.add_argument("--data", type=Path, default=ROOT.parent / "external-stations.json")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    result = compare(args.pdf, args.data)
    out = ROOT / "saliceto.json"
    if args.write:
        out.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n")
    if result != json.loads(out.read_bytes()):
        raise ValueError("Saliceto data differ")
    print("OK • annual PM10 and BaP matched, NO2 marked unavailable")
