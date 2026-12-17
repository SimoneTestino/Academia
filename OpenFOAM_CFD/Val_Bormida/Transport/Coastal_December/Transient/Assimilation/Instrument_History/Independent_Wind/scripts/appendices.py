"""Parse the two dated, standard-time La Filippa wind-frequency appendices."""

from argparse import ArgumentParser
from collections import Counter
from datetime import datetime
import hashlib
import json
from pathlib import Path
import re
import subprocess as sp
from tempfile import TemporaryDirectory
import numpy as np

HERE = Path(__file__).resolve().parents[1]
OUT = HERE / "data"
URL = "https://www.provincia.savona.it/sites/default/files/allegati/ippc/documenti-autocontrolli/"
HOME = "https://www.provincia.savona.it/impianti/impianto-autorizzato-aia/discarica-filippa"
INPUT = {
    2021: (
        "Relazione%20annuale%202021La%20Filippa.pdf",
        "38d458b4f41a4031a88eb356c13d478ac507133c94bac9b1910a67e89d9e7c3f",
        49,
    ),
    2022: (
        "report-2022-lafilippa.pdf",
        "b1021404ae90f2c288b8efc0c4a8293d359772f0e86e9c0d02cc4683f15bc179",
        53,
    ),
    2023: (
        "report-lafilippa-2023.pdf",
        "f1eada0bbf1f3b9bb818d419af8a74bd7720f767bc3c25d777e6d43e21f0ee02",
        None,
    ),
    2024: (
        "Report%202024%20La%20Filippa.pdf",
        "44214ebcc908d2b6a0f6acf0ec21237820e821d6d6bf946cd36b02534af1635e",
        None,
    ),
    2025: (
        "La%20Filippa%20SpA_Relazione%20Annuale_2025.pdf",
        "4005f7c43bfb109321fc5fd4fa9c06299295e905f3f9b0be27b1253e94bfbe86",
        None,
    ),
}
PLACE = (44.409167, 8.252778)
HEADER = "Distribuzione delle frequenze di direzione e velocità del vento"
UNIT = 100000


def need(test, s):
    if not test:
        raise ValueError(s)


def save(name, result, write):
    f = OUT / (name + ".json")
    text = (
        json.dumps(
            result,
            sort_keys=True,
            ensure_ascii=False,
            allow_nan=False,
            separators=(",", ":"),
        )
        + "\n"
    )
    if write:
        OUT.mkdir(exist_ok=True)
        f.write_text(text)
    need(f.read_text() == text, "Result differs: " + name)


def original(directory, y, fetch):
    path = directory / f"report-{y}.pdf"
    name, checksum, _ = INPUT[y]
    if fetch and not path.is_file():
        directory.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=directory) as tmp:
            out = Path(tmp) / path.name
            sp.run(
                [
                    "curl",
                    "-fsSL",
                    "--max-time",
                    "150",
                    "--max-filesize",
                    "48000000",
                    "--retry",
                    "2",
                    "--output",
                    out,
                    "--",
                    URL + name,
                ],
                check=True,
            )
            need(
                hashlib.sha256(out.read_bytes()).hexdigest() == checksum,
                "New provider file " + str(y),
            )
            out.replace(path)
    need(
        hashlib.sha256(path.read_bytes()).hexdigest() == checksum,
        "Wrong input " + path.name,
    )
    return path


def readpdf(p):
    q = sp.run(["pdftotext", "-layout", p, "-"], capture_output=True, check=True)
    # The 2022 PDF also has two unrelated font warnings. Check the table text explicitly.
    warning = q.stderr.decode("utf-8", "replace")
    need(
        not warning or all("PDFTron-Identity" in line for line in warning.splitlines()),
        "Unexpected Poppler diagnostic: " + warning[:180],
    )
    return q.stdout.decode().split("\f")


def decode(txt, year, page):
    ctx = f"{year} page {page}"

    def test(value):
        need(value, ctx)

    test(
        txt.count(HEADER) == 1
        and "Ora solare" in txt
        and all(str(z) in txt for z in PLACE)
    )
    window = re.findall(
        r"Periodo elaborato:\s*(\d{2}/\d{2}/\d{4})\s+7[.]00\s*-\s*(\d{2}/\d{2}/\d{4})\s+15[.]00",
        txt,
    )
    test(len(window) == 1 and window[0][0] == window[0][1])
    date = datetime.strptime(window[0][0], "%d/%m/%Y")
    test(date.year == year)
    table = txt.split(HEADER)[1].split("LSI LASTEM")[0]
    test(
        "V1" in table
        and "V6" in table
        and all(
            k in table
            for k in ("0,3", "2,3", "3,9", "6,5", "12", "VARIABILI", "CALME", "TOTALE")
        )
    )
    rows = [re.findall(r"(?<!\d)\d+,\d\d(?!\d)", line) for line in table.splitlines()]
    rows = [row for row in rows if row]
    degrees = list(
        map(
            float,
            re.findall(
                r"(?<![\d.,])(?:\d+)[.]\d(?![\d.,])", table.split("VARIABILI")[0]
            ),
        )
    )
    test(degrees == [22.5 * j for i in range(16) for j in (i, i + 1)])
    marginal = not (year == 2022 and 80 <= page <= 82)
    test(len(rows) == 19 and all(len(r) == 6 + int(marginal) for r in rows))
    counts = np.array([[int(v.replace(",", "")) for v in r] for r in rows], dtype=int)
    test(counts.min() >= 0 and counts.max() <= UNIT)
    if marginal:
        test(counts[-1, -1] == UNIT)
        test(np.abs(counts[:, :6].sum(axis=1) - counts[:, -1]).max() <= 4)
    joint = counts[:18, :6]
    test(np.abs(joint.sum(axis=0) - counts[18, :6]).max() <= 10)
    test(abs(int(counts[-1, :6].sum()) - UNIT) <= 4)
    test(abs(int(joint.sum()) - UNIT) <= 55)
    return date, joint, counts[-1, :6], marginal


def collect(folder, fetch=False):
    windows = {}
    receipt = {}
    for year, (name, sha, first) in INPUT.items():
        pieces = readpdf(original(folder, year, fetch))
        tables = [(j, txt) for j, txt in enumerate(pieces, 1) if HEADER in txt]
        need(
            [j for j, _ in tables] == (list(range(first, first + 36)) if first else []),
            "Appendix " + str(year),
        )
        receipt[str(year)] = {
            "source": URL + name,
            "sha256": sha,
            "wind_tables": len(tables),
        }
        if not first:
            continue
        dates = []
        nmargin = 0
        for j, txt in tables:
            date, joint, totals, marginal = decode(txt, year, j)
            need(date not in windows, "Duplicate day")
            dates.append(date)
            nmargin += int(marginal)
            windows[date] = (j, joint, totals)
        order = sorted(dates)
        # Pages 78 and 79 of the 2022 PDF print 7 September before 6 September.
        displaced = [j for j, (d, c) in enumerate(zip(dates, order)) if d != c]
        need(
            displaced == ([] if year == 2021 else [25, 26]), "Order of published dates"
        )
        receipt[str(year)]["pages_out_of_date_order"] = [
            dict(page=first + j, date=dates[j].date().isoformat()) for j in displaced
        ]
        need(
            len(set(dates)) == 36
            and Counter(d.month for d in dates) == {k: 3 for k in range(1, 13)},
            "Calendar",
        )
        receipt[str(year)].update(pages=[first, first + 35], printed_margins=nmargin)
    return windows, dict(catalogue=HOME, location=PLACE, files=receipt)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    w, receipt = collect(a.folder, a.fetch)
    save("inventory", receipt, a.write)
    print("Verified grouped wind windows", len(w))
