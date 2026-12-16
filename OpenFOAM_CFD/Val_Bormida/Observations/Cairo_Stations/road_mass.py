"""Read the documented ISPRA urban factors using only the two registered workbook revisions."""

import argparse
import hashlib
import json
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

SOURCE = "https://fetransp.isprambiente.it/RESTfullEasy/rest/download/downloadExcel?nomeFile=fe.xlsx"
SHA256 = "f357fee9477f9fc171384d8145d4c3d4b72699bff33c72118ec8206bf730acb1"
CAPTURE = "1d81ddc854365a609497ef65fc1a9916666c8bdce85e664aea89138765a5696c"
NS = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
SPECIES = ("NOx", "NO2", "CO", "PM10", "PM2.5")


def factors(path):
    sha = hashlib.sha256(path.read_bytes()).hexdigest()
    if sha not in (SHA256, CAPTURE):
        raise ValueError(
            "Unregistered ISPRA file. Verify units and version before using it."
        )
    period = "2022" if sha == SHA256 else ""
    profiles = [
        ("cars_diesel", "categoria_alimentazione", ["Passenger Cars", "Diesel"]),
        (
            "medium_diesel_euro3",
            "dettaglio",
            ["Passenger Cars", "Diesel", "Medium", "Euro 3"],
        ),
    ]
    with ZipFile(path) as book:
        sheets = ET.fromstring(book.read("xl/workbook.xml")).findall(".//s:sheet", NS)
        strings = [
            "".join(el.itertext())
            for el in ET.fromstring(book.read("xl/sharedStrings.xml"))
        ]

        def decode(row):
            return {
                cell.get("r").rstrip("0123456789"): strings[int(value.text)]
                if cell.get("t") == "s"
                else float(value.text)
                for cell in row.findall("s:c", NS)
                if (value := cell.find("s:v", NS)) is not None
            }

        result = {}
        for profile, sheet, keys in profiles:
            # Excel sheetId can differ from the physical file number after a reorder.
            rel = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
            rid = next(s.get(rel) for s in sheets if s.get("name") == sheet)
            links = ET.fromstring(book.read("xl/_rels/workbook.xml.rels"))
            target = next(r.get("Target") for r in links if r.get("Id") == rid)
            rows = ET.fromstring(book.read("xl/" + target)).findall(".//s:row", NS)
            columns = {v: k for k, v in decode(rows[0]).items()}
            identifiers = list("ABCD")[: len(keys)]
            decoded = map(decode, rows[1:])
            records = [r for r in decoded if [r.get(c) for c in identifiers] == keys]
            if len(records) != 1:
                raise ValueError(f"Expected one row for {keys}")
            result[profile] = {}
            for pollutant in SPECIES:
                field = f"{pollutant} {period} g/km U"
                rate = records[0][columns[field]]
                if rate <= 0:
                    raise ValueError(f"Invalid factor for {field}")
                result[profile][pollutant] = rate
    return {
        "period": 2022 if period else None,
        **({} if period else {"captured": "2026-12-16"}),
        "cycle": "urban (U)",
        "unit": "g/vehicle-km",
        "source": SOURCE,
        "source_sha256": sha,
        "profiles": result,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    print(json.dumps(factors(parser.parse_args().workbook), indent=2))
