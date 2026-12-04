"""Reproduce the two-site annual hourly extracts from the public regional OMIRL form."""

import argparse
import hashlib
import json
import os
import re
import ssl
import time
from pathlib import Path
from urllib.parse import urlencode, urljoin, urlsplit
from urllib.request import urlopen

import certifi

HERE = Path(__file__).resolve().parent
CACHE = Path(os.environ.get("BORMIDA_HISTORY_CACHE", HERE / "cache"))
CTX = ssl.create_default_context(cafile=certifi.where())
ENDPOINT = "https://ambientepub.regione.liguria.it/SiraQualMeteo/script/"
STATIONS = {"ME00338": "DEGO - GIRINI", "ME00200": "COLLE DI CADIBONA"}


def get(page, query=None, form=None):
    query = urlencode(query or {})
    req = urljoin(ENDPOINT, page) + ("?" + query if query else "")
    return req, urlopen(
        req, data=(urlencode(form).encode() if form else None), timeout=90, context=CTX
    ).read()


def extract(station, name, year, first="01/01", last="31/12"):
    _, body = get(
        "PubAccessoDatiMeteo12.asp", {"CodTema": "STAZIONE", "Frequenza": "HH"}
    )
    request_id = re.search(rb"NAME=IdRichiesta VALUE=(\d+)", body)[1].decode()
    criteria = {
        "Azione": "INSERISCI_TEMA",
        "CodTema": "STAZIONE",
        "CodUbic": station,
        "Frequenza": "HH",
        "IdRichiesta": request_id,
        "Ubic": station,
    }
    get("PubAccessoDatiMeteo12.asp", form=criteria)
    params = {
        "CodParam": "DIRVWAN,VVMDTACWAN",
        "CodTema": "STAZIONE",
        "IdEstraz": "DE",
        "Frequenza": "HH",
        "TipoOutput": "XLS",
        "Separatore": ";",
        "IdRichiesta": request_id,
        "IdRichiestaCarto": "",
        "DataIniz": f"{first}/{year}",
        "InizOra": "00:00",
        "DataFine": f"{last}/{year}",
        "FineOra": "23:00",
    }
    uri, report = get("PubAccessoDatiMeteoPost.asp", params)
    link = re.search(
        rb'NAME=UrlFileDat VALUE="(https://[^"]+?\.csv)"', report, re.IGNORECASE
    )
    if not link:
        raise RuntimeError("No report returned for " + name + " " + str(year))
    src = link[1].decode()
    if (
        urlsplit(src).hostname != "ambientepub.regione.liguria.it"
        or urlsplit(src).scheme != "https"
    ):
        raise ValueError("Unexpected temporary archive host")
    for attempt in range(3):
        data = urlopen(src, timeout=90, context=CTX).read()
        if name.encode() in data and b"Gradi_Nord" in data and b"(m/s)" in data:
            break
        time.sleep(2)
    if name.encode() not in data or b"Gradi_Nord" not in data or b"(m/s)" not in data:
        raise ValueError((station, year, data[:180]))
    return data, {
        "station": station,
        "name": name,
        "year": year,
        "station_select": criteria,
        "query": uri,
        "temporary_distribution": src,
        "sha256": hashlib.sha256(data).hexdigest(),
        "bytes": len(data),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--from-year", type=int, default=2016)
    parser.add_argument("--to-year", type=int, default=2025)
    parser.add_argument("--station", choices=STATIONS)
    opts = parser.parse_args()
    if not 2016 <= opts.from_year <= opts.to_year <= 2025:
        parser.error("Choose whole years between 2016 and 2025")
    CACHE.mkdir(parents=True, exist_ok=True)
    for code, name in STATIONS.items():
        if opts.station and opts.station != code:
            continue
        for year in range(opts.from_year, opts.to_year + 1):
            stem = f"{code}_{year}"
            source, receipt = CACHE / (stem + ".csv"), CACHE / (stem + ".json")
            if source.exists() and receipt.exists():
                assert (
                    hashlib.sha256(source.read_bytes()).hexdigest()
                    == json.loads(receipt.read_text())["sha256"]
                )
                continue
            data, meta = extract(code, name, year)
            source.write_bytes(data)
            receipt.write_text(json.dumps(meta, indent=2) + "\n")
            print(year, code, len(data), flush=True)


if __name__ == "__main__":
    main()
