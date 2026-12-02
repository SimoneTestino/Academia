"""Acquire hourly mean temperature and solar irradiance at Dego–Girini (OMIRL)."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import re
import sys
import time
from urllib.request import urlopen

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from acquire import get

STATION = "ME00338"
PARAMETERS = "TEMPTRMWC0,RSTORDTWC1"

def get_year(year):
    _, form = get("PubAccessoDatiMeteo12.asp", {"CodTema": "STAZIONE", "Frequenza": "HH"})
    request = re.search(rb"NAME=IdRichiesta VALUE=(\d+)", form)[1].decode()
    get("PubAccessoDatiMeteo12.asp", form=dict(Azione="INSERISCI_TEMA", CodTema="STAZIONE",
        CodUbic=STATION, Frequenza="HH", IdRichiesta=request, Ubic=STATION))
    query = dict(CodParam=PARAMETERS, CodTema="STAZIONE", IdEstraz="DE", Frequenza="HH",
        TipoOutput="XLS", Separatore=";", IdRichiesta=request, IdRichiestaCarto="",
        DataIniz=f"01/01/{year}", InizOra="00:00", DataFine=f"31/12/{year}", FineOra="23:00")
    uri, report = get("PubAccessoDatiMeteoPost.asp", query)
    url = re.search(rb'NAME=UrlFileDat VALUE="(https://[^"]+?\.csv)"', report, re.I)[1].decode()
    data = urlopen(url, timeout=90).read()
    records = list(csv.reader(io.StringIO(data.decode("cp1252"))))
    assert {r[1] for r in records if r and r[0] == "Stazione"} == {"DEGO - GIRINI"}
    fields = [r[1] for r in records if r and r[0] == "Parametro"]
    assert len(fields) == 2 and any("RADIAZIONE" in k for k in fields) and any("TEMPERATURA" in k for k in fields), fields
    return data, dict(station=STATION, name="DEGO - GIRINI", year=year, source=uri,
        parameters=fields, sha256=hashlib.sha256(data).hexdigest(), bytes=len(data))

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    args = parser.parse_args()
    args.cache.mkdir(exist_ok=True, parents=True)
    for year in range(2021, 2026):
        path = args.cache / f"weather-{STATION}-{year}.csv"
        receipt = path.with_suffix(".json")
        if path.is_file() and receipt.is_file() and hashlib.sha256(path.read_bytes()).hexdigest() == json.loads(receipt.read_text())["sha256"]:
            continue
        for attempt in range(3):
            try:
                data, meta = get_year(year)
                break
            except Exception:
                if attempt == 2:
                    raise
                time.sleep(3)
        path.write_bytes(data)
        receipt.write_text(json.dumps(meta, indent=2, ensure_ascii=False) + "\n")
        print(year, len(data), meta["parameters"], flush=True)

if __name__ == "__main__":
    main()
