"""Obtain independent hourly screen temperatures for the two episode windows."""
import argparse
import calendar
import csv
import hashlib
import io
import json
import re
import sys
from datetime import datetime, timedelta
from pathlib import Path
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(next(p for p in HERE.parents if (p / "acquire.py").is_file() and (p / "summarise.py").is_file())))
from acquire import get

STATIONS = {
    "ME00077": "CAIRO MONTENOTTE",
    "ME00325": "FERRANIA",
    "ME00075": "MONTENOTTE INFERIORE",
    "ME00214": "MONTE SETTEPANI",
}


def acquire(station, year, month, cache):
    dest = cache / f"{station}_{year}-{month:02d}.csv"
    receipt = dest.with_suffix(".json")
    if dest.exists() and receipt.exists():
        if hashlib.sha256(dest.read_bytes()).hexdigest() != json.loads(receipt.read_bytes())["sha256"]:
            raise ValueError(f"Cached source digest differs: {dest}")
        return
    _, form = get("PubAccessoDatiMeteo12.asp", {"CodTema": "STAZIONE", "Frequenza": "HH"})
    request_id = re.search(rb"NAME=IdRichiesta VALUE=(\d+)", form)[1].decode()
    get("PubAccessoDatiMeteo12.asp", form=dict(Azione="INSERISCI_TEMA", CodTema="STAZIONE",
        CodUbic=station, Frequenza="HH", IdRichiesta=request_id, Ubic=station))
    days = calendar.monthrange(year, month)[1]
    query = dict(CodParam="TEMPTRMWC0", CodTema="STAZIONE", IdEstraz="DE", Frequenza="HH",
        TipoOutput="XLS", Separatore=";", IdRichiesta=request_id, IdRichiestaCarto="",
        DataIniz=f"01/{month:02d}/{year}", InizOra="00:00", DataFine=f"{days}/{month:02d}/{year}", FineOra="23:00")
    uri, response = get("PubAccessoDatiMeteoPost.asp", query)
    link = re.search(rb'NAME=UrlFileDat VALUE="(https://[^"]+?\.csv)"', response, re.I)
    if not link:
        raise ValueError(f"No temperature export for {station} in {year}-{month}")
    url = link[1].decode()
    with urlopen(url, timeout=60) as stream:
        body = stream.read()
    rows = list(csv.reader(io.StringIO(body.decode("cp1252"))))
    names = {r[1] for r in rows if r[:1] == ["Stazione"]}
    fields = [r[1] for r in rows if r[:1] == ["Parametro"]]
    if names != {STATIONS[station]} or len(fields) != 1 or "TEMPERATURA" not in fields[0]:
        raise ValueError(f"Wrong station or parameter in {url}: {names}, {fields}")
    hours = set()
    for row in rows:
        if row[-1:] != ["Sì"] or len(row) != 5:
            continue
        start, end = [datetime.strptime(t, "%d/%m/%Y %H:%M") for t in row[:2]]
        if (start.year, start.month) != (year, month) or end - start != timedelta(hours=1) or start in hours:
            raise ValueError(f"Unexpected or duplicate interval in {url}")
        float(row[2])
        hours.add(start)
    if not hours:
        raise ValueError(f"No accepted hours in {dest.name}")
    meta = dict(station=station, name=STATIONS[station], period=f"{year}-{month:02d}", source=uri,
                timezone="UTC", parameter=fields[0], accepted_hours=len(hours), expected_hours=days*24,
                sha256=hashlib.sha256(body).hexdigest())
    dest.write_bytes(body)
    receipt.write_text(json.dumps(meta, indent=2, ensure_ascii=False) + "\n")
    print(dest.name, len(hours), flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("cache", type=Path)
    cache = cli.parse_args().cache
    cache.mkdir(exist_ok=True, parents=True)
    for year, month in [(2026, 11), (2024, 1)]:
        for station in STATIONS:
            acquire(station, year, month, cache)
