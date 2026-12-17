"""Read the four fixed temperature histories from SIRA, preserving hour and QA flags."""

import argparse
import csv
import hashlib
import math
import re
import sys
import time
from datetime import datetime, timedelta
from io import StringIO
from pathlib import Path
from unittest.mock import patch
from urllib.parse import urlparse

ROOT = Path(__file__).resolve().parents[1]
PARENT = ROOT.parent
sys.path.insert(0, str(PARENT / "scripts"))
from panel import read, require, save

STATIONS = {
    "ME00325": "FERRANIA",
    "ME00077": "CAIRO MONTENOTTE",
    "ME00075": "MONTENOTTE INFERIORE",
    "ME00214": "MONTE SETTEPANI",
}
HOUR = timedelta(hours=1)
PERIODS = [
    (datetime(2025, 5, 1), datetime(2026, 1, 1)),
    (datetime(2026, 1, 1), datetime(2026, 12, 16)),
]
PARAM = "TEMPERATURA - TEMPERATURA MEDIA DELL'ARIA (Gradi_C)"
CODE = "TEMPTRMWC0"
SOURCE = "https://ambientepub.regione.liguria.it/SiraQualMeteo/script/PubAccessoDatiMeteo.asp"


def parse(blob, station, first, last):
    values = {}
    flags = {}
    counts = {}
    header = parameter = name = None
    for row in csv.reader(StringIO(blob.decode("cp1252"))):
        if not row:
            continue
        tag = row[0]
        if tag == "Stazione":
            require(name is None and row[1] == STATIONS[station], "Station identity")
            name = row[1]
        elif tag == "Parametro":
            require(parameter is None and row[1] == PARAM, "Temperature label")
            parameter = row[1]
        elif tag == "Inizio rilevazione":
            require(
                header is None
                and row
                == [
                    "Inizio rilevazione",
                    "Fine rilevazione",
                    "Valore",
                    "Dataset",
                    "Valido",
                ],
                "Temperature fields",
            )
            header = row
        elif tag in ("Dati letti", "Dati validi"):
            require(tag not in counts, "Repeated total")
            counts[tag] = int(row[1])
        else:
            require(
                header is not None and parameter and name and len(row) == 5,
                "Missing header",
            )
            start, end = (datetime.strptime(t, "%d/%m/%Y %H:%M") for t in row[:2])
            require(
                first <= start < last
                and start not in values
                and not start.minute
                and end - start == HOUR,
                "UTC interval",
            )
            flag = row[4]
            flags[flag] = flags.get(flag, 0) + 1
            v = (
                float(row[2].replace(",", "."))
                if flag == "Sì" and row[2].strip()
                else None
            )
            if v is not None:
                require(math.isfinite(v) and -60 < v < 60, "Temperature range")
            values[start] = v
    require(
        counts == {"Dati letti": len(values), "Dati validi": flags.get("Sì", 0)},
        "Source QA total",
    )
    require(len(values) > 0, "Empty series")
    rec = dict(
        station=station,
        name=name,
        source=SOURCE,
        code=CODE,
        parameter=PARAM,
        first_utc=first.isoformat() + "Z",
        end_exclusive_utc=last.isoformat() + "Z",
        expected=(last - first) // HOUR,
        flags=flags,
        counts=counts,
        accepted=sum(v is not None for v in values.values()),
        sha256=hashlib.sha256(blob).hexdigest(),
    )
    return values, rec


def remote(project, key, first, last):
    sys.path.insert(0, str(project / "Transport/Coastal_December/WRF/Network/scripts"))
    import network as n

    with patch.object(n.acquire, "urlopen", n.curlopen):
        get = n.acquire.get
        _, page = get(
            "PubAccessoDatiMeteo12.asp", {"CodTema": "STAZIONE", "Frequenza": "HH"}
        )
        req = re.search(rb"NAME=IdRichiesta VALUE=(\d+)", page)[1].decode()
        get(
            "PubAccessoDatiMeteo12.asp",
            form=dict(
                Azione="INSERISCI_TEMA",
                CodTema="STAZIONE",
                CodUbic=key,
                Frequenza="HH",
                IdRichiesta=req,
                Ubic=key,
            ),
        )
        args = dict(
            CodParam=CODE,
            CodTema="STAZIONE",
            IdEstraz="DE",
            Frequenza="HH",
            TipoOutput="XLS",
            Separatore=";",
            IdRichiesta=req,
            IdRichiestaCarto="",
            DataIniz=first.strftime("%d/%m/%Y"),
            InizOra="00:00",
            DataFine=(last - HOUR).strftime("%d/%m/%Y"),
            FineOra="23:00",
        )
        _, report = get("PubAccessoDatiMeteoPost.asp", args)
    url = re.search(rb'NAME=UrlFileDat VALUE="(https://[^"]+?\.csv)"', report, re.I)
    require(url, "Missing CSV")
    link = url[1].decode()
    require(
        urlparse(link).hostname == urlparse(SOURCE).hostname, "Verify changed CSV host"
    )
    for attempt in range(3):
        data = n.curlopen(link, timeout=120).read()
        if STATIONS[key].encode() in data and PARAM.encode() in data:
            return data
        time.sleep(2**attempt)
    raise ValueError(f"{key} {first.year}: no eligible series")


def load(project, cache, get=False, overlap=None):
    records = []
    all_values = {}
    for key in STATIONS:
        samples = {}
        for start, end in PERIODS:
            p = cache / f"{key}-{start.year}.csv"
            if get and not p.exists():
                blob = remote(project, key, start, end)
                parse(blob, key, start, end)
                p.write_bytes(blob)
                time.sleep(0.5)
            obs, receipt = parse(p.read_bytes(), key, start, end)
            require(not (samples.keys() & obs.keys()), "Overlapping source records")
            samples.update(obs)
            records.append(receipt)
            print(p.name, receipt["accepted"], receipt["expected"], flush=True)
        if overlap:
            prior, _ = parse(
                (overlap / f"{key}_2026-11.csv").read_bytes(),
                key,
                datetime(2026, 11, 1),
                datetime(2026, 12, 1),
            )
            require(
                {t: v for t, v in samples.items() if t.year == 2026 and t.month == 11}
                == prior,
                "November revision requires investigation",
            )
        all_values[key] = samples
    return all_values, records


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("cache", type=Path)
    p.add_argument("--overlap", type=Path)
    p.add_argument("--get", action="store_true")
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    a.cache.mkdir(parents=True, exist_ok=True)
    _, rows = load(a.project, a.cache, a.get, a.overlap)
    receipt = ROOT / "data/temperatures.json"
    if a.write:
        save(receipt, rows)
    require(rows == read(receipt), "Unexpected data revision")
