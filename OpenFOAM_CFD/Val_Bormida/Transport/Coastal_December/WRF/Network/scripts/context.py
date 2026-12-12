"""Document the five nearby OPAS feeds and Ferrere without treating them as holdouts."""
import argparse
from datetime import datetime, timedelta, timezone
import math
from pathlib import Path
import re

from network import STEPS, TARGET, cached, digest, location, pair, read, save

# Station coordinates match data/processed_data/stations.json in Val_Bormida.
OPAS = {
    "1043": ("SV-MAZZUCCA-MONTENOTTE", 8.28381, 44.38325),
    "1044": ("SV-BRAGNO-MONTENOTTE", 8.29868, 44.37495),
    "1045": ("SV-CARCARE", 8.29011, 44.36533),
    "1047": ("SV-PARASACCO-CENGIO", 8.20605, 44.39704),
    "1187": ("SV-CAIRO-SANGUINETTI", 8.281086, 44.399593),
}
LIMET = "https://retelimet.centrometeoligure.it/stazioni/meteo-cairo-montenotte/data/cu/"


def dms(value):
    d, m, s = map(float, re.findall(r"\d+", value))
    if not value[0] in "NE" or not 0 <= m < 60 or not 0 <= s < 60:
        raise ValueError("Check Ferrere coordinates")
    return d + m/60 + s/3600


def ferrere(cache):
    sources, columns = {}, {}
    for key in ("websitedata", "graphconfig", "winddata", "wdirdata"):
        url = LIMET + key + ".json"
        path = cached(cache / ("limet-" + key + ".json"), url)
        sources[key] = dict(url=url, sha256=digest(path))
        columns[key] = read(path)
    config = columns["websitedata"]
    if (config["version"] != "3.24.2" or config["location"] != "CairoMontenotte - Strada Ferrere"
            or columns["graphconfig"]["wind"]["units"] != "km/h"):
        raise ValueError("Check LIMET location, clock convention and speed units")
    ms, value = max(columns["winddata"]["wspeed"])
    marks = [t for t, _ in columns["wdirdata"]["avgbearing"]]
    if min(ms, max(marks)) >= STEPS[0].replace(tzinfo=timezone.utc).timestamp()*1000:
        raise ValueError("Recheck LIMET time support")
    return dict(name=config["location"], network="LIMET", source=sources,
                **location(dms(config["longitude"]), dms(config["latitude"]),
                           float(config["altitude"].split()[0])),
                station_clock_updated=config["update"], latest_wspeed_timestamp_ms=ms,
                latest_avgbearing_timestamp_ms=max(marks), eligible=False,
                reason="No December samples in the Cumulus wind feeds")


def opas(cache, name, lon, lat):
    url = "https://opas.isprambiente.it/ws/val/" + name + ".json"
    path = cached(cache / (name + ".json"), url)
    values, seen = {}, set()
    for v in read(path):
        if v["NOME_STAZIONE"] != name:
            raise ValueError("Ambiguous station in OPAS response")
        # CET is the working convention for these December labels.
        t = datetime.strptime(v["STR_DATA_OSSERVAZIONE"], "%d-%m-%Y %H") - timedelta(hours=1)
        if t not in STEPS:
            continue
        if t in seen:
            raise ValueError("Duplicate OPAS timestamp")
        seen.add(t)
        if (v["VALIDAZIONE"] != "OPERATORE_PRIMO_LIVELLO"
                or v["VEL. VENTO"] is None or v["DIR. VENTO"] is None):
            continue
        s, d = float(v["VEL. VENTO"]), float(v["DIR. VENTO"])
        if not (math.isfinite(s) and s >= 0 and 0 <= d <= 360):
            raise ValueError("Invalid OPAS sample")
        values[t.isoformat() + "Z"] = pair(s, d)
    if len(seen) != len(STEPS):
        raise ValueError("OPAS rolling window no longer covers the study interval")
    if values and "MAZZUCCA" not in name:
        raise ValueError("New OPAS anemometer needs review")
    return dict(name=name, network="ARPAL/OPAS", source=dict(url=url, sha256=digest(path)),
                **location(lon, lat, None), anemometer_height_m=None, eligible=False,
                available_labels=len(seen), valid_pairs=len(values),
                hours={t: values[t] for t in TARGET if t in values},
                reason="Forcing site, excluded" if values else "No speed and bearing pairs")


def build(cache):
    cache.mkdir(parents=True, exist_ok=True)
    records = {key: opas(cache, *args) for key, args in OPAS.items()}
    records["LIMET-Ferrere"] = ferrere(cache)
    return dict(stations=records, assumption="OPAS row hour interpreted as CET interval start")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    save(args.output, build(args.cache))
