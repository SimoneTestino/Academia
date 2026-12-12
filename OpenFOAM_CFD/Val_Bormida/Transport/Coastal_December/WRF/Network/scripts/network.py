"""Audit anemometers in the union of the two 50 km source footprints."""
import argparse
from datetime import datetime, timedelta
from hashlib import sha256
import io
import json
import math
from pathlib import Path
import re
import subprocess
import sys
from unittest.mock import patch
from urllib.parse import urlencode

from pyproj import Proj, Transformer

HERE = Path(__file__).resolve().parents[1]
# Private and public copies use the same validated parser and download adapter.
if (HERE.parents[2] / "wind/climatology").is_dir():
    CLIMATE = HERE.parents[2] / "wind/climatology"
    AUDIT = CLIMATE / "monthly_regimes/neutral_wind/station_check/station_transfer/low_wind_audit"
else:
    CLIMATE = HERE.parents[3] / "Climatology"
    AUDIT = CLIMATE / "Monthly_Regimes/Neutral_Wind/Station_Check/Low_Wind_Audit/scripts"
sys.path[:0] = [str(CLIMATE), str(AUDIT)]
import acquire
from raw_audit import read_export

SITES = {"Ferrania": [445893.014, 4912191.419], "Cengio": [436998.168, 4915606.317]}
BOUNDS = [380000, 4855000, 501000, 4985000]
TRANSFORM = Transformer.from_crs(4326, 32632, always_xy=True).transform
PROJECTION = Proj("epsg:32632")
FIRST = datetime(2026, 12, 5)
STEPS = tuple(FIRST + timedelta(hours=i) for i in range(96))
TARGET = ("2026-12-05T08:00:00Z", "2026-12-08T11:00:00Z")
PIE = "https://www.arpa.piemonte.it/rischi_naturali/data/tr/"
API = "https://utility.arpa.piemonte.it/api_realtime/"
CARD = "https://ambientepub.regione.liguria.it/SiraQualMeteo/script_annali/StazioneCMIRL.asp?stazione="
SOURCES = {
    "omirl-Vento.json": "https://omirl.regione.liguria.it/Omirl/rest/stations/Vento",
    "ligmeteo": "https://geoservizi.regione.liguria.it/geoserver/ows?" + urlencode(dict(
        service="WFS", version="1.0.0", request="GetFeature", typeName="M1042:L2590",
        srsName="EPSG:4326", outputFormat="application/json")),
    "velv": PIE + "velv/velv.geojson",
    "idir": PIE + "dirv/dirv.geojson",
    "pieanag": API + "pie_anag?page_size=5000",
}


def save(path, record):
    path.parent.mkdir(parents=True, exist_ok=True)
    data = json.dumps(record, ensure_ascii=False, allow_nan=False, indent=2)
    temp = path.with_suffix(".partial")
    temp.write_text(data + "\n", encoding="utf-8")
    temp.replace(path)


def read(path):
    return json.loads(path.read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def curlopen(url, data=None, timeout=90, *, context=None):
    # curl uses the operating system trust store, including on macOS.
    if not url.startswith("https://"):
        raise ValueError("An HTTPS source is required")
    command = ["curl", "-fsSL", "--proto", "=https", "--max-time", str(timeout), "--retry", "2"]
    if data is not None:
        command += ["--data-binary", "@-"]
    return io.BytesIO(subprocess.check_output(command + [url], input=data))


def cached(path, url):
    if not path.exists():
        path.write_bytes(curlopen(url).read())
    return path


def location(lon, lat, elevation):
    if not (6 < lon < 11 and 43 < lat < 47):
        raise ValueError("Invalid coordinates for this regional catalogue")
    x, y = TRANSFORM(lon, lat)
    distance = {site: math.dist((x, y), point) for site, point in SITES.items()}
    if min(distance.values()) > 50000:
        return None
    if not (BOUNDS[0] <= x < BOUNDS[2] and BOUNDS[1] <= y < BOUNDS[3]):
        raise ValueError("Point in the study footprint outside numerical domain")
    return dict(longitude=lon, latitude=lat, elevation_m=elevation, x_m=round(x, 3),
                y_m=round(y, 3), distance_m={k: round(d, 1) for k, d in distance.items()},
                grid_convergence_deg=PROJECTION.get_factors(lon, lat).meridian_convergence)


def verify_card(card, row, name):
    cells = re.findall(r"<TD[^>]*>([^<]*)</TD>", card.read_text("cp1252"), re.I)
    expected = ["Stazione: " + row["shortCode"], name, "Longitudine", "Latitudine",
                "Altezza sul livello del mare (m)"]
    if [cells[i] for i in (0, 3, 4, 9, 14)] != expected:
        raise ValueError("Unrecognised SIRA site card " + str(card))
    if [float(cells[i]) for i in (8, 13, 15)] != [row["lon"], row["lat"], row["alt"]]:
        raise ValueError("OMIRL position disagrees with SIRA " + str(card))


def pair(speed, direction):
    valid = speed is not None and speed >= .5 and direction is not None and 0 < direction <= 360
    return {"speed_m_s": speed, "from_deg": direction if valid else None}


def discover(cache):
    lookup = {}
    for feature in read(cache / "ligmeteo")["features"]:
        prop = feature["properties"]
        lookup.setdefault(prop["codice_cmirl"], []).append(feature)
    for row in read(cache / "omirl-Vento.json"):
        loc = location(row["lon"], row["lat"], row["alt"])
        if not loc:
            continue
        key = row["shortCode"]
        feature, = lookup[key]
        prop = feature["properties"]
        code, name = prop["codice_sira"], prop["punto_di_misura"]
        card = cached(cache / (code + ".html"), CARD + code)
        verify_card(card, row, name)
        yield code, dict(name=row["name"], network="OMIRL", short_code=key,
                         **loc, anemometer_height_m=None, eligible=True,
                         sira_card=CARD + code, card_sha256=digest(card),
                         wfs_coordinate_rejected=feature["geometry"]["coordinates"][:2]
                         != [row["lon"], row["lat"]]), name


def from_reference(reference):
    for code, row in reference["stations"].items():
        if not re.fullmatch(r"ME[0-9]{5}", code):
            raise ValueError("Non-SIRA identifier in reference")
        if not location(row["longitude"], row["latitude"], row["elevation_m"]):
            raise ValueError("Pinned site outside the two 50 km source footprints")
        metadata = {k: v for k, v in row.items() if k not in ("hours", "qa")}
        yield code, metadata, row["qa"]["station_name"]


def omirl(cache, inventory):
    stations = {}
    for code, metadata, name in inventory:
        if code in stations:
            raise ValueError("Duplicate SIRA station " + code)
        csv = cache / (code + ".csv")
        if not csv.exists():
            with patch.object(acquire, "urlopen", curlopen):
                body, receipt = acquire.extract(code, name, 2026, "05/12", "08/12")
            save(csv.with_suffix(".json"), receipt)
            csv.write_bytes(body)
        values, qa = read_export(csv, code)
        qa.pop("provider_request")
        if (qa["station_name"] != name or qa["requested_first_utc"] != "2026-12-05T00:00Z"
                or qa["expected_hours"] != 96):
            raise ValueError("Unexpected station or archive interval")
        hours = {}
        for step in STEPS:
            speed = values["speed"].get(step)
            hours[step.isoformat() + "Z"] = pair(None if speed is None else speed / 10,
                                                  values["bearing"].get(step))
        stations[code] = dict(**metadata, hours=hours, qa=qa)
    return dict(sorted(stations.items()))


def build(cache, reference=None):
    cache.mkdir(parents=True, exist_ok=True)
    if reference is None:
        metadata = {}
        for name in ("omirl-Vento.json", "ligmeteo"):
            path = cached(cache / name, SOURCES[name])
            metadata[name] = dict(url=SOURCES[name], sha256=digest(path))
        inventory = discover(cache)
    else:
        metadata = reference["providers"]
        inventory = from_reference(reference)
    stations = omirl(cache, inventory)
    return dict(crs="EPSG:32632", pilot_sites_m=SITES, bounds_m=BOUNDS, radius_m=50000,
                interval="UTC start, one hour", targets=TARGET, providers=metadata,
                stations=stations)


def compact(data):
    result = dict(data, stations={})
    for code, row in data["stations"].items():
        result["stations"][code] = dict(row, hours={t: row["hours"][t] for t in TARGET})
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--discover", action="store_true", help="Refresh live catalogue and SIRA cards")
    parser.add_argument("--targets-only", action="store_true", help="Limit output to the two target hours")
    args = parser.parse_args()
    pinned = None if args.discover else read(HERE / "data/stations.json")
    data = build(args.cache, pinned)
    save(args.output, compact(data) if args.targets_only else data)
