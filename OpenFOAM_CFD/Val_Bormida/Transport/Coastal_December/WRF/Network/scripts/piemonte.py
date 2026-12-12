"""Read the seven-day Arpa Piemonte graph feeds as UTC point observations."""
import argparse
from collections import Counter
import math
from pathlib import Path

from network import API, BOUNDS, PIE, SITES, SOURCES, STEPS, TARGET
from network import TRANSFORM, cached, digest, location, pair, read, save

GUIDE = ("https://www.arpa.piemonte.it/rischi_naturali/document/"
         "Guida_alla_lettura_dei_dati_dati_in_tempo_reale.pdf")
PREFIX = "PIE-"


def valid(row):
    """Use only the unambiguous OK/0 subset. Never interpret null as calm."""
    if row is None or row["valid_type"] != "OK" or row["flag_type"] != "0":
        return None
    value = row["value"]
    return value if value is not None and math.isfinite(value) else None


def load_feed(cache, code, name, feature):
    filename = code + (".geojson" if name == "velv" else ".dirv.geojson")
    url = PIE + name + "/" + code + ".geojson"
    path = cached(cache / filename, url)
    feed = read(path)
    prop = feed["properties"]
    if (prop["sensor"] != code or feature["geometry"] != feed["geometry"]
            or prop["units_sym"] != ("m/s" if name == "velv" else "°")):
        raise ValueError("Check geometry, sensor and units on " + name + " " + code)
    records = prop[name]
    if not records:
        raise ValueError("No observations in feed")
    summary = dict(source=url, sha256=digest(path), first=min(records), last=max(records),
                   sensor_altitude=prop["sensor_altitude"])
    return records, summary


def flag(row):
    return "absent" if row is None else row["valid_type"] + "/" + row["flag_type"]


def build(cache):
    cache.mkdir(parents=True, exist_ok=True)
    for name in ("velv", "idir", "pieanag"):
        cached(cache / name, SOURCES[name])
    registry = {}
    for prop in read(cache / "pieanag"):
        key = prop["codice_istat_comune"] + str(prop["progr_punto_com"])
        registry.setdefault(key, []).append(prop["station_code"])
    bearings = {f["properties"]["sensor"] for f in read(cache / "idir")["features"]}
    stations = {}
    for f in read(cache / "velv")["features"]:
        lon, lat, elevation = f["geometry"]["coordinates"]
        loc = location(lon, lat, elevation)
        if not loc:
            continue
        p = f["properties"]
        code = p["sensor"]
        if code not in bearings or PREFIX + code in stations:
            raise ValueError("Check station overlap at " + code)
        api_code, = registry[code]
        a = cached(cache / ("wind-" + api_code + ".json"),
                   API + "data_pie?station_code=" + api_code + "&page_size=2000")
        rows = read(a)["data"]
        if any(x["station_code"] != api_code for x in rows):
            raise ValueError("Ambiguous API station")
        speed, vmeta = load_feed(cache, code, "velv", f)
        bearing, dmeta = load_feed(cache, code, "dirv", f)
        hours, counts, zeros = {}, Counter(), {}
        for t in STEPS:
            label = t.isoformat(timespec="minutes")
            v, d = speed.get(label), bearing.get(label)
            counts[flag(v)] += 1
            s, direction = valid(v), valid(d)
            if flag(v) in ("VSD/0", "VTA/0") and v["value"] == 0:
                zeros[t.isoformat() + "Z"] = flag(v)
            if s is not None and s < 0:
                raise ValueError("Negative wind speed")
            # In contrast to OMIRL code 0, Piemonte explicitly defines 0° as north.
            hours[t.isoformat() + "Z"] = dict(**pair(s, 360 if direction == 0 else direction),
                                              speed_flag=flag(v), direction_flag=flag(d))
        utm = (p["utm_x_wgs84"], p["utm_y_wgs84"])
        offset = math.dist(utm, TRANSFORM(lon, lat))
        if offset > 25 or elevation != p["quote"]:
            raise ValueError("Review discrepancy in geographic and projected metadata")
        hm, hd = vmeta["sensor_altitude"], dmeta["sensor_altitude"]
        stations[PREFIX + code] = dict(
            name=p["name"], municipality=p["municipality"], network="Arpa Piemonte",
            **loc, anemometer_height_m=hm, direction_height_m=hd,
            eligible=hm == hd == 10, hours=hours, speed_flags=counts, flagged_zero_utc=zeros,
            metadata=dict(velv=vmeta, dirv=dmeta, utm_crosscheck_m=round(offset, 3),
                          alternate_api_code=api_code, alternate_api_sha256=digest(a),
                          alternate_api_first=min((x["date"] for x in rows), default=None)))
    return dict(crs="EPSG:32632", pilot_sites_m=SITES, bounds_m=BOUNDS, radius_m=50000,
                interval="UTC point sample at hour mark", targets=TARGET, guide=GUIDE,
                providers={k: {"url": SOURCES[k], "sha256": digest(cache / k)}
                           for k in ("velv", "idir", "pieanag")},
                stations=stations)


def compact(data):
    """Preserve just the valid points needed to replay the rolling-window scores."""
    result = dict(data, stations={})
    for code, row in data["stations"].items():
        extra = {t: [v["speed_m_s"], v["from_deg"]] for t, v in row["hours"].items()
                 if row["eligible"] and t not in TARGET and v["speed_m_s"] is not None}
        result["stations"][code] = dict(row, hours={t: row["hours"][t] for t in TARGET},
                                        other_valid_utc_m_s_from_deg=extra)
    return result


def expanded(data):
    """Retain the leading and invalid gaps on replay without inserting calm hours."""
    for row in data["stations"].values():
        if "other_valid_utc_m_s_from_deg" in row:
            extra = row.pop("other_valid_utc_m_s_from_deg")
            for step in STEPS:
                key = step.isoformat() + "Z"
                row["hours"].setdefault(key, pair(*extra.get(key, (None, None))))
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--compact", action="store_true")
    args = parser.parse_args()
    data = build(args.cache)
    if not any(row["hours"][TARGET[1]]["speed_m_s"] is not None for row in data["stations"].values()):
        raise ValueError("The live feed no longer covers 8 December, use the archived point extract")
    save(args.output, compact(data) if args.compact else data)
