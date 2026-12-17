"""Identify the sensor columns by page coordinates on the archived ARPAL inventory."""

import hashlib
import re
from argparse import ArgumentParser
from pathlib import Path
from urllib.request import urlopen

import pymupdf
from records import WRF, compare, read, require

ARCHIVE = "https://www.arpal.liguria.it/files/GARE/2022/Manutenzione_reti/"
REG = "Allegato_2_Anagrafica.pdf"
PLAN = "Allegato_3-Programmi_e_tempi_manutenzione_preventiva.pdf"
LOCAL = "arpal-2022-anagrafica.pdf"
SOURCES = {
    REG: (LOCAL, "3bd061246fbab64092b836cb8a307ef3eaff0939fdbb762d9e5cd265825afa0d"),
    PLAN: (PLAN, "f7d3d380fc98b8362b1f4c2f6d2cdd6f3af0f7d7e4656e4a44f0fa65ea3d76e6"),
}


def access(a, k):
    name, h = SOURCES[k]
    p = a.archive / name
    if not p.exists() and a.get:
        with urlopen(ARCHIVE + k, timeout=60) as src:
            b = src.read(12_000_000)
        require(hashlib.sha256(b).hexdigest() == h, "Check replacement PDF")
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(b)
    require(hashlib.sha256(p.read_bytes()).hexdigest() == h, "Equipment file changed")
    return pymupdf.open(p)


def norm(s):
    return re.sub("[^a-z]", "", s.lower())


def tokens(page):
    return sorted(set(tuple(e[:5]) for e in page.get_text("words")))


def row(w, c):
    return [t for t in w if abs(t[1] - c[1]) < 4]


def find_station(pdf, v):
    for p in (2, 4):
        w = tokens(pdf[p - 1])
        code = v["short_code"]
        r = [t for t in w if t[4] == code and t[0] < 400]
        if not r:
            continue
        require(len(r) == 1, "Station identifier")
        cells = row(w, r[0])
        lo, hi = (363, 565) if p == 2 else (182, 375)
        name = " ".join(s[4] for s in cells if lo < s[0] < hi)
        require(norm(name) == norm(v["name"]), f"Site spelling {name} vs {v['name']}")
        cx = 785 if p == 2 else 540
        raw = [t[4] for t in cells if t[0] >= cx]
        lat, lon, z = int(raw[0]) / 100000, int(raw[1]) / 100000, int(raw[2])
        distance = max(abs(lat - v["latitude"]), abs(lon - v["longitude"]))
        rec = dict(
            site_page=p,
            short_code=code,
            site=name,
            lat=lat,
            lon=lon,
            elevation=z,
            coordinate_match=distance <= 1.0e-5,
            elevation_difference_m=z - v["elevation_m"],
        )
        q = tokens(pdf[p])
        cap = 560 if p == 2 else 485
        loc = [
            t
            for t in q
            if t[0] < cap
            and t[4] == name.split()[0]
            and norm(" ".join(e[4] for e in row(q, t) if e[0] < cap)) == norm(name)
        ]
        require(len(loc) == 1, f"Find unique equipment row for {code}: {len(loc)}")
        equipment = {}
        for column in ("WSP", "WDIR", "WSPS"):
            labels = [t for t in q if t[4] == column]
            require(len(labels) == 1, "Column heading")
            at = (labels[0][0] + labels[0][2]) / 2
            values = [
                int(t[4]) for t in row(q, loc[0]) if abs((t[0] + t[2]) / 2 - at) < 12
            ]
            require(len(values) <= 1, "Duplicate count in sensor table")
            equipment[column] = values[0] if values else 0
        rec.update(equipment_page=p + 1, counts=equipment)
        return rec
    return dict(short_code=v["short_code"], site=v["name"], counts=None)


def evidence(a):
    stations = read(a.project / WRF / "../data/stations.json")["stations"]
    with access(a, REG) as pdf, access(a, PLAN) as programme:
        k = " ".join(pdf[6].get_text().split())
        for s in ("WSP", "FAR202XX", "WSPS", "Anemometro sonico", "WDIR", "FAR305XX"):
            require(s in k, "Sensor key")
        x = " ".join(programme[3].get_text().split())
        require(
            "sostituzione preventiva" in x
            and "anemometrico e gonioanemometrico" in x
            and "anno" in x,
            "Programme text",
        )
        found = {
            k: find_station(pdf, v)
            for k, v in stations.items()
            if v["network"] == "OMIRL"
        }
    require(len(found) == 19, "Station panel")
    for k, row_data in found.items():
        print(k, row_data["site"], row_data["counts"], row_data.get("coordinate_match"))
    compare(
        dict(
            sources=[dict(sha256=h, url=ARCHIVE + n) for n, (_, h) in SOURCES.items()],
            legend_page=7,
            schedule_page=4,
            inventory=found,
        ),
        "equipment",
        a.write,
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("archive", type=Path)
    p.add_argument("--get", action="store_true")
    p.add_argument("--write", action="store_true")
    evidence(p.parse_args())
