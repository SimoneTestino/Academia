"""Pin public receptor coordinates with alternative locations when source records disagree.

The historical network is used solely to locate cells. Equipment, active dates
and analytes vary. Do not infer the existence of a tracer measurement.
"""

from pathlib import Path
import argparse
import hashlib
import io
import json
from zipfile import ZipFile
import numpy as np
from pyproj import Transformer
import shapefile
from scipy.interpolate import RegularGridInterpolator

NETWORK = {
    "1043": ("S150011", "Mazzucca"),
    "1044": ("S150012", "Bragno"),
    "1187": ("S150014", "Villa Sanguinetti"),
    "1045": ("S180001", "Carcare · Via Nazionale"),
    "1047": ("S230009", "Cengio · Rio Parasacco"),
    "1326": ("S560019", "Savona · Monte San Giorgio"),
    "1041": ("S040007", "Albisola Superiore · Via VIII Maggio"),
    "1048": ("S520003", "Quiliano · Mercato Generale"),
    "1049": ("S560007", "Savona · Corso Ricci"),
    "1050": ("S560018", "Savona · Varaldo"),
    "1051": ("S640009", "Vado Ligure · Via Aurelia"),
    "1052": ("S640015", "Vado Ligure · Via De Litta"),
    "1324": ("S100003", "Bergeggi · Capo Vado"),
}
P = Transformer.from_crs(3003, 32632, always_xy=True)
LL = Transformer.from_crs(32632, 4326, always_xy=True)
XY = Transformer.from_crs(4326, 32632, always_xy=True)


def rcpt(path, url):
    return dict(url=url, sha256=hashlib.sha256(path.read_bytes()).hexdigest())


def locate(e, n):
    i, j = int((e - 380000) // 1000), int((n - 4855000) // 1000)
    if not (1 <= i < 120 and 1 <= j < 129):
        raise ValueError("Site lacks 3 × 3 support")
    lon, lat = LL.transform(e, n)
    return dict(
        utm_m=[round(e, 2), round(n, 2)],
        lonlat=[round(lon, 6), round(lat, 6)],
        cell=[i, j],
        centre_offset_m=round(
            np.hypot(e - (380500 + 1000 * i), n - (4855500 + 1000 * j)), 2
        ),
        nearest_edge_m=round(
            min(e % 1000, n % 1000, 1000 - e % 1000, 1000 - n % 1000), 2
        ),
    )


def build(opas, region, arpa):
    a = {
        r["COD_STAZIONE"]: r
        for r in json.loads(opas.read_text())
        if r["PROVINCIA"] == "Savona"
    }
    if set(a) != set(NETWORK):
        raise ValueError("Review Savona coverage")
    m = json.loads(arpa.read_text())
    if m["codice_istat_comune"] != "004201" or m["progr_punto_com"] != 800:
        raise ValueError("Wrong receptor")
    (s,) = [
        r
        for r in m["records"]
        if r["data_fine"] is None and r["codice_eoi"] == "IT1519A"
    ]
    with ZipFile(region) as z:
        if b"Monte_Mario_Italy_1" not in z.read("rqa_ubicazioni_aa.prj"):
            raise ValueError("Check CRS")
        r = shapefile.Reader(
            **{
                k: io.BytesIO(z.read("rqa_ubicazioni_aa." + k))
                for k in ("shp", "dbf", "shx")
            },
            encoding="latin1",
        )
        regional = {}
        for x in r.iterShapeRecords():
            v = x.record.as_dict()
            if v["cod_ubic"] not in [u[0] for u in NETWORK.values()]:
                continue
            u, vv = x.shape.points[0]
            np.testing.assert_array_equal([v["longit"], v["latit"]], [u, vv])
            regional.setdefault(v["cod_ubic"], set()).add((u, vv))
    sites = []
    for k, (other, name) in NETWORK.items():
        xy = list(map(float, (a[k]["COORDINATE_EGB"], a[k]["COORDINATE_NGB"])))
        (xy2,) = regional[other]
        pos = locate(*P.transform(*xy))
        alt = locate(*P.transform(*xy2))
        sites.append(
            dict(
                id=k,
                name=name,
                kind="air",
                opas_gb_m=xy,
                regional_id=other,
                regional_gb_m=list(xy2),
                main=pos,
                alternative=alt,
                address_difference_m=round(
                    float(np.linalg.norm(np.subtract(xy, xy2))), 2
                ),
                cell_changed=pos["cell"] != alt["cell"],
                source="https://opas.isprambiente.it/str_dataview_station/" + k,
            )
        )
    m1 = locate(*XY.transform(s["longitudine"], s["latitudine"]))
    m2 = locate(s["utm_x"], s["utm_y"])
    sites.append(
        dict(
            id="IT1519A",
            name="Saliceto · Moizo",
            kind="air",
            main=m1,
            alternative=m2,
            address_difference_m=round(
                float(np.linalg.norm(np.subtract(m1["utm_m"], m2["utm_m"]))), 2
            ),
            cell_changed=m1["cell"] != m2["cell"],
            source="https://webgis.arpa.piemonte.it/qualita_aria_webapp/dati_anagrafici/index.php?NUMCODICE=004201-800",
        )
    )
    sites.append(
        dict(
            id="ME00045",
            name="Savona · Istituto Nautico",
            kind="weather",
            main=locate(*XY.transform(8.48305, 44.30620)),
            source="../WRF/Network/data/stations.json",
        )
    )
    return dict(
        inputs=[
            rcpt(opas, "https://opas.isprambiente.it/ws/rete_monitoraggio.json"),
            rcpt(region, "https://dati.regione.liguria.it/dataset/ds-659"),
            rcpt(
                arpa,
                "https://aria.ambiente.piemonte.it/ariaweb/awws/airdbService/stations/004201.800",
            ),
        ],
        mapping="EPSG:3003 (OPAS, comparison with regional annual-site geometry) to EPSG:32632. Saliceto uses published longitude and latitude. Its alternative treats the UTM fields as 32N on WGS84 for sensitivity only. Zero-based west / south indices.",
        sites=sites,
    )


def extract(project, registry, case, work):
    with np.load(project / "Transport/Coastal_December/data/mesh.npz") as mesh:
        x, y = mesh["x_m"], mesh["y_m"]
        np.testing.assert_allclose(mesh["thickness_m"][..., 0], 20, atol=0.01, rtol=0.0)
    h = case["hours"]
    cells = registry["sites"]
    responses = []
    raw = []
    for t in h:
        key = t["utc"][8:13].replace("T", "-")
        path = work / case["id"] / (key + ".surface.npz")
        with np.load(path) as a:
            for k in ["mean", "end"]:
                if a[k].shape != (130, 121) or not np.isfinite(a[k]).all():
                    raise ValueError("Invalid sample plane")
            raw.append([a["mean"], a["end"]])
        for fixed, site in zip(
            t["mean"]["cells_s_m3"], [*cells[:3], cells[-1]], strict=True
        ):
            i, j = site["main"]["cell"]
            if fixed["cell"] != [i, j] or fixed["name"] != site["name"]:
                raise ValueError("Station mismatch")
            patch = raw[-1][0][j - 1 : j + 2, i - 1 : i + 2]
            np.testing.assert_allclose(
                [fixed["value"], fixed["low"], fixed["high"]],
                [patch[1, 1], patch.min(), patch.max()],
                rtol=5.0e-13,
                atol=0.0,
            )
    fields = np.array(raw) * 1.0e6
    f = RegularGridInterpolator((y, x), fields[:, 0].transpose(1, 2, 0))
    for station in cells:
        i, j = station["main"]["cell"]
        u, v = station.get("alternative", station["main"])["cell"]
        e, n = station["main"]["utm_m"]
        z = fields[:, 0, j, i]
        patch = fields[:, 0, j - 1 : j + 2, i - 1 : i + 2].mean(axis=0)
        estimate = f([[n, e]])[0]
        np.testing.assert_allclose(z.mean(), patch[1, 1], atol=1.0e-28)
        test = fields[:, 0, v, u]
        responses.append(
            dict(
                id=station["id"],
                mean=z.mean(),
                peak=z.max(),
                hourly=z.tolist(),
                peak_utc=h[int(z.argmax())]["utc"],
                mean_range=[patch.min(), patch.max()],
                nine_means_south_to_north=patch.tolist(),
                at_alternative=test.mean(),
                bilinear=estimate.mean(),
                avg_of_hour_ends=fields[:, 1, j, i].mean(),
                distance_km=float(
                    np.linalg.norm(np.subtract([e, n], case["source_xy_m"])) / 1000
                ),
            )
        )
    return responses


def summarise(project, registry, folder, work, cases):
    output = {}
    for ck in cases:
        for day in (5, 8):
            for site in ("ferrania", "cengio"):
                name = f"{day}-{site}-{ck}-60"
                case = json.loads((folder / "runs" / (name + ".json")).read_text())
                if case["id"] != name or len(case["hours"]) != 12:
                    raise ValueError("Incomplete series")
                output[name] = extract(project, registry, case, work)
    paired = {}
    for ck in cases:
        for day in (5, 8):
            comparison = []
            for f, c in zip(
                *(output[f"{day}-{s}-{ck}-60"] for s in ("ferrania", "cengio")),
                strict=True,
            ):
                if f["id"] != c["id"]:
                    raise ValueError("Mismatched receptor address")
                diff = np.array(c["nine_means_south_to_north"]) - np.array(
                    f["nine_means_south_to_north"]
                )
                np.testing.assert_allclose(
                    diff[1, 1], c["mean"] - f["mean"], atol=1.0e-14
                )
                direction = np.sign(diff[1, 1])
                match = (
                    int((np.sign(diff) == direction).sum()) if direction != 0 else None
                )
                comparison.append(
                    dict(
                        id=f["id"],
                        cengio_minus_ferrania=float(diff[1, 1]),
                        difference_at_same_neighbour=diff.tolist(),
                        cells_sharing_central_sign=match,
                        alternative_difference=c["at_alternative"]
                        - f["at_alternative"],
                        bilinear_difference=c["bilinear"] - f["bilinear"],
                    )
                )
            paired[f"{day}-{ck}"] = comparison
    return dict(
        unit="µg/m³ per g/s passive tracer",
        support="1 km cells in lowest 20 m AGL, 12 consecutive hourly means. Range of 9 cell means in 3 × 3 neighbourhood. Peaks are 1-hour values. Signed near-zero values retained for audit.",
        comparison="Cengio minus Ferrania at each same physical grid cell. Signs in adjoining cells describe local spatial support, not nine independent replicates or probabilities. Near-zero differences should not be ranked.",
        cases=output,
        paired=paired,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--locate", nargs=3, type=Path, metavar=("OPAS", "RQA", "ARPA"))
    p.add_argument("--extract", nargs=2, type=Path, metavar=("PROJECT", "WORK"))
    p.add_argument(
        "--variants",
        nargs="+",
        default=[
            "tag",
            "stationary_tag",
            "pbl_tag",
            "icon_levels_tag",
            "pbl_elevated_tag",
        ],
    )
    a = p.parse_args()
    reg = a.out / "stations.json"
    if a.locate:
        d = build(*a.locate)
        reg.write_text(
            json.dumps(d, ensure_ascii=False, allow_nan=False, indent=2) + "\n"
        )
        print(
            [
                (r["name"], r["address_difference_m"])
                for r in d["sites"]
                if r.get("cell_changed")
            ]
        )
    if a.extract:
        d = summarise(
            a.extract[0], json.loads(reg.read_text()), a.out, a.extract[1], a.variants
        )
        (a.out / "surface-response.json").write_text(
            json.dumps(d, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
            + "\n"
        )
