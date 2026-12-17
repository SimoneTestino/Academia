"""Survey native terrain at instruments and study coordinates. No raster redistribution."""

import argparse
import hashlib
import json
import math
import subprocess
import tempfile
import time
from pathlib import Path
from urllib.parse import urlencode

import numpy as np
import rasterio
from pyproj import Transformer

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data"
SERVICES = {
    "piedmont": (
        "https://geomap.reteunitaria.piemonte.it/ws/taims/rp-01/taimsdtmwcs/wcs_ice_2009_2011_dtm",
        "DTM",
        32632,
        "GEOTIFF_16",
        290748.0,
        5165171.0,
    ),
    "liguria": (
        "https://geoservizi.regione.liguria.it/geoserver/M2056/wcs",
        "M2056:L6952",
        3003,
        "GeoTIFF",
        1379054.19189,
        4947084.40548,
    ),
}
N = 408
PIXEL = 5


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_text())


def content(path, obj, write):
    raw = (
        json.dumps(obj, sort_keys=True, allow_nan=False, indent=2, ensure_ascii=False)
        + "\n"
    )
    if write:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(raw)
    if path.read_text() != raw:
        raise ValueError(f"Cannot verify {path.name}")


def points(geography, air, coastal):
    for group, record in read(geography).items():
        for key, station in record["locations"].items():
            yield (
                key,
                group,
                station["name"],
                station["x"],
                station["y"],
                station["elevation_m"],
                station["ground_m"],
            )
    for station in read(air)["sites"]:
        if station["id"] not in ("1043", "ME00045"):
            yield (
                station["id"],
                "air",
                station["name"],
                *station["main"]["utm_m"],
                None,
                None,
            )
    for site in ("ferrania", "cengio"):
        one, two = [
            read(coastal / f"{day}-{site}-wrf.json")["source_xy_m"] for day in (5, 8)
        ]
        if one != two:
            raise ValueError("Different source locations")
        yield site, "scenario", site.capitalize(), *one, None, None


def grid(x, y, region):
    url, layer, crs, fmt, ox, oy = SERVICES[region]
    tr = Transformer.from_crs(32632, crs, always_xy=True)
    u, v = tr.transform(x, y)
    west = ox + PIXEL * (math.floor((u - ox) / PIXEL) - N // 2)
    south = oy + PIXEL * (math.floor((v - oy) / PIXEL) - N // 2)
    bounds = [west, south, west + PIXEL * N, south + PIXEL * N]
    url += "?" + urlencode(
        dict(
            service="WCS",
            version="1.0.0",
            request="GetCoverage",
            coverage=layer,
            format=fmt,
            crs=f"EPSG:{crs}",
            bbox=",".join(f"{v:.5f}" for v in bounds),
            width=N,
            height=N,
        )
    )
    return crs, bounds, url


def raster(directory, key, x, y, region, fetch):
    path = directory / (key + ".tif")
    crs, bounds, url = grid(x, y, region)
    if not path.exists():
        if not fetch:
            raise FileNotFoundError(path)
        directory.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=directory) as tmp:
            p = Path(tmp) / "tile.tif"
            subprocess.run(
                [
                    "curl",
                    "--fail",
                    "--location",
                    "--silent",
                    "--show-error",
                    "--retry",
                    "2",
                    "--max-time",
                    "90",
                    "--output",
                    str(p),
                    "--",
                    url,
                ],
                check=True,
            )
            with rasterio.open(p) as d:
                if d.shape != (N, N) or d.crs.to_epsg() != crs or d.nodata is None:
                    raise ValueError(f"Unexpected WCS grid for {key}")
            p.replace(path)
        time.sleep(0.4)
    with rasterio.open(path) as d:
        if (
            d.crs.to_epsg() != crs
            or d.shape != (N, N)
            or d.count != 1
            or max(abs(a - b) for a, b in zip(d.bounds, bounds)) > 0.02
            or d.nodata is None
            or abs(d.transform.a - 5) > 0.0001
            or abs(d.transform.e + 5) > 0.0001
            or d.transform.b
            or d.transform.d
        ):
            raise ValueError(f"Unexpected WCS grid for {key}")
        z = d.read(1, masked=True).astype("float64").filled(np.nan)
        if not np.any(np.isfinite(z)) or np.nanmin(z) < -80 or np.nanmax(z) > 3500:
            raise ValueError(f"Unexpected terrain range for {key}")
        e, n = np.meshgrid(
            d.bounds.left + PIXEL * (0.5 + np.arange(N)),
            d.bounds.top - PIXEL * (0.5 + np.arange(N)),
        )
    east, north = Transformer.from_crs(crs, 32632, always_xy=True).transform(e, n)
    return (
        z,
        east - x,
        north - y,
        dict(sha256=digest(path), url=url, epsg=crs, nodata=int(np.isnan(z).sum())),
    )


def measure(z, dx, dy):
    radius = np.hypot(dx, dy)
    direction = (np.floor((np.rad2deg(np.arctan2(dx, dy)) + 11.25) / 22.5) % 16).astype(
        int
    )
    nearest = np.unravel_index(radius.argmin(), radius.shape)
    valid = np.isfinite(z)

    def ring(mask):
        s = z[mask & valid]
        return dict(
            coverage=round(s.size / int(mask.sum()), 5),
            mean_m=round(float(s.mean()), 3) if s.size else None,
            std_m=round(float(s.std()), 3) if s.size else None,
        )

    def dec(n):
        return round(float(n), 4) if np.isfinite(n) else None

    centre = dec(z[nearest])
    small = ring(radius <= 25)
    whole = ring(radius <= 1000)
    base = small["mean_m"] if small["coverage"] >= 0.75 else None
    relative = (
        dec(base - whole["mean_m"])
        if base is not None and whole["coverage"] >= 0.75
        else None
    )
    # Positive angle denotes higher terrain upstream of the instrument site.
    slopes = []
    for i in range(16):
        choice = (direction == i) & (radius <= 1000) & (radius >= 100)
        fraction = int((choice & valid).sum()) / int(choice.sum())
        angle = None
        if fraction >= 0.75 and base is not None:
            mask = choice & valid
            angle = dec(np.rad2deg(np.arctan2(z[mask] - base, radius[mask])).mean())
        slopes.append(dict(coverage=round(fraction, 5), mean_deg=angle))
    return dict(
        centre_m=centre,
        offset_m=dec(radius[nearest]),
        local25=small,
        local1000=whole,
        relative_m=relative,
        sectors=slopes,
    )


def ground(mesh, x, y):
    # Bilinear interpolation of the terrain corners at the query position.
    q = []
    for name, value in [("x_m", x), ("y_m", y)]:
        axis = mesh[name]
        if not np.allclose(np.diff(axis), 1000):
            raise ValueError(name)
        u = (value - axis[0]) / 1000 + 0.5
        i = math.floor(u)
        if i < 0 or i >= len(axis):
            raise ValueError("Location outside flow grid")
        q.append((i, u - i))
    (i, a), (j, b) = q
    g = mesh["ground_m"][j : j + 2, i : i + 2]
    return (np.array([1 - b, b]) @ g @ np.array([1 - a, a])).item()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coastal", type=Path, help="Transport/Coastal_December")
    parser.add_argument("cache", type=Path)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--only", nargs="+")
    opts = parser.parse_args()
    geo = ROOT.parent / "data/geography.json"
    air = ROOT.parents[1] / "data/stations.json"
    coast = opts.coastal / "data"
    mesh = coast / "mesh.npz"
    inventory = {}
    with np.load(mesh) as g:
        for key, group, name, x, y, elevation, reference in points(geo, air, coast):
            if opts.only and key not in opts.only:
                continue
            region = (
                "piedmont" if group == "piedmont" or key == "IT1519A" else "liguria"
            )
            nodes = ground(g, x, y)
            z, e, n, source = raster(opts.cache, key, x, y, region, opts.fetch)
            result = measure(z, e, n)
            if key in inventory or result["offset_m"] > 3.6:
                raise ValueError(key)
            inventory[key] = dict(
                group=group,
                name=name,
                utm32_m=[x, y],
                provider=region,
                registered_m=elevation,
                terrain=source,
                flow_corners_m=round(nodes, 4),
                flow_station_m=reference,
                **result,
            )
            print(
                key,
                name,
                result["centre_m"],
                result["local1000"]["coverage"],
                elevation,
                round(nodes, 1),
                round(reference, 1) if reference else None,
                flush=True,
            )
    if opts.only:
        return
    if len(inventory) != 43:
        raise ValueError("Missing survey position")
    content(
        OUT / "terrain.json",
        dict(
            geography_sha256=digest(geo),
            mesh_sha256=digest(mesh),
            stations_sha256=digest(air),
            bounds="EPSG:32632, nearest native centre, distances in metres, mean slope 100–1000 m from local 25 m mean, bearings 0° to 337.5° clockwise from grid north, no fill",
            sites=inventory,
        ),
        opts.write,
    )


if __name__ == "__main__":
    main()
