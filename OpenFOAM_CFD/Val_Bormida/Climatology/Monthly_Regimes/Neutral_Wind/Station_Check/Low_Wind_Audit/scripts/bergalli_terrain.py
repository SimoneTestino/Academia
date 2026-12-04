"""Audit the two terrain rasters and the 500 m mesh at the official Bergalli wind site."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
import rasterio
from rasterio.windows import Window

from bergalli_native_fields import locations

DTM_URL = ("https://geomap.reteunitaria.piemonte.it/ws/taims/rp-01/taimsdtmwcs/wcs_ice_2009_2011_dtm"
           "?service=WCS&version=1.0.0&request=GetCoverage&coverage=DTM&format=GEOTIFF_16"
           "&crs=EPSG%3A32632&bbox=434748.00000%2C4917171.00000%2C442748.00000%2C4925171.00000&width=1600&height=1600")
METADATA = "https://www.geoportale.piemonte.it/geonetwork/auth/api/records/r_piemon:224de2ac-023e-441c-9ae0-ea493b217a8e"


def bilinear(block, fx, fy):
    return float(np.array([1 - fy, fy]) @ block @ np.array([1 - fx, fx]))


def raster_values(path, point, resolution):
    """Pixel-centre interpolation, with optional replay of the solver's Gaussian at the site."""
    with rasterio.open(path) as ds:
        if ds.crs.to_epsg() != 32632 or ds.res != (resolution, resolution) or ds.transform.b or ds.transform.d:
            raise ValueError(f"Unexpected georeferencing: {path.name}")
        col, row = (~ds.transform) * point
        i, j = math.floor(col - .5), math.floor(row - .5)
        fx, fy = col - .5 - i, row - .5 - j
        radius = 10 if resolution == 100 else 0
        pixels = ds.read(1, window=Window(i - radius, j - radius, 2 * radius + 2, 2 * radius + 2), masked=True)
        if pixels.shape != (2 * radius + 2,) * 2 or np.ma.getmaskarray(pixels).any() or not np.isfinite(pixels).all():
            raise ValueError(f"Missing terrain support in {path.name}")
        values = np.asarray(pixels, dtype=float)
        corners = values[radius:radius + 2, radius:radius + 2]
        result = {"pixel_m": resolution, "nodata": ds.nodata, "pixels_examined": pixels.size,
                  "missing_pixels": 0, "nearest_m": round(float(corners[math.floor(row) - j, math.floor(col) - i]), 4),
                  "bilinear_m": round(bilinear(corners, fx, fy), 4)}
        if radius:
            # solve.heights uses a 250 m Gaussian on valid 100 m pixels with scipy's 4-sigma truncation.
            sigma = 250 / resolution
            weights = np.exp(-.5 * (np.arange(-radius, radius + 1) / sigma) ** 2)
            weights /= weights.sum()
            width = 2 * radius + 1
            convolved = np.array([[weights @ values[v:v + width, u:u + width] @ weights
                                   for u in range(2)] for v in range(2)])
            result["after_250m_gaussian_bilinear_m"] = round(bilinear(convolved, fx, fy), 4)
    return result


def mesh_ground(mesh, point):
    if mesh["horizontal_crs"] != "EPSG:32632" or mesh["n"] != 61 or mesh["extent_m"] != 30000:
        raise ValueError("Unexpected exported ground mesh")
    step = mesh["extent_m"] / (mesh["n"] - 1)
    co = [(value - origin) / step for value, origin in zip(point, mesh["origin_utm_m"])]
    i, j = (math.floor(v) for v in co)
    fx, fy = co[0] - i, co[1] - j
    grid = np.asarray(mesh["ground_m"])
    block = grid[j:j+2, i:i+2]
    # The four terrain vertices need not lie on one plane. Check both choices of triangulation.
    a, b = block[0]
    c, d = block[1]
    diag_ad = a * (1 - max(fx, fy)) + b * max(fx - fy, 0) + c * max(fy - fx, 0) + d * min(fx, fy)
    diag_bc = (a * (1 - fx - fy) + fx * b + fy * c) if fx + fy <= 1 else ((1 - fy) * b + (1 - fx) * c + (fx + fy - 1) * d)
    return {"node_spacing_m": step, "south_west_node_index_xy": [i, j],
            "four_ground_nodes_south_to_north_m": block.tolist(), "ground_bilinear_m": round(bilinear(block, fx, fy), 4),
            "ground_diagonal_SW_NE_m": round(float(diag_ad), 4), "ground_diagonal_SE_NW_m": round(float(diag_bc), 4)}


def run(velv, fine, coarse, mesh_file, native_file):
    primary, secondary, geo = locations(velv)
    mesh = json.loads(mesh_file.read_bytes())
    native = json.loads(native_file.read_bytes())
    if native["station_location"] != json.loads(json.dumps(geo)):
        raise ValueError("Wind catalogue and native field sampled at different sites")
    formats = {"source_5m": fine, "solver_input_100m": coarse, "ground_vertices_500m": mesh_file, "native_wind_check": native_file}
    reports = {}
    for key, point in (("primary_projected", primary), ("geographic_feature", secondary)):
        source = raster_values(fine, point, 5)
        terrain = raster_values(coarse, point, 100)
        face = mesh_ground(mesh, point)
        layer = "bilinear_layer_elevation_at_station_m" if key == "primary_projected" else "geographic_point_bilinear_layer_elevation_m"
        elevations = {r[layer] for r in native["rows"]}
        if len(elevations) != 1:
            raise ValueError("The wind cases do not share one terrain layer")
        reports[key] = {"regional_dtm": source, "solver_input_dtm": terrain, "ground_reconstruction": face,
                        "first_velocity_layer_bilinear_m": elevations.pop(),
                        "ground_minus_reported_station_m": round(face["ground_bilinear_m"] - geo["ground_elevation_m_asl"], 4)}
    return {"station": geo, "attribution": "Regione Piemonte ICE 2009–2011 DTM (CC BY 4.0); regional 100 m mosaic by SKEE from Piemonte and Regione Liguria. Dati forniti dall’Agenzia Regionale per la Protezione Ambientale del Piemonte.",
            "fine_raster_request": DTM_URL, "fine_raster_metadata": METADATA,
            "vertical_reference": "Station altitude reported in metres above sea level. The analysed WCS GeoTIFFs have a horizontal CRS and no encoded vertical CRS. No surveyed common vertical datum or correction was assumed.",
            "method": "Each raster has finite, unmasked pixel support. The point estimate is bilinear between four pixel centres; the containing pixel is also reported. Convolution replays the 250 m Gaussian on 100 m data before 500 m node sampling. Ground at the station is interpolated from four actual terrain vertices, separately from interpolation among the overlying velocity cell centres.",
            "sha256": {name: sha256(path.read_bytes()).hexdigest() for name, path in formats.items()}, "sites": reports}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("velv_catalogue", "regional_5m", "solver_dtm_100m", "ground_vertices", "native_results", "out"):
        cli.add_argument(name, type=Path)
    p = cli.parse_args()
    result = run(p.velv_catalogue, p.regional_5m, p.solver_dtm_100m, p.ground_vertices, p.native_results)
    p.out.write_text(json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
