"""Compare original neutral OpenFOAM fields with independent end-of-hour Bergalli readings."""
import argparse
from datetime import datetime, timedelta
from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import mean

from bergalli_2024 import load_product


VELV = "https://www.arpa.piemonte.it/rischi_naturali/data/tr/velv/velv.geojson"


def locations(catalogue):
    """Use the VELV feature for this anemometer; the historical CSV leaves its UTM datum unspecified."""
    from pyproj import Transformer
    rows = [f for f in json.loads(catalogue.read_bytes())["features"] if f["properties"]["sensor"] == "004201900"]
    if len(rows) != 1 or rows[0]["properties"]["name"].upper() != "BERGALLI":
        raise ValueError("Unique Bergalli wind sensor required")
    feature = rows[0]
    prop = feature["properties"]
    lon, lat, ground = feature["geometry"]["coordinates"]
    if ground != prop["quote"] or feature["geometry"]["type"] != "Point":
        raise ValueError("Inconsistent station geometry")
    xy = (float(prop["utm_x_wgs84"]), float(prop["utm_y_wgs84"]))
    degrees_xy = Transformer.from_crs(4326, 32632, always_xy=True).transform(lon, lat)
    return xy, degrees_xy, {"source": VELV, "sha256": sha256(catalogue.read_bytes()).hexdigest(),
        "sensor": prop["sensor"], "ground_elevation_m_asl": ground, "primary_wgs84_utm32n_m": xy,
        "wgs84_feature_lon_lat_degrees": [lon, lat], "feature_as_utm32n_m": [round(c, 4) for c in degrees_xy],
        "distance_between_catalogue_representations_m": round(math.dist(xy, degrees_xy), 3),
        "historical_csv_utm_unlabelled_datum_m": [434957, 4917579],
        "offset_if_csv_were_incorrectly_assumed_utm32n_wgs84_m": round(math.dist(xy, (434957, 4917579)), 3)}


def first_layer(path, grid):
    """Read the first terrain-following layer of an ASCII OpenFOAM volVectorField."""
    nx, ny, nz = grid
    with path.open() as stream:
        for line in stream:
            if line.split() == ["internalField", "nonuniform", "List<vector>"]:
                break
        else:
            raise ValueError(f"Missing vector field in {path}")
        if int(next(stream)) != nx * ny * nz or next(stream).strip() != "(":
            raise ValueError(f"Inconsistent field size in {path}")
        vectors = []
        for _ in range(nx * ny):
            line = next(stream).strip()
            xyz = tuple(map(float, line.strip("()").split()))
            if not (line.startswith("(") and line.endswith(")") and len(xyz) == 3 and all(map(math.isfinite, xyz))):
                raise ValueError(f"Invalid vector in {path}")
            vectors.append(xyz)
    return vectors


def interpolate_first_layer(centres, velocity, target, grid, cell_spacing):
    """Interpolate components on the terrain-following surface at the UTM point."""
    nx, ny, _ = grid
    x, y = target
    i, j = (math.floor(c / cell_spacing - .5) for c in target)
    if not (0 <= i < nx - 1 and 0 <= j < ny - 1):
        raise ValueError("No complete interpolation stencil around the site")
    cells = [j * nx + i, j * nx + i + 1, (j + 1) * nx + i, (j + 1) * nx + i + 1]
    a, b, c, d = (centres[k] for k in cells)
    s, t = x / cell_spacing - i - .5, y / cell_spacing - j - .5
    for _ in range(8):
        weights = ((1 - s) * (1 - t), s * (1 - t), (1 - s) * t, s * t)
        xyz = [sum(w * centres[k][axis] for w, k in zip(weights, cells)) for axis in range(3)]
        rx, ry = xyz[0] - x, xyz[1] - y
        if math.hypot(rx, ry) < 1e-6:
            break
        ds = [(1 - t) * (b[q] - a[q]) + t * (d[q] - c[q]) for q in range(2)]
        dt = [(1 - s) * (c[q] - a[q]) + s * (d[q] - b[q]) for q in range(2)]
        det = ds[0] * dt[1] - dt[0] * ds[1]
        if abs(det) < 1e-12:
            raise ValueError("Singular terrain grid at station")
        s -= (dt[1] * rx - dt[0] * ry) / det
        t -= (ds[0] * ry - ds[1] * rx) / det
    else:
        raise ValueError("Interpolation did not reach the station coordinates")
    if min(weights) < 0:
        raise ValueError("Interpolated point lies outside its four cell centres")
    u, v = (sum(w * velocity[k][axis] for w, k in zip(weights, cells)) for axis in range(2))
    return math.hypot(u, v), xyz[2]


def compare(runs, index, observations, catalogue):
    from pyproj import Proj, Transformer

    (x, y), second_xy, geo = locations(catalogue)
    lon, lat = Transformer.from_crs(32632, 4326, always_xy=True).transform(x, y)
    convergence = Proj("EPSG:32632").get_factors(lon, lat).meridian_convergence
    series, source, _ = load_product(observations)
    rows = []
    for case in json.loads(index.read_bytes())["cases"]:
        start = datetime.strptime(case["utc_start"], "%Y-%m-%dT%H:%MZ")
        if start.year != 2024:
            continue
        directory = runs / case["id"]
        cfg = json.loads((directory / "input.json").read_bytes())
        forcing = cfg["forcing"]
        if (forcing["station"] != "ME00200" or forcing["utc"] != case["utc_start"]
                or cfg["grid"] != [60, 60, 13] or cfg["cell_m"] != 500):
            raise ValueError(f"Unexpected forcing or grid for {case['id']}")
        u_path, c_path = (directory / "1300" / name for name in ("U", "C"))
        digest = sha256(u_path.read_bytes()).hexdigest()
        if digest != case["velocity_sha256"]:
            raise ValueError(f"Velocity field differs from archived case {case['id']}")
        west, south, east, north = cfg["bounds_m"]
        if not (west <= x < east and south <= y < north):
            raise ValueError("Station outside the solved domain")
        centres = first_layer(c_path, cfg["grid"])
        distances = [math.hypot(west + cx - x, south + cy - y) for cx, cy, _ in centres]
        cell = min(range(len(distances)), key=distances.__getitem__)
        velocity = first_layer(u_path, cfg["grid"])
        u, v, _ = velocity[cell]
        same_xy, layer_z = interpolate_first_layer(centres, velocity, (x - west, y - south), cfg["grid"], cfg["cell_m"])
        second_speed, second_z = interpolate_first_layer(centres, velocity, (second_xy[0] - west, second_xy[1] - south), cfg["grid"], cfg["cell_m"])
        alternate_cell = min(range(len(distances)), key=lambda k: math.hypot(west + centres[k][0] - second_xy[0], south + centres[k][1] - second_xy[1]))
        end = start + timedelta(hours=1)
        rows.append({"case": case["id"], "interval_start_utc": case["utc_start"],
                     "sample_end_utc": end.strftime("%Y-%m-%dT%H:%MZ"),
                     "bergalli_end_m_s": series["speed"].get(end),
                     "bergalli_start_sensitivity_m_s": series["speed"].get(start),
                     "bergalli_end_from_deg": series["direction"].get(end),
                     "bergalli_start_sensitivity_from_deg": series["direction"].get(start),
                     "native_from_deg": round((math.degrees(math.atan2(-u, -v)) + convergence) % 360, 6)
                                        if math.hypot(u, v) > 0 else None,
                     "native_model_m_s": round(math.hypot(u, v), 6),
                     "bilinear_model_m_s": round(same_xy, 6),
                     "geographic_point_bilinear_model_m_s": round(second_speed, 6),
                     "geographic_point_bilinear_layer_elevation_m": round(second_z, 3),
                     "geographic_point_nearest_cell_index": alternate_cell,
                     "bilinear_layer_elevation_at_station_m": round(layer_z, 3),
                     "raw_pass_m_s": forcing["speed_m_s"], "nearest_cell_index": cell,
                     "horizontal_offset_m": round(distances[cell], 3),
                     "cell_centre_elevation_m": round(centres[cell][2], 3),
                     "field_sha256": digest, "centres_sha256": sha256(c_path.read_bytes()).hexdigest()})
    scores = {}
    for observed in ("bergalli_end_m_s", "bergalli_start_sensitivity_m_s"):
        paired = [r for r in rows if r[observed] is not None]
        scores[observed] = {}
        for method in ("native_model_m_s", "bilinear_model_m_s", "geographic_point_bilinear_model_m_s", "raw_pass_m_s"):
            errors = [r[method] - r[observed] for r in paired]
            scores[observed][method] = {"n": len(errors), "bias_m_s": round(mean(errors), 4) if errors else None,
                                       "mae_m_s": round(mean(map(abs, errors)), 4) if errors else None,
                                       "higher_than_observed": sum(e > 0 for e in errors)}
    return {"attribution": "Dati forniti dall’Agenzia Regionale per la Protezione Ambientale del Piemonte",
            "method": "All original solved catalogue intervals beginning in 2024. Unmodified Cadibona-forced steady neutral horizontal speed from the nearest first-layer cell (nominal 10 m above model terrain). Bergalli: instrument on a 10 m support, regular instantaneous measurement at the UTC right endpoint. The sensitivity interpolates both horizontal components bilinearly at the actual station coordinates on the same layer. Left endpoint reported separately. Both clocks are single samples, not hourly means.",
            "scope": "Independent station, hours previously selected using Dego regimes. Descriptive cases only. The pass observation is the unmodified baseline. No scaling, refitting or new solver runs.",
            "station_location": geo, "catalogue_sha256": sha256(index.read_bytes()).hexdigest(),
            "direction_csv_sha256": source["direction"]["source_sha256"],
            "grid_meridian_convergence_deg": convergence,
            "speed_csv_sha256": source["speed"]["source_sha256"], "rows": rows, "scores": scores}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for arg in ("runs", "index", "observations", "velv_catalogue", "output"):
        cli.add_argument(arg, type=Path)
    args = cli.parse_args()
    result = compare(args.runs, args.index, args.observations, args.velv_catalogue)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False, ensure_ascii=False) + "\n")
