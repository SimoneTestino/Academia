"""Measure station-to-domain separation in the metre-based CRS of each native grid."""
import json
from math import hypot
from pathlib import Path

from pyproj import Transformer

HERE = Path(__file__).resolve().parent
CAIRO = {"1043", "1044", "1187"}


def coverage():
    grids = json.loads((HERE / "grids.json").read_text())
    stations = json.loads((HERE.parents[1] / "data/processed_data/stations.json").read_text())
    result = {}
    for area, grid in grids.items():
        west, south, east, north = grid["bounds"]
        if grid["crs"] != "EPSG:3003" or east <= west or north <= south:
            raise ValueError(f"Check projected coordinates and the grid bounds for {area}")
        project = Transformer.from_crs("EPSG:4326", grid["crs"], always_xy=True)
        for name, lon, lat, site_id, _ in stations:
            if site_id not in CAIRO:
                continue
            x, y = project.transform(lon, lat, errcheck=True)
            metres = hypot(max(west-x, 0, x-east), max(south-y, 0, y-north))
            result.setdefault(name, {})[area] = {"inside_xy": metres == 0,
                                               "distance_to_footprint_m": round(metres)}
    if len(result) != len(CAIRO):
        raise ValueError("Check air station catalogue coverage")
    return result


if __name__ == "__main__":
    print(json.dumps(coverage(), indent=2, sort_keys=True))
