"""Generate two same-hour, station-driven neutral winds on the shared coastal mesh."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from pyproj import Proj


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def generate(project, work, day):
    sys.path.insert(0, str(project / "scripts"))
    from solve import setup

    geo = project / "Geography/Basin_Flow"
    audit = (
        project
        / "Climatology/Monthly_Regimes/Neutral_Wind/Station_Check/Low_Wind_Audit/data"
    )
    meta = json.loads((geo / "terrain.json").read_bytes())
    selection = json.loads((audit / "december-native-selection.json").read_bytes())[
        "dates"
    ][day]
    with np.load(geo / "terrain.npz") as topo:
        ground = topo["ground_m"][::2, ::2].astype(float)
    west, south, east, north = meta["bounds_utm32_m"]
    if (
        ground.shape != (131, 122)
        or meta["step_m"] != 500
        or not np.isfinite(ground).all()
        or ground.min() < 0
    ):
        raise ValueError("Unexpected terrain dimensions, orientation or heights")
    source = {
        "terrain_npz_sha256": digest(geo / "terrain.npz"),
        "source": meta["input"],
        "source_receipt_sha256": digest(geo / "terrain.json"),
        "downsample": "Every second vertex of the fixed 500 m DEM grid; existing 400 m Gaussian filter.",
        "minimum_ground_m": float(ground.min()),
        "maximum_ground_m": float(ground.max()),
    }
    speed, angle = selection["mazzucca"]
    lon, lat = 8.28381, 44.38325
    forcing = {
        "station": "1043",
        "name": "Mazzucca",
        "utc": selection["interval_start_utc"],
        "speed_m_s": speed,
        "from_deg": angle,
        "longitude": lon,
        "latitude": lat,
        "reference_height": "10 m assumed, mast height unconfirmed",
        "grid_convergence_deg": Proj("EPSG:32632")
        .get_factors(lon, lat)
        .meridian_convergence,
    }
    config = {
        "ground": ground,
        "receipt": source,
        "bounds": [west, south, east, north],
        "lid_m": 4000.0,
    }
    case = work / ("wind-" + day)
    case.mkdir(parents=True, exist_ok=False)
    other = work / "wind-5"
    setup(
        case,
        121,
        case.name,
        0.3,
        False,
        1100,
        forcing=forcing,
        domain=config,
        shared_mesh=other if day == "8" else None,
        prepare_only=True,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("project", type=Path)
    cli.add_argument("work", type=Path)
    cli.add_argument("day", choices=("5", "8"))
    a = cli.parse_args()
    generate(a.project.resolve(), a.work.resolve(), a.day)
