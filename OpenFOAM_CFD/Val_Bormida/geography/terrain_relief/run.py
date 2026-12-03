"""Fetch the two public, content-pinned inputs and reproduce the scene geometry audit."""

import argparse
import hashlib
import json
from pathlib import Path
import urllib.request

import numpy as np

from mesh import readback, write_mesh
from relief import audit, refined, sampled_axis


BASE = "https://colivingliguria.pages.dev/data/environment/"
INPUTS = {
    "quality-wide-terrain.json": "09ca7a9eb75aaa92d6d634c90a2fff6ecf85adb5f2a8da73624ff8128f483619",
    "quality-wide-relief.bin": "49593ae4ed8bdac34cfab2c5e3144ac160feec66aeb763241275aae873931f3c",
}


def source_bytes(folder, filename, download):
    path = folder / filename
    if download and not path.exists():
        request = urllib.request.Request(
            BASE + filename,
            headers={
                "User-Agent": "ValBormida-TerrainRelief/1.0 (+https://github.com/SimoneTestino/Academia)"
            },
        )
        with urllib.request.urlopen(request, timeout=60) as response:
            data = response.read()
        if hashlib.sha256(data).hexdigest() != INPUTS[filename]:
            raise ValueError(
                f"{filename} on the public server has changed since this edition."
            )
        path.write_bytes(data)
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != INPUTS[filename]:
        raise ValueError(f"Local bytes do not match the edition for {filename}.")
    return data


def run(folder, output, download):
    output.mkdir(parents=True, exist_ok=True)
    if download:
        folder.mkdir(parents=True, exist_ok=True)
    meta = json.loads(source_bytes(folder, "quality-wide-terrain.json", download))
    raw = source_bytes(folder, "quality-wide-relief.bin", download)
    grid = np.frombuffer(raw, dtype="<i2").reshape(meta["rows"], meta["cols"])
    assert meta["crs"] == "EPSG:32632" and not np.any(grid == meta["nodata"])
    step = meta["step_m"]
    bounds = meta["bounds_utm_m"]
    west, south, east, north = bounds
    rows, cols = grid.shape
    assert (cols - 1) * step == east - west and (rows - 1) * step == north - south
    points = meta["points"]
    xs = [p["easting_m"] - west for p in points]
    ys = [north - p["northing_m"] for p in points]
    coarse_x = np.array(sampled_axis(cols, step, min(xs), max(xs)))
    coarse_y = np.array(sampled_axis(rows, step, min(ys), max(ys)))
    fine_x = refined(coarse_x, 500 // step)
    fine_y = refined(coarse_y, 500 // step)

    result = {
        "input_sha256": INPUTS,
        "extent_utm_m": bounds,
        "vertical_reference": meta["vertical_reference"],
        "source_spacing_m": step,
        "residual": "triangular face minus 100 m DSM node in metres",
        "1000m": audit(grid, coarse_x, coarse_y, bounds, step, points),
        "500m": audit(grid, fine_x, fine_y, bounds, step, points),
    }
    asset = output / "val-bormida-terrain-500m.glb"
    write_mesh(asset, grid, fine_x, fine_y, bounds, step)
    result["glb"] = readback(asset, grid, fine_x, fine_y, step)
    (output / "geometry-check.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "inputs", type=Path, help="Local directory for the two pinned input files"
    )
    parser.add_argument("output", type=Path, help="Separate directory for results")
    parser.add_argument(
        "--download",
        action="store_true",
        help="Fetch missing inputs through the public HTTPS endpoint",
    )
    args = parser.parse_args()
    print(json.dumps(run(args.inputs, args.output, args.download)["glb"], indent=2))
