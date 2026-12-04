"""Recompute the signed height-difference rasters from the two attributed providers."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import urlretrieve
from zipfile import ZipFile

import numpy as np
from pyproj import Transformer
import rasterio
from rasterio.merge import merge

SOURCE = Path(__file__).parent / "Report_Inputs/sources.json"
NODATA = -9999.0


def checked(path, expected):
    if sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError(f"Different source edition or unexpected file: {path.name}")


def difference(archive, reference, record, scratch, output):
    tiles = []
    for key in record["pst_tiles"]:
        members = [
            name
            for name in archive.namelist()
            if key in name and name.endswith("_DTM.tiff")
        ]
        if len(members) != 1:
            raise ValueError(f"Expected one accepted tile for {key}")
        tile = scratch / Path(members[0]).name
        tile.write_bytes(archive.read(members[0]))
        checked(tile, record["pst_tiles"][key])
        tiles.append(tile)
    image, source_transform = merge(tiles, nodata=NODATA)
    heights = image[0]
    with rasterio.open(reference) as regional:
        ref = regional.read(1, masked=True)
        assert tuple(regional.bounds) == tuple(record["bounds"])
        rr, cc = np.indices(ref.shape)
        to_native = Transformer.from_crs(regional.crs, "EPSG:4326", always_xy=True)
        samples = np.zeros(ref.shape, dtype=np.uint8)
        sums = np.zeros(ref.shape)
        for dy in (0.5, 1.5, 2.5, 3.5, 4.5):
            for dx in (0.5, 1.5, 2.5, 3.5, 4.5):
                east, north = regional.transform * (cc + dx / 5, rr + dy / 5)
                lon, lat = to_native.transform(east, north)
                px, py = (~source_transform) * (lon, lat)
                x, y = np.floor(px).astype(int), np.floor(py).astype(int)
                inside = (
                    (x >= 0)
                    & (x < heights.shape[1])
                    & (y >= 0)
                    & (y < heights.shape[0])
                )
                valid = np.zeros(ref.shape, dtype=bool)
                valid[inside] = heights[y[inside], x[inside]] != NODATA
                sums[valid] += heights[y[valid], x[valid]]
                samples[valid] += 1
        valid = (samples == 25) & ~np.ma.getmaskarray(ref)
        assert valid.sum() == record["statistics"]["complete_cells"]
        data = np.full(ref.shape, NODATA, dtype=np.float32)
        data[valid] = sums[valid] / 25 - ref.data[valid].astype(float)
        # Match the predictor, strip shape and projected grid of the distributed difference.
        settings = regional.profile | {
            "driver": "GTiff",
            "count": 1,
            "dtype": "float32",
            "compress": "deflate",
            "nodata": NODATA,
        }
        with rasterio.open(output, "w", **settings) as dst:
            dst.write(data, 1)
            dst.set_band_description(1, "MASE PST minus Liguria DTM")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--pst",
        required=True,
        type=Path,
        help="Delivered MASE PST ZIP for the 16 accepted tiles",
    )
    cli.add_argument(
        "--regional-dir",
        type=Path,
        help="Optional directory with ferrania_5m.tif and cengio_5m.tif",
    )
    cli.add_argument("--output", required=True, type=Path)
    args = cli.parse_args()
    source = json.loads(SOURCE.read_bytes())
    print("PST ZIP SHA-256", sha256(args.pst.read_bytes()).hexdigest())
    # The source service may repackage the tiles; each accepted member is verified below.
    args.output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as tmp, ZipFile(args.pst) as archive:
        scratch = Path(tmp)
        for name, info in source["terrain"].items():
            regional = (args.regional_dir or scratch) / (name + "_5m.tif")
            if args.regional_dir is None:
                urlretrieve(info["regional_coverage_url"], regional)
            checked(regional, info["regional_archive_sha256"])
            output = args.output / info["file"]
            difference(archive, regional, info, scratch, output)
            # GDAL builds may encode different TIFF containers for identical grid data.
            with (
                rasterio.open(output) as actual,
                rasterio.open(SOURCE.parent / info["file"]) as published,
            ):
                assert (
                    actual.crs == published.crs
                    and actual.transform == published.transform
                )
                assert (
                    actual.nodata == published.nodata
                    and actual.descriptions == published.descriptions
                )
                np.testing.assert_array_equal(actual.read(1), published.read(1))
            print(
                name,
                "grid matches every distributed cell",
                sha256(output.read_bytes()).hexdigest(),
            )


if __name__ == "__main__":
    main()
