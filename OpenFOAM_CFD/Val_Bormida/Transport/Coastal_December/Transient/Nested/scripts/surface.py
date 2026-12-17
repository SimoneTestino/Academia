"""Build the local terrain directly from the regional 5 m WCS services."""

import argparse
import hashlib
import math
import subprocess
import sys
import tempfile
from pathlib import Path
from urllib.parse import urlencode

import numpy as np
import rasterio
from rasterio.transform import from_origin
from rasterio.warp import Resampling, reproject, transform_bounds
from scipy.ndimage import gaussian_filter

HERE = Path(__file__).resolve().parents[1]
TRANSIENT = HERE.parent
sys.path.insert(
    0,
    str(
        next(d for d in TRANSIENT.iterdir() if d.name.lower() == "assimilation")
        / ("Exposure" if TRANSIENT.name == "Transient" else "exposure")
        / "scripts"
    ),
)
from terrain import SERVICES, content, digest, read  # noqa: E402 (resolve both repository layouts)

WINDOW = [431000, 4904000, 455000, 4928000]
TILE = 8000
N = TILE // 5
HALO = 20
M = 24000 // 25 + 1 + 2 * HALO
X0 = WINDOW[0] - HALO * 25
Y0 = WINDOW[1] - HALO * 25
MISSING = -9999
PIE = {0: (0,), 1: (0, 1), 2: (0, 1, 2, 3), 3: (0, 1, 2, 3)}


def clip(i, j, key, cache, stock, fetch):
    x = 426748 + TILE * i
    y = 4901171 + TILE * j
    west, south, east, north = x, y, x + TILE, y + TILE
    url, layer, crs, fmt, ox, oy = SERVICES[key]
    if crs != 32632:
        west, south, east, north = transform_bounds(
            32632, crs, west, south, east, north, densify_pts=21
        )
        west, south = (
            ox + 5 * (math.floor((west - ox) / 5) - 1),
            oy + 5 * (math.floor((south - oy) / 5) - 1),
        )
        east, north = (
            ox + 5 * (math.ceil((east - ox) / 5) + 1),
            oy + 5 * (math.ceil((north - oy) / 5) + 1),
        )
    box = (west, south, east, north)
    w, h = round((east - west) / 5), round((north - south) / 5)
    url += "?" + urlencode(
        dict(
            service="WCS",
            version="1.0.0",
            request="GetCoverage",
            coverage=layer,
            format=fmt,
            crs=f"EPSG:{crs}",
            bbox=",".join(f"{v:.5f}" for v in box),
            width=w,
            height=h,
        )
    )
    name = ("piemonte" if key == "piedmont" else key) + f"_{x}_{y}.tif"
    path = cache / name
    if stock is not None and (stock / name).is_file():
        path = stock / name
        info = read(path.with_suffix(".json"))
        if info["request"] != url or digest(path) != info["sha256"]:
            raise ValueError(f"Original capture has changed for {name}")
    if not path.exists():
        if not fetch:
            raise FileNotFoundError(path)
        cache.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=cache) as tmp:
            stage = Path(tmp) / name
            subprocess.run(
                [
                    "curl",
                    "-fsSL",
                    "--retry",
                    "2",
                    "--max-time",
                    "180",
                    "--output",
                    str(stage),
                    "--",
                    url,
                ],
                check=True,
            )
            with rasterio.open(stage) as src:
                if src.shape != (h, w) or src.crs.to_epsg() != crs:
                    raise ValueError(f"WCS format {name}")
            stage.replace(path)
    with rasterio.open(path) as src:
        if (
            src.crs.to_epsg() != crs
            or src.shape != (h, w)
            or src.nodata is None
            or max(abs(a - b) for a, b in zip(src.bounds, box)) > 0.02
        ):
            raise ValueError(f"Unexpected WCS grid for {name}")
        out = np.full((N, N), MISSING, dtype="float32")
        reproject(
            src.read(1, masked=True).astype("float32").filled(MISSING),
            out,
            src_transform=src.transform,
            src_crs=src.crs,
            src_nodata=MISSING,
            dst_transform=from_origin(x, y + TILE, 5, 5),
            dst_crs="EPSG:32632",
            dst_nodata=MISSING,
            num_threads=1,
            resampling=Resampling.nearest,
        )
    return out[::-1].copy(), dict(url=url, sha256=digest(path), name=name)


def grid(a):
    pooled = np.zeros((M, M), dtype=float)
    counts = np.zeros_like(pooled)
    total = np.zeros_like(pooled)
    supplemental = np.zeros_like(pooled)
    holes = []
    glo = a.cache / "GLO30_N44E008.tif"
    if not glo.is_file() and a.fetch:
        subprocess.run(
            [
                "curl",
                "-fsSL",
                "--retry",
                "2",
                "--max-time",
                "240",
                "-o",
                str(glo),
                "--",
                "https://copernicus-dem-30m.s3.amazonaws.com/Copernicus_DSM_COG_10_N44_00_E008_00_DEM/Copernicus_DSM_COG_10_N44_00_E008_00_DEM.tif",
            ],
            check=True,
        )
    overlap = []
    ledger = []
    records = {}
    for i in range(4):
        for j in range(4):
            x = 426748 + TILE * i
            y = 4901171 + TILE * j
            # Map the audited mosaic's 5 m samples into cells centred on 25 m vertices.
            ix = np.floor((x + 5 * (np.arange(N) + 0.5) - X0 + 12.5) / 25).astype(int)
            iy = np.floor((y + 5 * (np.arange(N) + 0.5) - Y0 + 12.5) / 25).astype(int)
            take = (
                (ix[None, :] >= 0)
                & (ix[None, :] < M)
                & (iy[:, None] >= 0)
                & (iy[:, None] < M)
            )
            zz = np.full((N, N), MISSING, dtype="float32")
            lines = []
            for region in ("piedmont", "liguria"):
                if (region == "piedmont" and i not in PIE[j]) or (
                    region == "liguria" and (i, j) == (0, 3)
                ):
                    continue
                z, row = clip(i, j, region, a.cache, a.stock, a.fetch)
                valid = take & (z != MISSING)
                together = valid & (zz != MISSING)
                if together.any():
                    overlap.append(z[together] - zz[together])
                zz[valid] = z[valid]
                row["valid_in_window"] = int(valid.sum())
                row["overlap"] = int(together.sum())
                lines.append(row)
            valid = take & (zz != MISSING)
            if (
                np.any(~np.isfinite(zz[valid]))
                or (zz[valid] < -80).any()
                or (zz[valid] > 2800).any()
            ):
                raise ValueError("Elevation units")
            idx = iy[:, None] * M + ix[None, :]
            counts += np.bincount(idx[valid], minlength=M * M).reshape((M, M))
            pooled += np.bincount(
                idx[valid], weights=zz[valid], minlength=M * M
            ).reshape((M, M))
            total += np.bincount(idx[take], minlength=M * M).reshape((M, M))
            if (take & ~valid).any():
                # Only cells where both official WCS layers are absent. Do not mix
                # the global surface with valid ground heights.
                from pyproj import Transformer
                from rasterio.windows import from_bounds
                from scipy.ndimage import distance_transform_edt, map_coordinates

                rr, cc = np.where(take & ~valid)
                ux, uy = x + (cc + 0.5) * 5, y + (rr + 0.5) * 5
                lon, lat = Transformer.from_crs(32632, 4326, always_xy=True).transform(
                    ux, uy
                )
                with rasterio.open(glo) as src:
                    if src.crs.to_epsg() != 4326:
                        raise ValueError("Unexpected DSM")
                    roi = (
                        from_bounds(
                            lon.min() - 0.002,
                            lat.min() - 0.002,
                            lon.max() + 0.002,
                            lat.max() + 0.002,
                            src.transform,
                        )
                        .round_offsets()
                        .round_lengths()
                    )
                    dsm = (
                        src.read(1, window=roi, masked=True)
                        .astype("float64")
                        .filled(np.nan)
                    )
                    col, row = ~src.window_transform(roi) * (lon, lat)
                    other = map_coordinates(
                        dsm,
                        [row - 0.5, col - 0.5],
                        order=1,
                        mode="constant",
                        cval=np.nan,
                    )
                if not np.all(np.isfinite(other) & (other >= 0) & (other < 2600)):
                    raise ValueError("Supplementary terrain")
                supplemental += np.bincount(
                    idx[rr, cc], weights=other, minlength=M * M
                ).reshape((M, M))
                holes.append(
                    dict(
                        xy_m=[ux.min(), uy.min(), ux.max(), uy.max()],
                        count=len(rr),
                        max_distance_m=float(
                            5 * distance_transform_edt(zz == MISSING)[rr, cc].max()
                        ),
                    )
                )
            ledger += lines
            records[f"{x}_{y}"] = int(take.sum() - valid.sum())
            print(f"Tile {i}:{j}, missing {records[f'{x}_{y}']}", flush=True)
    if not np.all(total == 25):
        raise ValueError("Tile seam or sampling geometry")
    # Normalise with the *same* Gaussian applied to the valid-cell indicator.
    weight = gaussian_filter(counts, 4.0, mode="constant", truncate=4.0) / 25
    keep = np.s_[HALO:-HALO, HALO:-HALO]
    z = gaussian_filter(pooled, 4.0, mode="constant", truncate=4.0)[keep] / (
        25 * weight[keep]
    )
    mins = float(weight[keep].min())
    print("Minimum coverage after 100 m filter", mins, flush=True)
    if np.sum(total - counts) > 0.001 * total.sum() or not np.isfinite(z).all():
        raise ValueError("Insufficient native coverage")
    filled = (
        gaussian_filter(pooled + supplemental, 4.0, mode="constant", truncate=4.0)[keep]
        / 25
    )
    change = filled - z
    z = filled
    diff = np.concatenate(overlap)
    floor = counts[keep]
    receipt = dict(
        window=WINDOW,
        epsg=32632,
        spacing_m=25,
        sigma_m=100,
        halo_m=500,
        precedence="liguria",
        backup=dict(
            url="https://copernicus-dem-30m.s3.amazonaws.com/Copernicus_DSM_COG_10_N44_00_E008_00_DEM/Copernicus_DSM_COG_10_N44_00_E008_00_DEM.tif",
            sha256=digest(glo),
            gaps=holes,
            absolute_max_effect_m=float(np.abs(change).max()),
            rms_effect_m=float(np.sqrt((change**2).mean())),
            above_1_m=int((abs(change) > 1).sum()),
        ),
        sources=ledger,
        missing_including_halo=records,
        missing_interior=int(np.sum(25 - floor)),
        overlap_bins_m=[float(np.quantile(np.abs(diff), q)) for q in (0.5, 0.95, 1.0)],
        minimum_valid_weight=mins,
        elevation_m=[float(z.min()), float(z.max())],
        full_sha256=hashlib.sha256(z.astype("<f8").tobytes()).hexdigest(),
    )
    return z, receipt


def process(a):
    z, record = grid(a)
    out = HERE / "data"
    for dx in (250, 125):
        source = z[:: dx // 25, :: dx // 25].round(5).astype("<f8")
        record[f"{dx}_sha256"] = hashlib.sha256(source.tobytes()).hexdigest()
        path = out / f"ground-{dx}.npz"
        if a.write:
            out.mkdir(parents=True, exist_ok=True)
            np.savez_compressed(path, ground_m=source)
        with np.load(path) as old:
            np.testing.assert_array_equal(old["ground_m"], source)
    content(out / "survey.json", record, a.write)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    p.add_argument("--stock", type=Path)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--write", action="store_true")
    process(p.parse_args())
