"""Controlled edge extension for the published Bolzano experiment."""

import basin as b
import numpy as np
from basin import ensure
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import gaussian_filter

EXPANDED = [663000, 5118000, 691000, 5158000]
TERRAIN_URL = "https://geoservices9.civis.bz.it/geoserver/ows?service=WCS&version=2.0.1&request=GetCoverage&coverageId=p_bz-Elevation__DigitalTerrainModel-2.5m&format=image%2Ftiff&subset=E(662500,691500)&subset=N(5117500,5158500)&scaleFactor=0.075"
GLO = "https://copernicus-dem-30m.s3.amazonaws.com/Copernicus_DSM_COG_10_N46_00_E011_00_DEM/Copernicus_DSM_COG_10_N46_00_E011_00_DEM.tif"


def altitudes(a, inner, native, ref):
    import rasterio

    root = a.dem.parent
    assert a.dx == 250
    p = root / "bolzano-wide.tif"
    g = root / "GLO30_N46E011.tif"
    ensure(
        b.sha(p) == "1d26441e28e8221d2a48cb352b69030b0ea32911b90ddbd1d4fa5bc7055aae1e",
        "Supplementary DTM",
    )
    ensure(
        b.sha(g) == "eaf59e0a1c97c8be53ff38c7ebca4ed1cfd3ba491c4c6dea3302ffe2a5ccb5bb",
        "Supplementary GLO-30",
    )
    lo, bot, up, top = EXPANDED
    x = np.arange(lo - 750, up + 751, 25, dtype=float)
    y = np.arange(bot - 750, top + 751, 25, dtype=float)

    def map_to_grid(path, global_surf):
        with rasterio.open(path) as src:
            ensure(
                src.crs.to_epsg() == (4326 if global_surf else b.CRS),
                "Supplementary CRS",
            )
            arr = src.read(1, masked=True).filled(np.nan)
            affine = src.transform
            xx = affine.c + affine.a * (np.arange(arr.shape[1]) + 0.5)
            yy = affine.f + affine.e * (np.arange(arr.shape[0]) + 0.5)
        interp = RegularGridInterpolator(
            (yy[::-1], xx), arr[::-1], bounds_error=global_surf, fill_value=np.nan
        )
        stencil = np.empty((len(y), len(x)))
        for j in range(0, len(y), 96):
            mx, my = np.meshgrid(x, y[j : j + 96])
            if global_surf:
                mx, my = b.TO_LL(mx, my)
            stencil[j : j + 96] = interp((my, mx))
        return stencil

    grid = map_to_grid(p, False)
    alt = map_to_grid(g, True)
    flags = ~np.isfinite(grid)
    common = ~flags
    compare = (grid - alt)[common]
    grid[flags] = alt[flags]
    ensure(
        np.isfinite(grid).all() and grid.min() > 0 and grid.max() < b.LID - 800,
        "Added elevations out of range",
    )
    # Constant 125 m width matches the original Gaussian footprint.
    out = gaussian_filter(grid, 5, mode="nearest")[30:-30:10, 30:-30:10]
    v, n, e, h = b.BBOX
    first, last = (n - bot) // a.dx, (h - bot) // a.dx
    i, j = (v - lo) // a.dx, (e - lo) // a.dx
    assert out[first : last + 1, i : j + 1].shape == inner.shape
    # Carry the difference just outside the original boundary for three cell widths.
    diff = inner - out[first : last + 1, i : j + 1]
    row, col = np.indices(out.shape)
    m = np.clip(row, first, last)
    k = np.clip(col, i, j)
    delta = diff[m - first, k - i] * np.maximum(
        0.0, 1 - np.hypot(m - row, k - col) / 3.0
    )
    out += delta
    out[first : last + 1, i : j + 1] = inner
    np.testing.assert_array_equal(out[first : last + 1, i : j + 1], inner)
    more = dict(
        url=TERRAIN_URL,
        extension_grid_sha=b.sha(p),
        copernicus=GLO,
        copernicus_sha=b.sha(g),
        overlap_pixels=int(common.sum()),
        fill_pixels=int(flags.sum()),
        median_abs_overlap_difference_m=float(np.median(np.abs(compare))),
        outer_grid_nodes=list(out.shape),
        max_join_adjustment_m=float(abs(delta).max()),
        original_node_sha256=b.digest(inner.tobytes()),
        bounds=EXPANDED,
    )
    return out, native, dict(**ref, extension=more)
