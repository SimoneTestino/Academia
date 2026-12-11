"""Extract and remap two operational Parthenope WRF forecasts onto the coastal grid."""

import argparse
import hashlib
import io
import json
from pathlib import Path
import subprocess

import h5py
import numpy as np
from pyproj import Geod, Transformer
from scipy.spatial import Delaunay

BOUNDS = (380000, 4855000, 501000, 4985000)
LEVELS = np.array(
    [10, 20, 40, 60, 100, 150, 250, 400, 650, 1000, 1500, 2000, 3000, 4000, 4500]
)
HOURS = {5: 8, 8: 11}
CRS = Transformer.from_crs(4326, 32632, always_xy=True)


def bracket_interpolate(points, values, target):
    """Interpolate many variables with the same barycentric weights."""
    tri = Delaunay(points)
    cells = tri.find_simplex(target)
    if np.any(cells < 0):
        raise ValueError("Target extends outside the WRF mass grid")
    transforms = tri.transform[cells]
    weights = np.einsum("ijk,ik->ij", transforms[:, :2], target - transforms[:, 2])
    weights = np.column_stack((weights, 1 - weights.sum(axis=1)))
    if weights.min() < -1e-8:
        raise ValueError("Negative interpolation weight")
    return np.einsum("...ij,ij->...i", values[..., tri.simplices[cells]], weights)


def download(day, output):
    hour = HOURS[day]
    valid = f"2026-12-{day:02d}_{hour:02d}:00:00"
    url = (
        f"https://data.meteo.uniparthenope.it/files/wrf5/d02/history/2026/12/{day:02d}/"
        f"wrf5_d02_202612{day:02d}Z{hour:02d}00.nc"
    )
    # Keep one original in memory. Persist only the geographic subset plus its provenance.
    raw = subprocess.check_output(
        ["curl", "-fsSL", "--retry", "2", "--max-time", "180", url]
    )
    provenance = {
        "url": url,
        "bytes": len(raw),
        "sha256": hashlib.sha256(raw).hexdigest(),
        "licence": "IODL v2.0",
        "valid_utc": valid.replace("_", "T") + "Z",
    }
    with h5py.File(io.BytesIO(raw)) as f:
        assert f["Times"][0].tobytes().decode() == valid
        for key in [
            "TITLE",
            "START_DATE",
            "SIMULATION_START_DATE",
            "DX",
            "DY",
            "MAP_PROJ",
            "STAND_LON",
        ]:
            v = np.asarray(f.attrs[key]).item()
            provenance[key] = v.decode() if isinstance(v, bytes) else v
        xx, yy = CRS.transform(f["XLONG"][0], f["XLAT"][0])
        west, south, east, north = BOUNDS
        sel = (
            (xx > west - 13000)
            & (xx < east + 13000)
            & (yy > south - 13000)
            & (yy < north + 13000)
        )
        jj, ii = np.nonzero(sel)
        j0, j1, i0, i1 = jj.min(), jj.max() + 1, ii.min(), ii.max() + 1
        j, i = slice(j0, j1), slice(i0, i1)

        def plane(key):
            return f[key][0, j, i].astype(float)

        def cube(key):
            return f[key][0, :, j, i].astype(float)

        a = f["U"][0, :, j, i0 : i1 + 1].astype(float)
        b = f["V"][0, :, j0 : j1 + 1, i].astype(float)
        ug, vg = 0.5 * (a[..., :-1] + a[..., 1:]), 0.5 * (b[:, :-1] + b[:, 1:])
        c, s = plane("COSALPHA"), plane("SINALPHA")
        np.testing.assert_allclose(c * c + s * s, 1.0, atol=3e-7)
        lat, lon = plane("XLAT"), plane("XLONG")
        bearing, _, _ = Geod(ellps="WGS84").inv(
            lon[:, :-1], lat[:, :-1], lon[:, 1:], lat[:, 1:]
        )
        grid_east = np.degrees(np.arctan2(c[:, :-1], s[:, :-1]))
        direction_difference = np.abs((bearing - grid_east + 180) % 360 - 180)
        provenance["grid_east_check_max_deg"] = float(direction_difference.max())
        if direction_difference.max() > 0.25:
            raise ValueError(
                "WRF rotation disagrees with geodetic azimuth of the native grid"
            )

        zface = (cube("PH") + cube("PHB")) / 9.81
        hgt = plane("HGT")
        np.testing.assert_allclose(zface[0], hgt, atol=0.1)
        z = 0.5 * (zface[1:] + zface[:-1]) - hgt
        uw, vw = ug * c - vg * s, vg * c + ug * s
        # The 10 m surface diagnostic also lives in the WRF projection axes.
        u10, v10 = plane("U10"), plane("V10")
        u10e, v10n = u10 * c - v10 * s, v10 * c + u10 * s
        o = dict(
            x_m=xx[j, i],
            y_m=yy[j, i],
            hgt=hgt,
            z=z,
            z_face=zface - hgt,
            u=uw,
            v=vw,
            w_face=cube("W"),
            u10=u10e,
            v10=v10n,
            land=plane("LANDMASK"),
            utc=np.array(provenance["valid_utc"]),
        )
        provenance["crop_native_ij_exclusive"] = [int(i0), int(i1), int(j0), int(j1)]
        provenance["mass_levels"] = z.shape[0]
        if z.max(axis=0).min() < LEVELS.max() or np.any(np.diff(z, axis=0) <= 0):
            raise ValueError("Incomplete WRF profile")
        # A compact native subset retains enough levels to bracket the regional lid.
        nz = np.where(z.min(axis=(1, 2)) > LEVELS.max())[0][0] + 1
        for k in ("z", "u", "v"):
            o[k] = o[k][:nz]
        for k in ("z_face", "w_face"):
            o[k] = o[k][: nz + 1]
        np.savez_compressed(output / f"native-{day}.npz", **o)
    (output / f"source-{day}.json").write_text(json.dumps(provenance, indent=2) + "\n")
    return provenance


def remap(native, output, day):
    with np.load(native) as d:
        ny, nx = d["hgt"].shape
        q = np.empty((3, len(LEVELS), ny, nx))
        z, uu, vv, u10, v10, zf, ww = (
            d[k] for k in ("z", "u", "v", "u10", "v10", "z_face", "w_face")
        )
        for j, i in np.ndindex(ny, nx):
            col = z[:, j, i]
            keep = col > 10.0
            heights = np.r_[10.0, col[keep]]
            for n, wind, surface in [(0, uu, u10), (1, vv, v10)]:
                q[n, :, j, i] = np.interp(
                    LEVELS, heights, np.r_[surface[j, i], wind[keep, j, i]]
                )
            q[2, :, j, i] = np.interp(
                LEVELS, zf[:, j, i], ww[:, j, i], left=np.nan, right=np.nan
            )
        west, south, east, north = BOUNDS
        x = np.arange(west + 500, east, 1000)
        y = np.arange(south + 500, north, 1000)
        gx, gy = np.meshgrid(x, y)
        source = np.column_stack((d["x_m"].ravel(), d["y_m"].ravel()))
        target = np.column_stack((gx.ravel(), gy.ravel()))

        def grid(a):
            p = a.reshape((*a.shape[:-2], -1))
            return bracket_interpolate(source, p, target).reshape(
                (*p.shape[:-1], len(y), len(x))
            )

        u, v, w = grid(q)
        if not np.isfinite([u, v, w]).all():
            raise ValueError("Missing wind on target")
        np.savez_compressed(
            output / f"{day}.npz",
            x_m=x,
            y_m=y,
            z_agl_m=LEVELS,
            u_east_m_s=u.astype("f4"),
            v_north_m_s=v.astype("f4"),
            w_m_s=w.astype("f4"),
            ground_wrf_m=grid(d["hgt"]).astype("f4"),
            utc=d["utc"],
        )
    print(day, u.shape, float(np.max(np.hypot(u, v))), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("day", type=int, choices=HOURS)
    ap.add_argument("output", type=Path)
    ap.add_argument("--remap-only", action="store_true")
    args = ap.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if not args.remap_only:
        download(args.day, args.output)
    remap(args.output / f"native-{args.day}.npz", args.output, args.day)
