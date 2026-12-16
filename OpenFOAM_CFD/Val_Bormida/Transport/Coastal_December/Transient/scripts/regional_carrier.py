"""Independent, vector-valued lower-boundary and pressure-column sensitivity."""

import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.interpolate import RegularGridInterpolator

PRESSURES = (1000, 925, 850, 700, 500)
BOUNDS = (176, 245, 502, 572)
CHUNK = 5198
START = np.datetime64("1970-01-01T00", "h") + np.timedelta64(CHUNK * 96, "h")
if START != np.datetime64("2026-12-05T00", "h"):
    raise ValueError("Unexpected ICON time index")


def vectors(s, d):
    if (s < 0).any() or (s > 150).any() or (d < 0).any() or (d > 360).any():
        raise ValueError("Unexpected ICON wind components")
    return -1j * s * np.exp(-1j * np.deg2rad(d))


def read_icon(cache, levels):
    raw = {}
    fingerprints = {}
    keys = ["wind_speed_10m", "wind_direction_10m"]
    if levels:
        keys += ["static"] + [
            f"{key}_{p}hPa"
            for p in PRESSURES
            for key in ("wind_speed", "wind_direction", "geopotential_height")
        ]
    for k in keys:
        j = 0 if k == "static" else CHUNK
        with np.load(Path(cache) / f"{k}-{j}.npz") as r:
            x = r["field"]
            m = json.loads(str(r["metadata"]))
        sha = hashlib.sha256(x.astype("<f4").tobytes()).hexdigest()
        if sha != m["digest"] or tuple(m["crop"]) != BOUNDS or not np.isfinite(x).all():
            raise ValueError(f"Incomplete or corrupt ICON region {k}")
        # Preserve the decoded source hash. North can round through 360° on the
        # pressure-level lattice. Wrap only a verified half-quantum excess.
        if k.startswith("wind_direction"):
            if (
                not m["scale"] > 0
                or x.min() < 0
                or x.max() > 360.0 + 0.5 / m["scale"] + 1.0e-4
            ):
                raise ValueError(f"Outside the permitted angular quantisation in {k}")
            raw[k] = x.astype("f8") % 360
        else:
            raw[k] = x.astype("f8")
        fingerprints[k] = sha
    return raw, hashlib.sha256(
        json.dumps(fingerprints, sort_keys=True).encode()
    ).hexdigest()


def columns(surface, z, w, choice, levels):
    """Use only the native points which have positive support at the requested height.

    z and w have shape (native grid columns, pressure levels). Each row starts
    with the 10 m wind and skips every level at/below 10 m above that local surface.
    Each target at each of its four neighbours uses its own height above terrain.
    """
    sub = z[choice]
    values = w[choice]
    good = sub > 10.0
    if not ((np.diff(sub, axis=-1) > 0).all() and (sub[:, -1, None] >= levels).all()):
        raise ValueError("No complete vertical bracket or crossed pressure levels")
    out = np.full(levels.shape, np.nan + 1j * np.nan)
    lower = 10.0 * np.ones_like(levels)
    v = surface[choice, None] * np.ones_like(levels)
    for k in range(sub.shape[-1]):
        h = sub[:, k, None]
        component = values[:, k, None]
        valid = good[:, k, None]
        use = valid & (levels <= h) & np.isnan(out)
        frac = (levels - lower) / np.where(valid, h - lower, 1)
        out[use] = (v + frac * (component - v))[use]
        v = np.where(valid, component, v)
        lower = np.where(valid, h, lower)
    if not np.isfinite(out).all():
        raise ValueError("Unresolved profile above ground")
    return out


class Carrier:
    def __init__(self, geo, convert, cache, levels, *, decoded=None):
        self.data, self.sha = read_icon(cache, levels) if decoded is None else decoded
        self.levels = levels
        i0, i1, j0, j1 = BOUNDS
        x = 3 + np.arange(i0, i1) * 0.025
        y = 33.7 + np.arange(j0, j1) * 0.02
        lon, lat = convert(geo.xy.real, geo.xy.imag)
        self.shape = geo.agl.shape
        self.heights = np.maximum(geo.agl.reshape(-1, self.shape[-1]), 10)
        j = np.searchsorted(y, lat.ravel())
        i = np.searchsorted(x, lon.ravel())
        if not ((i >= 1) & (i < len(x)) & (j >= 1) & (j < len(y))).all():
            raise ValueError("Missing horizontal support in ICON field")
        fx = (lon.ravel() - x[i - 1]) / 0.025
        fy = (lat.ravel() - y[j - 1]) / 0.02
        self.pairs = [
            (
                (j - 1 + b) * len(x) + i - 1 + a,
                (fx if a else 1 - fx) * (fy if b else 1 - fy),
            )
            for a in range(2)
            for b in range(2)
        ]
        weights = np.array([p[1] for p in self.pairs])
        np.testing.assert_allclose(weights.sum(axis=0), 1, atol=1e-12)
        if weights.min() < -1e-12:
            raise ValueError("Non-convex interpolation")
        self.grid = (y, x)
        self.xy = np.c_[lat.ravel(), lon.ravel()]
        if levels:
            surface = self.data["static"].ravel()
            self.h = np.where(surface == -999, 0, surface)
            if (self.h < 0).any() or self.h.max() > 4000:
                raise ValueError("Unexpected ICON topography")

    def hour(self, k):
        def read(key):
            return self.data[key][..., k].ravel()

        s = vectors(read("wind_speed_10m"), read("wind_direction_10m"))
        surface = sum(weight * s[idx] for idx, weight in self.pairs)
        np.testing.assert_allclose(
            surface,
            RegularGridInterpolator(self.grid, s.reshape(len(self.grid[0]), -1))(
                self.xy
            ),
            rtol=0,
            atol=1e-9,
        )
        if not self.levels:
            return surface.reshape(self.shape[:2]), 0

        def stack(name):
            return np.stack([read(f"{name}_{p}hPa") for p in PRESSURES], axis=1)

        z = stack("geopotential_height") - self.h[:, None]
        w = vectors(stack("wind_speed"), stack("wind_direction"))
        levels = sum(
            weight[:, None] * columns(s, z, w, idx, self.heights)
            for idx, weight in self.pairs
        )
        # A terrain-following cell centre is not necessarily at exactly 10 m.
        # Even 10.000009 m has a real, small displacement in a steep gradient.
        # Independently bracket *every* bottom cell. Keep the 10 m input fixed
        # down to the surface, and never replace the field with this check.
        height = self.heights[:, 0]
        at_ten = height == 10.0
        np.testing.assert_allclose(
            levels[at_ten, 0], surface[at_ten], rtol=0, atol=1.0e-12
        )
        bottom = np.zeros_like(surface)
        for idx, weight in self.pairs:
            above = z[idx] > 10.0
            lower = above & (z[idx] < height[:, None])
            upper = above & ~lower
            if not upper.any(axis=1).all():
                raise ValueError("Unresolved bottom-cell bracket")
            lo = z.shape[1] - 1 - np.argmax(lower[:, ::-1], axis=1)
            hi = np.argmax(upper, axis=1)
            z0 = np.where(lower.any(axis=1), z[idx, lo], 10.0)
            v0 = np.where(lower.any(axis=1), w[idx, lo], s[idx])
            r = (height - z0) / (z[idx, hi] - z0)
            if not ((r >= 0) & (r <= 1)).all():
                raise ValueError("Extrapolated a bottom cell")
            bottom += weight * ((1.0 - r) * v0 + r * w[idx, hi])
        np.testing.assert_allclose(levels[:, 0], bottom, rtol=0, atol=1.0e-12)
        return levels.reshape(self.shape), int((z <= 10).sum())

    def import_wind(self, utc, geo, base, taper):
        t = np.datetime64(utc.rstrip("Z"))
        k = int((t - START) / np.timedelta64(1, "h"))
        if k < 0 or k + 1 >= 96 or START + np.timedelta64(k, "h") != t:
            raise ValueError("Time outside ICON support")
        a, n = self.hour(k)
        b, m = self.hour(k + 1)
        native = (a + b) * 0.5
        if self.levels:
            velocity = native * geo.grid_rotation[..., None]
            field = np.stack(
                (velocity.real, velocity.imag, np.zeros(self.shape)), axis=-1
            )
        else:
            field = base.copy()
            low = field[:, :, 0, 0] + 1j * field[:, :, 0, 1]
            difference = native * geo.grid_rotation - low
            correction = difference[..., None] * np.exp(
                -np.maximum(geo.agl - 10, 0) / taper
            )
            field[..., 0] += correction.real
            field[..., 1] += correction.imag
        if not np.isfinite(field).all():
            raise ValueError("Invalid input map")
        return field, dict(
            pressure_hPa=list(PRESSURES) if self.levels else [],
            crop_digest=self.sha,
            adjacent_utc_indices=[k, k + 1],
            excluded_native_levels=[n, m],
            end_utc=str(t + np.timedelta64(1, "h")) + "Z",
            taper_m=None if self.levels else taper,
        )
