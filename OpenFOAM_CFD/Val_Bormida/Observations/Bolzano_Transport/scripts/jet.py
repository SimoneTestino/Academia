"""Sensitivity to an extra elevated wind profile, entirely separate from SF6."""

import basin as b
import lidar
import numpy as np
from basin import ensure

SODAR = complex(*b.MAP(11.308782, 46.468463))


def inject(a, g, i, u, kind):
    from condition import TERRAIN

    ensure(a.dx == 250 and not a.extend, "Axes test supports the control grid")
    index = b.read(b.OUT / "lidar.json")["source"]
    experiment = b.read(b.OUT / "axes.json")
    rotation = {
        "literal": 0.0,
        "quarter": 90.0,
        "aligned": experiment["panels"]["day_13"]["direction_only"][
            "signed_rotation_deg"
        ],
    }[kind]
    with np.load(lidar.cachepath(a)) as ref:
        ensure(ref["dat"].item() == index["dat_sha256"], "Unregistered lidar product")
        ix = ref["paired"][i] * 2 >= ref["level_count"][i]
        xy = ref["wind"][i, ix] * np.exp(1j * np.deg2rad(rotation))
        alt = lidar.GATES[ix]
    record = dict(
        angle_deg=rotation,
        accepted=int(ix.sum()),
        profile_sha256=b.digest(xy.astype("<c16").tobytes()),
    )
    if len(alt) < 2:
        return u, dict(**record, max_weight=0.0)
    # Interpolate in absolute altitude. Taper through the gap between the
    # instrument site and its lowest qualified gate on the given interval.
    absolute = g.z + g.terrain[..., None]
    shoulder = alt.min() - 267.0
    ensure(shoulder > 0.0 and np.diff(alt).min() > 0.0, "Unexpected lidar height")
    vertical = np.clip(
        np.minimum(
            (absolute - 267.0) / shoulder, 1 + (alt.max() - absolute) / shoulder
        ),
        0.0,
        1.0,
    )
    # Suppress the influence near the ground on sites at other elevations.
    vertical = np.minimum(vertical, np.clip(g.z / shoulder, 0.0, 1.0))
    distance = abs(g.xy - SODAR) ** 2
    weight = distance / (distance + abs(g.xy - lidar.LIDAR) ** 2)
    weight *= np.exp(-0.5 * ((g.terrain - 267.0) / TERRAIN) ** 2)
    factor = weight[..., None] * vertical
    ensure(
        float(factor.max()) <= 1.0 and float(factor.min()) >= 0.0, "Weight outside 0–1"
    )
    signal = np.interp(absolute, alt, xy) * g.rot[..., None]
    uv = u[..., 0] + 1j * u[..., 1]
    result = uv + factor * (signal - uv)
    ensure(np.isfinite(result).all(), "Input is not finite")
    return np.stack([result.real, result.imag, u[..., 2]], axis=-1), dict(
        **record,
        max_weight=float(factor.max()),
        first_m=float(alt.min()),
        last_m=float(alt.max()),
    )
