"""Reproducible, evenly spaced instantaneous horizontal streamlines at 100 m AGL.

The projected finite-volume carrier, not the station innovation or the
uncorrected WRF field, supplies u and v. We integrate in projected kilometres
with respect to arc length. These are streamlines, not particle tracks.
"""

from pathlib import Path
import math
import argparse
import hashlib
import json
import numpy as np


def planes(mesh, vector):
    ground = mesh["z_msl_m"][..., 0].astype(float) - 10.0
    heights = mesh["z_msl_m"].astype(float) - ground[..., None]
    np.testing.assert_allclose(heights[..., 2], 62.5, atol=0.0002)
    np.testing.assert_allclose(heights[..., 3], 102.5, atol=0.0002)
    fraction = (100.0 - heights[..., 2]) / (heights[..., 3] - heights[..., 2])
    if not np.isfinite(vector).all() or vector.shape != (130, 121, 13, 3):
        raise ValueError("Unexpected velocity grid")
    wind = (
        vector[..., 2, :2] * (1.0 - fraction[..., None])
        + vector[..., 3, :2] * fraction[..., None]
    )
    return np.dstack((wind, ground)).tolist()


def sample(field, x, y):
    # Constant extension on the outer half cell inside the domain only.
    a = min(120.0, max(0.0, x - 0.5))
    b = min(129.0, max(0.0, y - 0.5))
    i = min(int(a), 119)
    j = min(int(b), 128)
    a -= i
    b -= j
    p, q, r, s = field[j][i], field[j][i + 1], field[j + 1][i], field[j + 1][i + 1]
    u, v, z = (
        ((1.0 - a) * p[k] + a * q[k]) * (1.0 - b) + ((1.0 - a) * r[k] + a * s[k]) * b
        for k in range(3)
    )
    h = math.hypot(u, v)
    return (u / h, v / h, z, h) if h > 0.1 else (0.0, 0.0, z, h)


def rk4(f, x, y, h):
    u, v, _, _ = sample(f, x, y)
    a, b, _, _ = sample(f, x + u * h / 2, y + v * h / 2)
    c, d, _, _ = sample(f, x + a * h / 2, y + b * h / 2)
    e, g, _, _ = sample(f, x + c * h, y + d * h)
    return x + (u + 2 * a + 2 * c + e) * h / 6, y + (v + 2 * b + 2 * d + g) * h / 6


def traces(f, spacing=4.8, step=0.75):
    occupied = {}

    def close(x, y, r):
        i, j = int(x // spacing), int(y // spacing)
        return any(
            (a - x) ** 2 + (b - y) ** 2 < r * r
            for k in range(i - 1, i + 2)
            for row in range(j - 1, j + 2)
            for a, b in occupied.get((k, row), ())
        )

    def half(x, y, sign):
        result = []
        passed = {}
        for n in range(360):
            u, v, z, speed = sample(f, x, y)
            if speed <= 0.1 or close(x, y, spacing * 0.52):
                break
            cell = int(2 * x), int(2 * y)
            if cell in passed and n > passed[cell] + 3:
                break
            passed.setdefault(cell, n)
            result.append((x, y, z, speed))
            x1, y1 = rk4(f, x, y, sign * step)
            if (x1 - x) ** 2 + (y1 - y) ** 2 < 0.1 * step**2:
                break
            if x1 < 0 or y1 < 0 or x1 > 121 or y1 > 130:
                t = min(
                    1.0,
                    *(
                        (limit - pos) / (nxt - pos)
                        for pos, nxt, limit in (
                            (x, x1, 121 if x1 > 121 else 0),
                            (y, y1, 130 if y1 > 130 else 0),
                        )
                        if nxt < 0 or nxt > limit > 0
                    ),
                )
                x += t * (x1 - x)
                y += t * (y1 - y)
                _, _, z, speed = sample(f, x, y)
                if t > 0.04:
                    result.append((x, y, z, speed))
                break
            x, y = x1, y1
        return result

    seeds = [
        (float(x), float(y))
        for x in np.arange(2.0, 121.0, spacing)
        for y in np.arange(1.0, 130.0, spacing)
    ]
    seeds.sort(key=lambda p: ((p[0] - 65.0) ** 2 + (p[1] - 57.0) ** 2, p))
    lines = []
    for x, y in seeds:
        if close(x, y, spacing * 0.96):
            continue
        points = half(x, y, -1)[:0:-1] + half(x, y, 1)
        if len(points) < 16:
            continue
        for a, b, _, _ in points:
            occupied.setdefault((int(a // spacing), int(b // spacing)), []).append(
                (a, b)
            )
        lines.append(points)
    return lines


def run(mesh, folders, record, output):
    output.mkdir(exist_ok=True, parents=True)
    records = []
    for day in (5, 8):
        meta = json.loads((record / "runs" / f"{day}-ferrania-tag-60.json").read_text())
        for h in meta["hours"]:
            stem = f"{day:02d}-" + h["utc"][11:13]
            f = folders / (stem + ".wind.npz")
            with np.load(f) as a:
                wind = planes(mesh, a["uvw"])
            lines = traces(wind)
            rows = np.array([p for line in lines for p in line])
            points = np.rint(rows * [100.0, 100.0, 1.0, 100.0]).astype("<i2")
            if not np.all(
                np.abs(points / [100.0, 100.0, 1.0, 100.0] - rows)
                < [0.0051, 0.0051, 0.50001, 0.0051]
            ):
                raise ValueError("Loss of precision")
            file = output / (stem + ".npz")
            np.savez_compressed(
                file, points=points, counts=np.array(list(map(len, lines)), dtype="<i2")
            )

            def sha(p):
                return hashlib.sha256(p.read_bytes()).hexdigest()

            records.append(
                dict(
                    name=file.name,
                    utc=h["utc"],
                    phi=h["phi_sha256"],
                    velocity_sha256=sha(f),
                    curves=len(lines),
                    vertices=len(points),
                    sha256=sha(file),
                )
            )
    (output / "traces.json").write_text(
        json.dumps(
            dict(
                records=records,
                values="x/y in 10 m units from 380000 4855000 UTM32N, ground m MSL, horizontal cm/s at 100 m AGL",
            ),
            indent=2,
        )
        + "\n"
    )
    print(
        "Validated",
        len(records),
        "hourly wind overlays",
        sum(r["vertices"] for r in records),
        "vertices",
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("mesh", "folder", "record", "output"):
        p.add_argument(k, type=Path)
    a = p.parse_args()
    with np.load(a.mesh) as m:
        run(m, a.folder, a.record, a.output)
