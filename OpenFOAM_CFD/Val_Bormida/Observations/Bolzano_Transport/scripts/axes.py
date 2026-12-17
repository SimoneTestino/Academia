"""Audit of the relationship between the archived lidar vectors and Fig. 7d–e.
Dependencies: NumPy and PyMuPDF. No OpenFOAM or SF6 observations required.
"""

import argparse
import hashlib
import io
import json
import tarfile
from datetime import datetime
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pymupdf

ROOT = Path(__file__).resolve().parents[1]
PAPER = "5d7e5e558a2cec987a54b59154ecfc140366b04e6bd9373f42d43cc05eba380a"
LIDAR = "866ba10d5c0b4d2bb8970e7baf81f256896a9081829d9dfa706c361d98ce050c"
START = datetime(2017, 2, 13)
GATES = np.arange(335, 686, 10)
CENTRES = (np.arange(288) + 0.5) / 6  # end-stamped local standard time records
LABELS = [
    "supplied",
    "quarter_ccw",
    "opposite",
    "quarter_cw",
    "flip_v",
    "swap",
    "flip_u",
    "swap_negatives",
]


def require(q, message):
    if not q:
        raise ValueError(message)


def load(path):
    w = np.zeros((288, len(GATES)), complex)
    n = np.zeros_like(w, dtype=np.int32)
    count = np.zeros(288, dtype=int)
    with ZipFile(path) as z:
        binary = z.read("OriginalFiles/BTEX_WindLidar.dat.tar.gz")
    require(hashlib.sha256(binary).hexdigest() == LIDAR, "Different lidar record")
    prev = None
    seen = set()
    with tarfile.open(fileobj=io.BytesIO(binary), mode="r|gz") as t:
        m = next(iter(t))
        require(m.isfile() and m.name == "BTEX_WindLidar.dat", "Campaign product")
        with t.extractfile(m) as f:
            require(
                f.readline().strip().split(b"\t")[4:6] == [b"u[m/s]", b"v[m/s]"],
                "Columns",
            )
            for line in f:
                if not line.strip():
                    continue
                _, _, clock, alt, u, v, _, _ = line.split(b"\t")
                if not b"2017-02-13T00:00:00" < clock <= b"2017-02-15T00:00:00":
                    continue
                if prev != clock:
                    require(prev is None or prev < clock, "Time order")
                    prev = clock
                    seen = set()
                    sec = (
                        datetime.fromisoformat(clock.decode()) - START
                    ).total_seconds()
                    i = int((sec - 1.0e-6) // 600)
                    count[i] += 1
                height = int(alt)
                if height < 335 or height > 685:
                    continue
                j = (height - 335) // 10
                require(j not in seen and GATES[j] == height, "Gate indexing")
                seen.add(j)
                if u.strip() and v.strip():
                    w[i, j] += complex(float(u), float(v))
                    n[i, j] += 1
    w /= np.maximum(1, n)
    require(np.isfinite(w).all() and (n <= count[:, None]).all(), "Sample counts")
    return w, (count[:, None] > 0) & (n * 2 >= count[:, None]), count


def pixels(path):
    require(
        hashlib.sha256(path.read_bytes()).hexdigest() == PAPER,
        "Calibrate the figure before using another version",
    )
    with pymupdf.open(path) as d:
        ids = [t[0] for t in d[8].get_images() if t[2:4] == (2067, 2230)]
        require(len(ids) == 1, "Expected the published raster for Fig. 7")
        p = pymupdf.Pixmap(d, ids[0])
        require(p.n == 3 and not p.alpha, "RGB figure")
        return np.frombuffer(p.samples, np.uint8).reshape((p.height, p.width, 3)).copy()


def readout(img, top, bottom, full, dx=0, dy=0):
    # Axes aligned to the centres of frame lines in the 2067 by 2230 source image.
    x = np.rint(147.5 + (1773.5 - 147.5) * CENTRES / 48).astype(int) + dx
    y = np.rint(bottom - (bottom - top) * (GATES - 200) / 1200).astype(int) + dy
    legend = np.median(img[top + 3 : bottom - 2, 1849:1861], axis=1)
    rgb = img[x[:, None] * 0 + y[None, :], x[:, None]].astype(float)
    # Match the centre of a swatch, then reject blank and out-of-ramp pixels.
    levels = np.empty(rgb.shape[:-1])
    residual = np.empty_like(levels)
    for i in range(0, len(x), 24):
        diff = rgb[i : i + 24, :, None, :] - legend
        d2 = np.sum(diff * diff, axis=-1)
        j = np.argmin(d2, axis=-1)
        levels[i : i + 24] = full * (bottom - top - 3 - j) / (bottom - top)
        residual[i : i + 24] = np.sqrt(d2.min(axis=-1))
    valid = residual <= 24
    # The published speed plot has solid clipped-maroon patches. Its legend
    # ends in a lighter colour. Keep a second, explicit reading of that plateau.
    clipped = (np.linalg.norm(rgb - [158, 1, 66], axis=-1) <= 7) & (full == 10)
    return levels, valid, clipped


def compare(w, eligible, img, dx, dy):
    speed, valid, plateau = readout(img, 1385, 1669, 10, dx, dy)
    direction, seen, _ = readout(img, 1836, 2120, 360, dx, dy)
    s = abs(w)
    common = eligible & valid & seen & (s >= 2)
    obs = -np.exp(-1j * np.deg2rad(direction)) * 1j
    options = [(w.conj() if i >= 4 else w) * 1j ** (i % 4) for i in range(8)]
    ref = eligible & seen & (s >= 2) & (CENTRES[:, None] < 24)
    test_rotation = np.angle(np.mean(np.exp(1j * np.angle((obs * w.conj())[ref]))))

    def score(a, b):
        window = (CENTRES[:, None] >= a) & (CENTRES[:, None] < b)
        speed_mask = eligible & valid & window
        mask = common & window

        def avg(e, keep=mask):
            return round(float(e[keep].mean()), 5) if keep.any() else None

        # A directional diagnostic avoiding any velocity-colour selection.
        open_panel = eligible & seen & window & (s >= 2)
        red = plateau & eligible & window
        angles = np.angle(obs * w.conj())
        phasor = np.mean(np.exp(1j * angles[open_panel])) if open_panel.any() else None
        diagnostic = dict(
            n=int(open_panel.sum()),
            n_maroon=int(red.sum()),
            alignment_day_13_deg=round(float(np.rad2deg(test_rotation)), 5),
            day_13_angle_mae_deg=avg(
                abs(np.angle(obs * (np.exp(1j * test_rotation) * w).conj(), deg=True)),
                open_panel,
            ),
            speed_on_maroon=avg(s, red),
            signed_rotation_deg=round(float(np.angle(phasor, deg=True)), 5)
            if phasor is not None
            else None,
            concentration=round(float(abs(phasor)), 5) if phasor is not None else None,
            raw_mean_angle_deg=avg(abs(np.rad2deg(angles)), open_panel),
            quarter_mean_angle_deg=avg(
                abs(np.angle(obs * (1j * w).conj(), deg=True)), open_panel
            ),
        )
        return dict(
            direction_only=diagnostic,
            n_speed=int(speed_mask.sum()),
            n_vector=int(mask.sum()),
            speed_mae_display_capped=avg(abs(np.minimum(10, s) - speed), speed_mask),
            vector_speed=avg(s),
            circular_mae_degrees={
                key: avg(abs(np.angle(obs * z.conj(), deg=True)))
                for key, z in zip(LABELS, options, strict=True)
            },
        )

    return {
        name: score(start, end)
        for name, start, end in [
            ("campaign", 0, 48),
            ("day_13", 0, 24),
            ("day_14", 24, 48),
            ("13am", 0, 12),
            ("13pm", 12, 24),
            ("14am", 24, 36),
            ("14pm", 36, 48),
            ("first", 31, 32),
            ("second", 36.75, 38.25),
        ]
    }


def solve(a):
    w, eligible, n = load(a.archives / "original.zip")
    img = pixels(a.paper)
    # For 10-minute averages in a 48 h panel, a horizontal pixel is about 106 seconds.
    main = compare(w, eligible, img, 0, 0)
    sweep = {
        f"{x},{y}": compare(w, eligible, img, x, y)["campaign"]
        for x, y in [(-2, 0), (2, 0), (0, -2), (0, 2)]
    }
    check = dict(
        paper=PAPER,
        lidar=LIDAR,
        profiles=int(n.sum()),
        eligible=int(eligible.sum()),
        selection="Gate 335–685 m ASL, paired fraction >= 0.5. Direction requires mean speed >= 2 m/s and readable pixels in both panels.",
        pixels={
            "fig7d": [147.5, 1773.5, 1385, 1669],
            "fig7e": [147.5, 1773.5, 1836, 2120],
            "vertical_range": [200, 1400],
            "capped_speed": 10,
            "max_rgb_distance": 24,
        },
        panels=main,
        register_shift=sweep,
    )
    for key, v in main.items():
        print(
            key,
            v["n_vector"],
            v["speed_mae_display_capped"],
            list(v["circular_mae_degrees"].values()),
            flush=True,
        )
    file = ROOT / "data/axes.json"
    serial = (
        json.dumps(check, sort_keys=True, ensure_ascii=False, indent=2, allow_nan=False)
        + "\n"
    )
    if a.write:
        file.write_text(serial)
    require(serial == file.read_text(), "Re-run disagrees with axes ledger")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archives", type=Path)
    p.add_argument("paper", type=Path)
    p.add_argument("--write", action="store_true")
    solve(p.parse_args())
