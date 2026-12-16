"""Paired point comparisons in Piedmont. Each observation is at the UTC hour mark."""

import argparse
import json
from pathlib import Path
import sys
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from get_icon import read_checked, LAT, LON, LOWER

sys.path.append(str(Path(__file__).resolve().parents[2] / "scripts"))
from skill_check import metrics, observations, read


def study(project, cache, folder, output):
    wrf = project / "Transport/Coastal_December/WRF"
    sys.path[:0] = [str(wrf / "scripts")]
    from extract import CRS, bracket_interpolate

    ref = read(wrf / "Network/data/piemonte.json")["stations"]
    r = read(folder / "piemonte-window.json")["instruments"]
    published = read(folder / "piemonte-scores.json")["stations"]
    ids = [k for k in sorted(ref) if ref[k]["eligible"]]
    if set(ref) != set(r) or len(ids) != 8:
        raise ValueError("Network mismatch")
    xy = np.array([(ref[k]["latitude"], ref[k]["longitude"]) for k in ids])
    with np.load(folder / "surface.npz") as f, np.load(wrf / "data/native-5.npz") as g:
        stamps = f["utc"][:-1].tolist()
        s, d, v = observations([r[k]["hours"] for k in ids], stamps)
        raw = f["wind"][:-1].astype(float)
        points = np.c_[g["x_m"].ravel(), g["y_m"].ravel()]
        prediction = bracket_interpolate(
            points,
            (raw[:, 0] + 1j * raw[:, 1]).reshape(len(stamps), -1),
            np.column_stack(CRS.transform(*xy[:, ::-1].T)),
        )
    parts = []
    ti = []
    for j in (5199, 5200):
        (r1, a), (r2, b) = [read_checked(cache / "ICON", k, j) for k in LOWER]
        i0, i1, j0, j1 = r1["crop"]
        vec = (
            -1j
            * np.round(a.astype(float), 1)
            * np.exp(-1j * np.deg2rad(b.astype(float)))
        )
        parts.append(RegularGridInterpolator((LAT[j0:j1], LON[i0:i1]), vec)(xy).T)
        ti.extend(
            [
                str(
                    np.datetime64("1970-01-01T00:00:00")
                    + np.timedelta64(96 * j + h, "h")
                )
                + "Z"
                for h in range(96)
            ]
        )
    if ti[: len(stamps)] != stamps:
        raise ValueError("Interval mismatch")
    alternate = np.concatenate(parts)[: len(stamps)]
    common = np.isfinite(d) & (abs(prediction) >= 0.5) & (abs(alternate) >= 0.5)
    scores = {}
    for j, k in enumerate(ids + ["pooled"]):

        def sel(x):
            return x[:, j] if k != "pooled" else x.ravel()

        obs = sel(s)
        entry = dict(
            name=ref[k]["name"] if k != "pooled" else None,
            coverage=int(np.isfinite(obs).sum()),
        )
        if entry["coverage"]:
            for name, field in (("wrf", prediction), ("icon", alternate)):
                entry[name] = metrics(
                    obs, sel(d), sel(v), abs(sel(field)), sel(field), sel(common)
                )
            if k != "pooled":
                np.testing.assert_allclose(
                    entry["wrf"]["mae_m_s"],
                    published[k]["mae_m_s"],
                    rtol=0,
                    atol=1.0e-10,
                )
            print(
                k,
                entry["name"],
                entry["coverage"],
                "paired MAE",
                *[round(entry[n]["mae_m_s"], 3) for n in ("wrf", "icon")],
            )
        scores[k] = entry
    output.write_text(
        json.dumps(scores, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("project", "cache", "verification", "out"):
        p.add_argument(key, type=Path)
    args = p.parse_args()
    study(args.project, args.cache, args.verification, args.out)
