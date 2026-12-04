"""Descriptive independent monthly speed check against the two published, unchanged wind fields."""

import json
import os
import sys
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
from acquire import CACHE, HERE, STATIONS
from pyproj import Proj, Transformer
from summarise import parse, read_meta

sys.path.insert(0, str(HERE.parent / "scripts"))
from analyse import directions, field
from solve import EAST, NORTH, SOUTH, WEST
from weather import CAP, SECTORS


def main():
    op = {}
    for v in json.loads((CAP / "1043.json").read_bytes()):
        if (
            v["VALIDAZIONE"] == "OPERATORE_PRIMO_LIVELLO"
            and v["VEL. VENTO"] is not None
            and v["DIR. VENTO"] is not None
        ):
            op[datetime.strptime(v["STR_DATA_OSSERVAZIONE"], "%d-%m-%Y %H")] = (
                float(v["VEL. VENTO"]),
                float(v["DIR. VENTO"]),
            )
    records = {}
    tf = Transformer.from_crs(4326, 32632, always_xy=True)
    for code, station in STATIONS.items():
        obs, _counts, receipt = parse(CACHE / (code + "_2026_11.csv"))
        lon, lat, height = read_meta(code)
        E, N = tf.transform(lon, lat)
        assert WEST < E < EAST and SOUTH < N < NORTH
        info = {
            "name": station,
            "lon": lon,
            "lat": lat,
            "utm": [E, N],
            "elevation_m": height,
            "mast_height_m": None,
            "sha256": receipt["sha256"],
            "observed_speed_hours": len(obs["speed"]),
            "reported_direction_hours": len(obs["direction"]),
            "scenarios": {},
        }
        for sector in ("NW", "SE"):
            cfg, c, u, g, qa = field(
                Path(os.environ.get("BORMIDA_WIND_RUNS", HERE.parent / "runs"))
                / (sector + "_60")
            )
            j, i = int((N - SOUTH) / cfg["cell_m"]), int((E - WEST) / cfg["cell_m"])
            U = u[0, j, i]
            ground = float(g[j : j + 2, i : i + 2].mean())
            hspd = float(np.hypot(*U[:2]))
            conv = Proj("EPSG:32632").get_factors(lon, lat).meridian_convergence
            model = {
                "speed": hspd,
                "from_true_deg": directions(*U[:2], conv),
                "u_grid": v3(U),
                "ground_m": ground,
                "model_cell_agl_m": c[0, j, i, 2] - ground,
                "station_to_cell_m": float(
                    np.hypot(E - WEST - c[0, j, i, 0], N - SOUTH - c[0, j, i, 1])
                ),
                "nearest_domain_boundary_m": float(
                    min(E - WEST, EAST - E, N - SOUTH, NORTH - N)
                ),
                "sha256_U": qa["U_sha256"],
            }
            pairs = {}
            for lag, label in (
                (0, "OPAS_reported_as_UTC"),
                (1, "OPAS_reported_as_CET"),
                (2, "OPAS_CET_plus_interval_end"),
            ):
                cond = [
                    dt
                    for dt in obs["speed"]
                    if (v := op.get(dt + timedelta(hours=lag))) is not None
                    and v[0] >= 0.5
                    and SECTORS[int(((v[1] + 22.5) % 360) // 45)] == sector
                ]
                speeds = np.array([obs["speed"][t] for t in cond])
                dirs = np.array(
                    [
                        obs["direction"][t]
                        for t in cond
                        if t in obs["direction"]
                        and 0 < obs["direction"][t] <= 360
                        and obs["speed"][t] >= 0.5
                    ]
                )
                dir_r = np.radians(dirs)
                vec = np.mean(np.exp(1j * dir_r)) if len(dirs) else None
                summary = {
                    "n": len(cond),
                    "q25_m_s": float(np.percentile(speeds, 25)),
                    "median_m_s": float(np.median(speeds)),
                    "q75_m_s": float(np.percentile(speeds, 75)),
                    "model_minus_observed_median_m_s": float(hspd - np.median(speeds)),
                    "valid_direction_n": len(dirs),
                    "from_direction_circular_mean_deg": float(
                        np.degrees(np.angle(vec)) % 360
                    )
                    if vec is not None
                    else None,
                    "direction_resultant": float(abs(vec)) if vec is not None else None,
                }
                pairs[label] = summary
            info["scenarios"][sector] = {
                "model": model,
                "conditional_observations": pairs,
            }
        records[code] = info
    data = {
        "period": "2026-11",
        "explanation": "Two fixed steady cases; no hour-by-hour forecast. OMIRL intervals use UTC starts. OPAS times lack offsets/bounds; alternative shifts retain only timestamps within observed November.",
        "stations": records,
    }
    (CACHE / "november-check.json").write_text(
        json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    )
    for s in records.values():
        print(
            s["name"],
            {
                k: (
                    v["model"]["speed"],
                    [
                        (x["n"], x["median_m_s"])
                        for x in v["conditional_observations"].values()
                    ],
                )
                for k, v in s["scenarios"].items()
            },
        )


def v3(a):
    return [float(v) for v in a]


if __name__ == "__main__":
    main()
