"""Independent, on-the-hour Piedmont observations, using only eligible 10 m masts."""

import argparse
from collections import Counter
import json
from pathlib import Path
import sys
import time

import numpy as np

from acquire_window import times
from skill_check import metrics, observations, read


def capture(wrf, cache, output):
    import piemonte as p

    baseline = read(wrf / "Network/data/piemonte.json")
    cache.mkdir(parents=True, exist_ok=True)
    records = {}
    for key, station in baseline["stations"].items():
        code = key.removeprefix(p.PREFIX)
        expected = {
            "geometry": {
                "type": "Point",
                "coordinates": [
                    station[k] for k in ("longitude", "latitude", "elevation_m")
                ],
            }
        }
        v, info_v = p.load_feed(cache, code, "velv", expected)
        d, info_d = p.load_feed(cache, code, "dirv", expected)
        hm = info_v["sensor_altitude"]
        hd = info_d["sensor_altitude"]
        if [hm, hd] != [station["anemometer_height_m"], station["direction_height_m"]]:
            raise ValueError(f"{key}: sensor heights changed")
        hours = {}
        for step in times():
            mark = step.isoformat(timespec="minutes")
            a, b = v.get(mark), d.get(mark)
            speed, bearing = p.valid(a), p.valid(b)
            if speed is not None and speed < 0:
                raise ValueError(f"{key}: negative speed")
            hours[step.isoformat() + "Z"] = dict(
                **p.pair(speed, 360 if bearing == 0 else bearing),
                speed_flag=p.flag(a),
                direction_flag=p.flag(b),
            )
        records[key] = dict(speed=info_v, direction=info_d, hours=hours)
        print(
            key,
            station["name"],
            Counter(r["speed_flag"] for r in hours.values()),
            flush=True,
        )
        time.sleep(0.25)
    p.save(
        output / "piemonte-window.json",
        dict(
            instruments=records,
            guide=p.GUIDE,
            sampling="UTC hour mark, OK/0 only, not merged with Ligurian hourly means",
        ),
    )


def check(wrf, data):
    from extract import CRS, bracket_interpolate

    cols = read(data / "piemonte-window.json")["instruments"]
    ref = read(wrf / "Network/data/piemonte.json")["stations"]
    if set(ref) != set(cols):
        raise ValueError("Incomplete station roster")
    obs = [k for k in sorted(cols) if ref[k]["eligible"]]
    coords = np.array(
        [CRS.transform(ref[k]["longitude"], ref[k]["latitude"]) for k in obs]
    )
    with np.load(data / "surface.npz") as f, np.load(wrf / "data/native-5.npz") as g:
        stamps = f["utc"][:-1].tolist()
        s, d, v = observations([cols[k]["hours"] for k in obs], stamps)
        raw = f["wind"][:-1].astype(float)
        points = np.c_[g["x_m"].ravel(), g["y_m"].ravel()]
        prediction = bracket_interpolate(
            points, (raw[:, 0] + 1j * raw[:, 1]).reshape(len(stamps), -1), coords
        )
    out = {"possible": int(s.size), "stations": {}}
    for j, key in enumerate(obs + ["pooled"]):

        def flatten(x):
            return x.ravel() if key == "pooled" else x[:, j]

        if not np.isfinite(flatten(s)).any():
            out["stations"][key] = dict(name=ref[key]["name"], pairs=0)
            continue
        row = metrics(
            flatten(s),
            flatten(d),
            flatten(v),
            abs(flatten(prediction)),
            flatten(prediction),
            np.isfinite(flatten(d)),
        )
        if key == "pooled":
            out["scores"] = row
        else:
            out["stations"][key] = dict(name=ref[key]["name"], **row)
    print(out["scores"])
    (data / "piemonte-scores.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("project", "data"):
        p.add_argument(key, type=Path)
    p.add_argument("--capture", type=Path)
    args = p.parse_args()
    wrf = args.project.resolve() / "Transport/Coastal_December/WRF"
    sys.path[:0] = [str(wrf / "Network/scripts"), str(wrf / "scripts")]
    if args.capture:
        capture(wrf, args.capture, args.data)
    else:
        check(wrf, args.data)
