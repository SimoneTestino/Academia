"""Audit the winds driving transport. Three primary stations are held out of all five local projections."""

import argparse
from pathlib import Path
import json
import sys
import hashlib

import numpy as np
from pyproj import Proj, Transformer
from scipy.interpolate import RegularGridInterpolator
from wind_sequence import CENTRES, stamp, digest

CARRIERS = ("regional", "anchor", "icon_surface", "icon_levels", "elevated")
UNASSIMILATED = ("icon_surface", "icon_levels")


def evaluate(obs, fields, span):
    from skill_check import metrics

    s, d, w = [r[span] for r in obs]
    speeds = {k: abs(x[span]) for k, x in fields.items()}
    common = np.isfinite(d)
    for v in speeds.values():
        common &= v >= 0.5
    output = {}
    for k, x in fields.items():
        score = metrics(s, d, w, speeds[k], x[span], common)
        score["resolved_when_observed"] = int(np.isfinite(d).sum())
        output[k] = score
    return output


def validate_velocity(vel, r, code):
    sample = r["withheld"][code]["projected"]
    np.testing.assert_allclose(abs(vel), sample["speed_m_s"], rtol=0, atol=2.0e-6)
    if sample["from_deg"] is not None:
        theta = np.angle(-1j * np.conj(vel), deg=True)
        if abs((theta - sample["from_deg"] + 180) % 360 - 180) > 0.0001:
            raise ValueError(f"{code}: the bearing at {r['utc']} is inconsistent")


def read_carriers(args):
    cc = args.project / "Transport/Coastal_December"
    sys.path.insert(0, str(args.verification / "scripts"))
    from skill_check import observations, PRIMARY

    stations = json.loads(args.network.read_bytes())["stations"]
    base = json.loads((cc / "WRF/Network/data/stations.json").read_bytes())["stations"]
    if set(stations) != set(base) or len(base) != 19:
        raise ValueError("Missing or repeated stations")
    codes = list(PRIMARY) + sorted(set(stations) - set(PRIMARY))
    coords = np.array([(base[k]["longitude"], base[k]["latitude"]) for k in codes])
    x, y = Transformer.from_crs(4326, 32632, always_xy=True).transform(*coords.T)
    convergence = Proj(32632).get_factors(*coords.T).meridian_convergence
    rot = np.exp(1j * np.deg2rad(convergence))
    with np.load(cc / "data/mesh.npz") as mesh:
        grid = (mesh["y_m"], mesh["x_m"])
        heights = mesh["z_msl_m"][:, :, 0]
        surface = mesh["ground_m"].astype(float)
        ground = (
            surface[:-1, :-1] + surface[1:, :-1] + surface[:-1, 1:] + surface[1:, 1:]
        ) * 0.25

    def interp(field):
        return RegularGridInterpolator(grid, field)(np.c_[y, x])

    agl = interp(heights - ground)
    if not ((agl > 9) & (agl < 11)).all():
        raise ValueError("Expected near-surface layer around 10 metres")
    time = [(d, i) for d, h in CENTRES.items() for i in range(h - 6, h + 6)]
    ts = [stamp(d, i) for d, i in time]
    obs = observations([stations[k]["hours"] for k in codes], ts)
    data = {}
    for c in CARRIERS:
        report = []
        for d in CENTRES:
            report += json.loads((args.data / f"wind-{d}-{c}.json").read_bytes())
        if [r["utc"] for r in report] != ts:
            raise ValueError(f"{c}: time sequence mismatch")
        forecast = []
        for (day, hour), r in zip(time, report, strict=True):
            loc = args.sequence / c / f"{day:02d}-{hour:02d}"
            donors = r["projection"]["donors"]
            if set(donors) & set(PRIMARY) or (c in UNASSIMILATED and donors):
                raise ValueError(f"{c}: test instruments must not inform the analysis")
            if digest(loc.with_suffix(".phi.gz")) != r["archive_sha256"]:
                raise ValueError("Air flux changed")
            path = loc.with_suffix(".wind.npz")
            complete = path.exists()
            with np.load(path if complete else loc.with_suffix(".check.npz")) as source:
                if (
                    not complete
                    and str(source["phi_sha256"]) != r["projection"]["sha256"]["phi"]
                ):
                    raise ValueError("Surface sample is not from this projection")
                field = (
                    source["uvw"][:, :, 0, :2].astype(float)
                    if complete
                    else source["surface"].astype(float)
                )
                if field.shape != (130, 121, 2) or not np.isfinite(field).all():
                    raise ValueError("Invalid horizontal surface slice")
                local = interp(field[..., 0] + 1j * field[..., 1]) / rot
            for j, k in enumerate(PRIMARY):
                if r["withheld"][k]["observed"] != stations[k]["hours"][r["utc"]]:
                    raise ValueError("Station pairing error")
                validate_velocity(local[j], r, k)
            forecast.append(local)
        data[c] = np.array(forecast)
    sites = {}
    for j, k in enumerate(codes):
        measured = [a[:, j] for a in obs]
        subset = CARRIERS if k in PRIMARY else UNASSIMILATED
        methods = {c: data[c][:, j] for c in subset}
        table = {}
        for period, span in [
            ("together", slice(None)),
            ("5", slice(0, 12)),
            ("8", slice(12, 24)),
        ]:
            if np.isfinite(measured[0][span]).any():
                table[period] = evaluate(measured, methods, span)
        sites[k] = dict(
            name=stations[k]["name"],
            elevation_m=stations[k]["elevation_m"],
            grid_elevation_m=float(interp(ground)[j]),
            first_layer_m=float(agl[j]),
            scores=table,
        )
    # The secondary sites have no part in the two ICON runs. Other carriers cannot be scored there.
    networks = {}
    for key, models, span in [
        ("fixed_three", CARRIERS, slice(0, 3)),
        ("all", UNASSIMILATED, slice(None)),
    ]:
        networks[key] = evaluate(
            [a[:, span].ravel() for a in obs],
            {c: data[c][:, span].ravel() for c in models},
            slice(None),
        )
    out = dict(
        utc=ts,
        methods=CARRIERS,
        scores=networks,
        stations=sites,
        station_observation_digest=hashlib.sha256(
            np.stack(obs[:2]).astype("<f8").tobytes()
        ).hexdigest(),
    )
    (args.data / "projected-wind.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    )
    for group, record in networks.items():
        for k, r in record.items():
            print(
                group,
                k,
                r["pairs"],
                round(r["mae_m_s"], 3),
                round(r["nmae"], 3),
                round(r["direction_mae_deg"], 1),
                r["false_calms"],
            )
    for k in PRIMARY:
        print(
            k,
            [
                [c, round(r["nmae"], 3)]
                for c, r in sites[k]["scores"]["together"].items()
            ],
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("project", "verification", "network", "sequence", "data"):
        p.add_argument(key, type=lambda s: Path(s).resolve())
    read_carriers(p.parse_args())
