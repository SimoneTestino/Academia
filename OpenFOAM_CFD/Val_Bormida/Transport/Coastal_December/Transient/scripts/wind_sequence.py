"""Hourly conservative regional carriers. Apply the same exclusions in every interval."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import sys
import tempfile

import numpy as np

CENTRES = {5: 8, 8: 11}
FIELDS = ("u_east_m_s", "v_north_m_s", "w_m_s")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def stamp(day, hour):
    return f"2026-12-{day:02d}T{hour:02d}:00:00Z"


def setup(project, native):
    cc = project / "Transport/Coastal_December"
    sys.path[:0] = [
        str(cc / "scripts"),
        str(cc / "Conditioning/scripts"),
        str(cc / "WRF/scripts"),
    ]
    import regional_results as rr
    import condition

    condition.rr = rr
    rr.modules(project)
    geo = condition.Geometry(native, cc)
    return cc, rr, condition, geo


def read_forcing(day, hour, profiles, work, records, upper=None):
    import extract

    stem = f"{day:02d}-{hour:02d}"
    name = profiles / f"{stem}.npz"
    item = records[stamp(day, hour)]
    with np.load(name) as a:
        sha = hashlib.sha256()
        for k in sorted(a.files):
            if a[k].dtype.kind == "f":
                sha.update(k.encode() + b" " + a[k].astype("<f8").tobytes())
        if str(a["utc"]) != item["utc"] or sha.hexdigest() != item["arrays_sha256"]:
            raise ValueError(f"{stem}: unregistered meteorology")
        pbl = {k: a[k] for k in ("x_m", "y_m", "PBLH", "UST", "HFX", "PSFC", "T2")}
    if upper:
        import upper_grid

        folder, index = upper
        name = upper_grid.extend(
            item,
            name,
            folder / name.name,
            work / ("extended-" + name.name),
            index[item["utc"]],
        )
        extract.LEVELS = np.r_[
            extract.LEVELS[extract.LEVELS <= 4500], 5000, 5750, 6500, 7500, 8250, 9000
        ]
    extract.remap(name, work, stem)
    with np.load(work / f"{stem}.npz") as met:
        out = {k: met[k] for k in met.files}
    return out, pbl


def reference(native, work, utc):
    # project_wrf requires the original grid registry, not a rescaled copy of the mesh.
    p = work / "wind-5"
    p.mkdir()
    for name in ("0", "mesh_input.npz", "constant"):
        (p / name).symlink_to((native / "wind-5" / name).resolve())
    cfg = json.loads((native / "wind-5/input.json").read_text())
    cfg["forcing"] = {"utc": utc}
    (p / "input.json").write_text(json.dumps(cfg))


def add_anchor(field, geo, condition, ref, obs):
    vec = condition.velocity(obs)
    if vec is None:
        return field, None
    xy = complex(*condition.TO_GRID.transform(ref["longitude"], ref["latitude"]))
    h = float(geo.sample(geo.ground, xy))
    w = np.exp(
        -0.5
        * (
            (abs(geo.xy - xy) / condition.DISTANCE) ** 2
            + ((geo.ground - h) / condition.TERRAIN) ** 2
        )
    )
    inc = vec - geo.wind(field, xy)
    corr = (inc * w * geo.grid_rotation)[..., None] * np.exp(
        -np.maximum(geo.agl - 10, 0) / condition.HEIGHT
    )
    out = field.copy()
    out[..., 0] += corr.real
    out[..., 1] += corr.imag
    return out, {"observed": obs, "increment_en": [float(inc.real), float(inc.imag)]}


def summarize_pbl(geo, pair):
    import extract

    result = {}
    points = np.c_[pair[0]["x_m"].ravel(), pair[0]["y_m"].ravel()]
    target = np.c_[geo.xy.real.ravel(), geo.xy.imag.ravel()]
    for k in ("PBLH", "UST", "HFX", "PSFC", "T2"):
        values = 0.5 * (pair[0][k] + pair[1][k])
        result[k] = extract.bracket_interpolate(points, values.ravel(), target).reshape(
            geo.ground.shape
        )
    return result


def produce(a):
    cc, rr, c, geo = setup(a.project, a.native)
    import project_wrf

    upper = None
    if a.carrier == "elevated":
        import upper_grid

        if not (a.aloftdir and a.uppergrid):
            raise ValueError("Both --aloftdir and --uppergrid are required")
        a.native = a.uppergrid.resolve()
        geo = upper_grid.geometry(c, rr, a.native)
        upper = (
            a.aloftdir,
            {r["utc"]: r for r in rr.read(a.data / "aloft.json")["hours"]},
        )

    stations = rr.read(a.stations)
    if len(stations["stations"]) != 19 or any(
        len(r["hours"]) != 96 for r in stations["stations"].values()
    ):
        raise ValueError(
            "Supply the 96-hour station export from Network/scripts/network.py"
        )
    anchor = rr.read(cc / "WRF/Network/data/context.json")["stations"]["1043"]
    reports = rr.read(a.verification / "valley.json")["hours"]
    records = {r["utc"]: r for r in rr.read(a.data / "profiles.json")["hours"]}
    if len(records) != 26:
        raise ValueError("Both complete weather sequences are required")
    icon = None
    if a.carrier in ("icon_surface", "icon_levels"):
        from regional_carrier import Carrier

        if not a.icon:
            raise ValueError(
                "Supply the local ICON crop directory for this experiment."
            )
        icon = Carrier(geo, c.TO_MAP.transform, a.icon, a.carrier == "icon_levels")
    a.output.mkdir(exist_ok=True, parents=True)
    for day in a.days:
        centre = CENTRES[day]
        for hour in range(centre - 6, centre + 6):
            utc = stamp(day, hour)
            label = f"{day:02d}-{hour:02d}"
            receipt = a.output / (label + ".json")
            final = a.output / (label + ".phi.gz")
            if receipt.exists():
                row = rr.read(receipt)
                if (
                    row["utc"] != utc
                    or row["carrier"] != a.carrier
                    or digest(final) != row["archive_sha256"]
                    or row["profiles"]
                    != [
                        records[stamp(day, t)]["arrays_sha256"]
                        for t in (hour, hour + 1)
                    ]
                ):
                    raise ValueError("Unrecognised intermediate field")
                continue
            with tempfile.TemporaryDirectory(dir=a.output) as tmp:
                work = Path(tmp)
                pair = [
                    read_forcing(day, h, a.profiles, work, records, upper)
                    for h in (hour, hour + 1)
                ]
                ref = pair[0][0]
                for k in ("x_m", "y_m", "z_agl_m", "ground_wrf_m"):
                    np.testing.assert_array_equal(ref[k], pair[1][0][k])
                for k in FIELDS:
                    ref[k] = 0.5 * (ref[k].astype(float) + pair[1][0][k].astype(float))
                np.savez(work / "mean.npz", **ref)
                reference(a.native, work, utc)
                project_wrf.imported_wind(a.project, work, work / "mean.npz", "5")
                raw = geo.read(work / "wrf-5/0/Uwrf")
                rows, _ = c.stations_for_day(stations, utc, geo)
                extra = None
                grid = None
                if icon:
                    mod, grid = icon.import_wind(utc, geo, raw, c.HEIGHT)
                    donors = []
                else:
                    mod, donors = c.innovate(geo, raw, rows, c.HOLDOUT)
                if a.carrier == "anchor":
                    mod, extra = add_anchor(mod, geo, c, anchor, reports[utc])
                    if extra:
                        donors.append("OPAS1043")
                case = work / "analysis"
                checked = c.project(case, work, "5", geo, mod, donors, c.HOLDOUT)
                projected = geo.read(case / "0/U")
                samples = {}
                for code in c.HOLDOUT:
                    xy = c.position(rows[code])
                    obs = rows[code]["observed"]
                    samples[code] = {
                        "observed": obs,
                        **{
                            name: c.diagnostics(geo.wind(field, xy), obs)
                            for name, field in (
                                ("wrf_midpoint", raw),
                                ("pre_projection", mod),
                                ("projected", projected),
                            )
                        },
                    }
                if set(samples) & set(donors):
                    raise ValueError("Test observation used as an input")
                stack_wind = {}
                for key, xy in stations["pilot_sites_m"].items():
                    p = complex(*xy)
                    col = geo.sample(projected[..., :2], p)
                    u, v = [np.interp(60, geo.sample(geo.agl, p), vec) for vec in col.T]
                    stack_wind[key.lower()] = dict(
                        utm_m_s=[float(u), float(v)], speed_m_s=float(np.hypot(u, v))
                    )
                pbl = summarize_pbl(geo, [q[1] for q in pair])
                # Two transparent physical checks on the WRF diagnostics, not a TKE closure.
                if (pbl["UST"] < 0).any() or (pbl["PBLH"] < 0).any():
                    raise ValueError("Invalid WRF PBL variables")
                np.savez_compressed(
                    a.output / (label + ".wind.npz"), uvw=projected.astype("f4"), **pbl
                )
                with (
                    (case / "0/phi").open("rb") as src,
                    gzip.GzipFile(
                        filename=str(final), mode="wb", compresslevel=2, mtime=0
                    ) as f,
                ):
                    shutil.copyfileobj(src, f)
                rr.save(
                    receipt,
                    dict(
                        utc=utc,
                        carrier=a.carrier,
                        projection=checked,
                        profiles=[
                            records[stamp(day, t)]["arrays_sha256"]
                            for t in (hour, hour + 1)
                        ],
                        archive_sha256=digest(final),
                        **(
                            {
                                "upper_profiles": [
                                    upper[1][stamp(day, h)]["arrays_sha256"]
                                    for h in (hour, hour + 1)
                                ]
                            }
                            if upper
                            else {}
                        ),
                        anchor=extra,
                        **({"icon": grid} if grid else {}),
                        site_wind_at_60_m=stack_wind,
                        withheld=samples,
                    ),
                )
                print("Conservative hour", utc, a.carrier, flush=True)
        rr.save(
            a.data / f"wind-{day}-{a.carrier}.json",
            [
                rr.read(a.output / f"{day:02d}-{h:02d}.json")
                for h in range(centre - 6, centre + 6)
            ],
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in (
        "project",
        "native",
        "profiles",
        "verification",
        "stations",
        "data",
        "output",
    ):
        p.add_argument(key, type=lambda s: Path(s).resolve())
    p.add_argument(
        "--carrier",
        choices=["regional", "anchor", "icon_surface", "icon_levels", "elevated"],
        default="regional",
    )
    p.add_argument("--icon", type=Path)
    p.add_argument("--aloftdir", type=Path)
    p.add_argument("--uppergrid", type=Path)
    p.add_argument("--days", type=int, nargs="+", default=[5, 8], choices=[5, 8])
    produce(p.parse_args())
