"""Station-excluded, terrain-weighted WRF innovations and native OpenFOAM replay."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime

import numpy as np
from pyproj import Proj, Transformer
from scipy.interpolate import RegularGridInterpolator

HOLDOUT = ("ME00338", "ME00200", "ME00045")
METHODS = ("raw", "rans", "wrf", "innovation", "conditioned")
DISTANCE, TERRAIN, HEIGHT = 10000.0, 200.0, 150.0
CLEARANCE, CALM = 1000.0, 0.5
UTM = Proj("EPSG:32632")
TO_GRID = Transformer.from_crs(4326, 32632, always_xy=True)
TO_MAP = Transformer.from_crs(32632, 4326, always_xy=True)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sample_digest(network, days):
    # A two-episode public extract and the longer source file must hash identically
    # when the actual station observations used in the solver agree.
    payload = {}
    for d, info in sorted(days.items()):
        station_inputs = {}
        stamp = datetime.fromisoformat(
            info["interval_utc"].replace("Z", "+00:00")
        ).strftime("%Y-%m-%dT%H:%M:%SZ")
        for code in info["stations"]:
            s = network["stations"][code]
            obs = s["hours"][stamp]
            row = {k: s[k] for k in ("longitude", "latitude", "eligible")}
            row.update({k: obs[k] for k in ("speed_m_s", "from_deg")})
            station_inputs[code] = row
        payload[stamp] = station_inputs
    return hashlib.sha256(
        json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def run_solver(solver, case, log):
    env = os.environ.copy()
    if env.get("WIND_FOAM_LIBRARY_PATH"):
        env["DYLD_LIBRARY_PATH"] = env["WIND_FOAM_LIBRARY_PATH"]
    with (case / log).open("w") as stream:
        subprocess.run(
            [solver, "-case", str(case)],
            env=env,
            check=True,
            stdout=stream,
            stderr=subprocess.STDOUT,
        )


def rotation(lon, lat):
    return np.exp(1j * np.deg2rad(UTM.get_factors(lon, lat).meridian_convergence))


def velocity(obs):
    speed, bearing = obs["speed_m_s"], obs["from_deg"]
    if speed == 0:
        return 0j
    if speed < CALM or bearing is None:
        return None
    return -1j * speed * np.exp(-1j * np.deg2rad(bearing))


def diagnostics(vector, obs):
    speed = float(abs(vector))
    angle = (
        float(np.degrees(np.angle(-1j * np.conj(vector))) % 360)
        if speed >= CALM
        else None
    )
    error = speed - obs["speed_m_s"]
    bearing = obs["from_deg"] if obs["speed_m_s"] >= CALM else None
    return dict(
        speed_m_s=speed,
        from_deg=angle,
        bias_m_s=error,
        abs_pct=100 * abs(error) / obs["speed_m_s"] if obs["speed_m_s"] > 0 else None,
        dir_error_deg=(
            abs((angle - bearing + 180) % 360 - 180)
            if bearing is not None and angle is not None
            else None
        ),
        vector_error_m_s=(
            float(abs(vector - velocity(obs))) if velocity(obs) is not None else None
        ),
    )


def group(x, y):
    return "group" + str(int((x // 10000 + 2 * (y // 10000)) % 5))


class Geometry:
    def __init__(self, native, coastal):
        mesh = coastal / "data/mesh.npz"
        check = rr.read(coastal / "data/mesh-check.json")
        if digest(mesh) != check["ordered_mesh_npz_sha256"]:
            raise ValueError("Check coastal mesh export")
        for key, sha in check["native_sha256"].items():
            if digest(native / "wind-5" / key) != sha:
                raise ValueError(f"Native mesh differs from registered mesh: {key}")
        centres, self.ids = rr.grid(native / "wind-5")
        with np.load(mesh) as data:
            self.x, self.y = data["x_m"], data["y_m"]
            h = data["ground_m"].astype(float)
        self.ground = (h[1:, 1:] + h[1:, :-1] + h[:-1, 1:] + h[:-1, :-1]) / 4
        self.agl = centres[..., 2] - self.ground[..., None]
        self.xy = self.x[None, :] + 1j * self.y[:, None]
        self.grid_rotation = rotation(*TO_MAP.transform(self.xy.real, self.xy.imag))

    def sample(self, a, xy):
        return RegularGridInterpolator((self.y, self.x), a)([[xy.imag, xy.real]])[0]

    def wind(self, field, xy):
        u, v = self.sample(field[:, :, 0, :2], xy)
        return (u + 1j * v) / rotation(*TO_MAP.transform(xy.real, xy.imag))

    def read(self, path):
        from diagnostics import native_centres

        a = native_centres(path, rr.N)[self.ids]
        if a.shape != (130, 121, 13, 3) or not np.isfinite(a).all():
            raise ValueError(f"Invalid native field {path.name}")
        return a

    def write(self, source, target, field):
        if not np.isfinite(field).all():
            raise ValueError("Non-finite innovation")
        native = np.empty((rr.N, 3))
        native[self.ids] = field
        text = source.read_text()
        header = text.split("internalField", 1)[0]
        footer = text.split("boundaryField", 1)[1]
        with target.open("w") as f:
            f.write(header + f"internalField nonuniform List<vector>\n{rr.N}\n(\n")
            np.savetxt(f, native, fmt="(%.9g %.9g %.9g)")
            f.write("); boundaryField" + footer)


def stations_for_day(network, utc, geo):
    rows, skipped = {}, {}
    stamp = datetime.fromisoformat(utc.replace("Z", "+00:00")).strftime(
        "%Y-%m-%dT%H:%M:%SZ"
    )
    for code, s in sorted(network["stations"].items()):
        obs = s.get("hours", {}).get(stamp)
        if "mazzucca" in s["name"].lower():
            skipped[code] = "RANS donor"
            continue
        if not s["eligible"] or not obs or obs["speed_m_s"] is None:
            skipped[code] = "ineligible or missing speed"
            continue
        x, y = TO_GRID.transform(s["longitude"], s["latitude"])
        if not (geo.x[0] <= x <= geo.x[-1] and geo.y[0] <= y <= geo.y[-1]):
            skipped[code] = "outside bilinear support"
            continue
        xy = complex(x, y)
        row = {
            key: s.get(key)
            for key in (
                "name",
                "network",
                "latitude",
                "longitude",
                "elevation_m",
                "anemometer_height_m",
            )
        }
        row.update(
            observed={k: obs[k] for k in ("speed_m_s", "from_deg")},
            x_m=x,
            y_m=y,
            ground_m=float(geo.sample(geo.ground, xy)),
            centre_height_agl_m=float(geo.sample(geo.agl[..., 0], xy)),
            fold="holdout" if code in HOLDOUT else group(x, y),
        )
        rows[code] = row
    if not set(HOLDOUT) <= rows.keys():
        raise ValueError(
            f"Missing primary stations {set(HOLDOUT) - rows.keys()} at {stamp}"
        )
    return rows, skipped


def position(row):
    return complex(row["x_m"], row["y_m"])


def innovate(geo, raw, rows, test):
    stations = [position(rows[c]) for c in test]
    increments = np.zeros_like(geo.xy)
    total = np.ones(geo.ground.shape)
    donors = []
    for code, row in rows.items():
        obs = velocity(row["observed"])
        xy = position(row)
        if obs is None or min(abs(xy - p) for p in stations) <= CLEARANCE:
            continue
        weights = np.exp(
            -0.5
            * (
                (abs(geo.xy - xy) / DISTANCE) ** 2
                + ((geo.ground - row["ground_m"]) / TERRAIN) ** 2
            )
        )
        increments += weights * (obs - geo.wind(raw, xy))
        total += weights
        donors.append(code)
    if not donors or set(donors).intersection(test):
        raise ValueError("Missing or leaked station measurements")
    correction = (increments / total * geo.grid_rotation)[..., None]
    correction = correction * np.exp(-np.maximum(geo.agl - 10, 0) / HEIGHT)
    adjusted = raw.copy()
    adjusted[..., 0] += correction.real
    adjusted[..., 1] += correction.imag
    return adjusted, donors


def project(case, native, day, geo, field, donors, test):
    print("Projection", day, "excluding", test, "using", donors, flush=True)
    source = native / f"wrf-{day}"
    (case / "0").mkdir(parents=True)
    (case / "constant").mkdir()
    for path in ["system", "0/correctionPotential"]:
        (case / path).symlink_to((source / path).resolve())
    for path in ["constant/polyMesh", "mesh_input.npz"]:
        (case / path).symlink_to((native / "wind-5" / path).resolve())
    geo.write(source / "0/Uwrf", case / "0/Uwrf", field)
    cfg = rr.read(source / "input.json")
    cfg.update(
        model="Terrain-weighted station innovations to WRF and terrainProject",
        solver="terrainProject v2512",
    )
    cfg["forcing"].update(
        donors=donors, excluded=test, raw_sha256=digest(source / "0/Uwrf")
    )
    rr.save(case / "input.json", cfg)
    run_solver("terrainProject", case, "log.projection")
    text = (case / "log.projection").read_text()
    projection = {
        k: float(v)
        for k, v in re.findall(
            r"^(meanAbsDivergenceBefore|meanAbsDivergenceAfter|maxAbsDivergenceAfter|volumeWeightedRmsWindCorrection) (\S+)",
            text,
            re.M,
        )
    }
    flux = {
        k: [float(a), float(b)]
        for k, a, b in re.findall(r"^boundaryFlux (\w+) (\S+) (\S+)", text, re.M)
    }
    ratio = abs(sum(x[1] for x in flux.values())) / sum(
        abs(x[1]) for x in flux.values()
    )
    if (
        len(flux) != 6
        or abs(flux["ground"][1]) > 1e-4
        or ratio > 1e-8
        or projection["maxAbsDivergenceAfter"] > 1e-7
        or projection["meanAbsDivergenceAfter"] > 1e-10
    ):
        raise ValueError(f"Conservation failure {projection} {flux}")
    return dict(
        excluded=test,
        donors=donors,
        volume_projection=projection,
        boundary_volume_flux_before_after_m3_s=flux,
        boundary_relative_closure=ratio,
        sha256={k: digest(case / "0" / k) for k in ("Uwrf", "U", "phi")},
    )


def sample(day, native, work, geo, network, primary, report):
    source = native / f"wrf-{day}"
    raw = geo.read(source / "0/Uwrf")
    if primary:
        utc = rr.read(source / "input.json")["forcing"]["utc"]
        rows, omitted = stations_for_day(network, utc, geo)
        report.update(
            interval_utc=utc,
            stations=rows,
            excluded=omitted,
            folds={},
            inputs_sha256={
                k: digest(path)
                for k, path in {
                    "raw": source / "0/Uwrf",
                    "wrf": source / "0/U",
                    "rans": native / f"wind-{day}/1300/U",
                }.items()
            },
        )
        for method, field in [
            ("raw", raw),
            ("rans", geo.read(native / f"wind-{day}/1300/U")),
            ("wrf", geo.read(source / "0/U")),
        ]:
            for row in rows.values():
                row[method] = diagnostics(
                    geo.wind(field, position(row)), row["observed"]
                )
    rows = report["stations"]
    for fold in sorted({s["fold"] for s in rows.values()}):
        if (fold == "holdout") != primary:
            continue
        test = [
            code for code, s in rows.items() if s["fold"] == fold or code in HOLDOUT
        ]
        adjusted, donors = innovate(geo, raw, rows, test)
        with tempfile.TemporaryDirectory(dir=work) as tmp:
            case = work / f"wrf-{day}" if primary else Path(tmp) / "projection"
            report["folds"][fold] = project(
                case, native, day, geo, adjusted, donors, test
            )
            for method, key in [("innovation", "Uwrf"), ("conditioned", "U")]:
                field = geo.read(case / "0" / key)
                for code in test:
                    if rows[code]["fold"] != fold:
                        continue
                    r = rows[code]
                    r[method] = diagnostics(geo.wind(field, position(r)), r["observed"])


def main():
    global rr
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("project", "native", "work", "network", "out"):
        cli.add_argument(key, type=lambda s: Path(s).resolve())
    cli.add_argument(
        "--phase",
        choices=["primary", "groups", "transport", "summarise", "all"],
        default="all",
    )
    a = cli.parse_args()
    coastal = a.project / "Transport/Coastal_December"
    sys.path.insert(0, str(coastal / "scripts"))
    import regional_results as rr

    rr.modules(a.project)
    geo = Geometry(a.native, coastal)
    network = rr.read(a.network)
    study = a.work / "study.json"
    if a.phase in ("all", "primary"):
        a.work.mkdir(parents=True)
        a.out.mkdir(parents=True, exist_ok=True)
        analysis = dict(network_sha256=digest(a.network), days={})
        for day in ("5", "8"):
            (a.work / f"wind-{day}").symlink_to(a.native / f"wind-{day}")
            analysis["days"][day] = {}
            sample(day, a.native, a.work, geo, network, True, analysis["days"][day])
            rr.save(study, analysis)
    analysis = rr.read(study)
    # Provider metadata and rows for unused dates can change independently.
    for record in analysis["days"].values():
        inputs, skipped = stations_for_day(network, record["interval_utc"], geo)
        if inputs.keys() != record["stations"].keys() or skipped != record["excluded"]:
            raise ValueError("Station eligibility changed between phases")
        for code, row in inputs.items():
            previous = record["stations"][code]
            if any(previous[key] != value for key, value in row.items()):
                raise ValueError(f"{code}: station data changed between phases")
    if a.phase in ("all", "groups"):
        for day in ("5", "8"):
            sample(day, a.native, a.work, geo, network, False, analysis["days"][day])
            rr.save(study, analysis)
    if a.phase in ("all", "groups", "summarise"):
        publish_network(a, analysis)
    if a.phase in ("all", "transport"):
        transport(a, analysis, coastal)


def transport(a, analysis, coastal):
    import reader_fields

    scratch = a.work / "diagnostics"
    scratch.mkdir()
    (scratch / "mesh.npz").symlink_to(coastal / "data/mesh.npz")
    for day in ("5", "8"):
        winds = analysis["days"][day]["folds"]["holdout"]["sha256"]
        for site in ("ferrania", "cengio"):
            print(f"Transport {day} {site}", flush=True)
            name = f"{day}-{site}-conditioned"
            template = f"{day}-{site}-wrf"
            case = a.work / f"tracer-{template}"
            rr.make(a.project, a.work, scratch, day, site, "wrf")
            meta = rr.read(case / "input.json")
            meta.update(case_id=name, method="conditioned")
            rr.save(case / "input.json", meta)
            for k in ("U", "phi"):
                if meta["field_sha256"][k] != winds[k]:
                    raise ValueError(
                        f"{name}: carrier {k} differs from primary holdout"
                    )
            run_solver("valleyTransport", case, "log.transport")
            rr.summarise(a.project, a.work, scratch, day, site, "wrf")
            qa = rr.read(scratch / (template + ".json"))
            qa["method"] = "conditioned"
            old = rr.read(coastal / "data" / (template + ".json"))
            if (
                qa["native_input_sha256"]["nut"] != old["native_input_sha256"]["nut"]
                or qa["native_input_sha256"]["phi"] == old["native_input_sha256"]["phi"]
            ):
                raise ValueError(
                    "Air flux must differ with common turbulent diffusivity"
                )
            snap = qa["snapshots"][-1]
            imbalance = abs(
                sum(snap["net_tracer_flux_per_patch"].values())
                - qa["integrated_native_source"]
            )
            drift = snap["relative_L1_change_since_previous_write"]
            neg = (
                snap["absolute_negative_inventory_source_time_units"]
                / snap["inventory_source_time_units"]
            )
            qa["closure"] = dict(
                absolute_imbalance=imbalance,
                relative_L1_drift=drift,
                negative_inventory_fraction=neg,
            )
            if imbalance > 1e-3 or drift > 1e-3 or neg > 1e-10:
                raise ValueError(
                    f"{name}: tracer numerical closure failed {qa['closure']}"
                )
            rr.save(a.out / (name + ".json"), qa)
            shutil.copyfile(scratch / (template + ".npz"), a.out / (name + ".npz"))
            for ext in (".json", ".npz"):
                (scratch / (name + ext)).symlink_to(a.out / (name + ext))
            print(
                name,
                qa["closure"],
                "mouth",
                qa["heat_transfer"]["valley_wind_at_mouth_speed_m_s"],
            )
    payload, audit = reader_fields.assemble(
        scratch,
        coastal / "data/marine-mask.png",
        a.project / "Transport/December_Valley/data",
        drivers=("conditioned",),
    )
    rr.save(a.out / "reader.json", payload)
    rr.save(a.out / "shoreline-check.json", audit)


def scores(rows):
    if not rows:
        raise ValueError("No validation rows")
    observed = np.asarray([s["observed"]["speed_m_s"] for s in rows])
    result = {}
    for method in METHODS:
        wind = [s[method] for s in rows]
        speed = np.asarray([w["speed_m_s"] for w in wind])
        bias = speed - observed
        angles = [w["dir_error_deg"] for w in wind if w["dir_error_deg"] is not None]
        vector = [
            w["vector_error_m_s"] for w in wind if w["vector_error_m_s"] is not None
        ]
        hits = sum(w["abs_pct"] is not None and w["abs_pct"] <= 20 for w in wind)
        result[method] = dict(
            n=len(wind),
            observed_mean_m_s=float(observed.mean()),
            mean_m_s=float(speed.mean()),
            bias_m_s=float(bias.mean()),
            mae_m_s=float(abs(bias).mean()),
            rmse_m_s=float(np.sqrt((bias**2).mean())),
            wape_pct=float(100 * abs(bias).sum() / observed.sum())
            if observed.sum()
            else None,
            within20=hits,
            pct_defined=int((observed > 0).sum()),
            dir_n=len(angles),
            dir_mae_deg=float(np.mean(angles)) if angles else None,
            vector_n=len(vector),
            vector_mae_m_s=float(np.mean(vector)) if vector else None,
            observed_calms=int((observed < CALM).sum()),
            detected_calms=int(((observed < CALM) & (speed < CALM)).sum()),
            false_calms=int(((observed >= CALM) & (speed < CALM)).sum()),
        )
    return result


def publish_network(a, analysis):
    analysis["network_sha256"] = sample_digest(rr.read(a.network), analysis["days"])
    analysis["protocol"] = dict(
        network_digest="Canonical JSON of solver station inputs for the two UTC timestamps",
        target="hourly station measurement vs instantaneous model at hour start, UTC",
        geolocation="EPSG:32632, bilinear velocity at lowest layer, bearing from true north",
        sampling_height="Native lowest centre AGL; sensor heights unconfirmed",
        input="WRF remapped before projection, station innovations in true east/north",
        horizontal_sigma_m=DISTANCE,
        terrain_sigma_m=TERRAIN,
        agl_efold_m=HEIGHT,
        reference_agl_m=10,
        background_weight=1,
        station_clearance_m=CLEARANCE,
        holdout=list(HOLDOUT),
        calm_below_m_s=CALM,
        point_speed_gate_pct=20,
        groups="(floor(x/10000)+2*floor(y/10000)) mod 5, plus permanent holdout",
        assignment="Only the permanent holdout projection is used in transport",
        donor_rule="Eligible, outside exclusions, vector direction known and speed >=0.5 or speed zero",
        score="WAPE = sum absolute speed errors / sum observed speeds. Point gate uses positive observations. Vector error uses observed vector when resolved.",
    )
    all_rows = []
    for day, report in analysis["days"].items():
        rows = list(report["stations"].values())
        all_rows.extend(rows)
        report["scores"] = scores(rows)
        hold = [s for s in rows if s["fold"] == "holdout"]
        report["holdout_scores"] = scores(hold)
        meta = report["folds"]["holdout"]
        snapshot = dict(
            method="conditioned",
            interval_utc=report["interval_utc"],
            **meta,
            stations={},
        )
        for code, s in report["stations"].items():
            fold = report["folds"][s["fold"]]
            if code not in fold["excluded"] or code in fold["donors"]:
                raise ValueError("Leaked test observation")
            if code not in HOLDOUT:
                continue

            def output(label):
                v = s[label]
                return dict(
                    speed_m_s=v["speed_m_s"],
                    source_deg=v["from_deg"],
                    speed_bias_m_s=v["bias_m_s"],
                    absolute_bearing_error_deg=v["dir_error_deg"],
                )

            label = {
                "ME00338": "Dego",
                "ME00200": "Cadibona",
                "ME00045": "Savona Istituto Nautico",
            }[code]
            snapshot["stations"][label] = dict(
                observed=dict(
                    speed=s["observed"]["speed_m_s"], from_deg=s["observed"]["from_deg"]
                ),
                longitude=s["longitude"],
                latitude=s["latitude"],
                centre_height_agl_m=s["centre_height_agl_m"],
                terrain_msl_m=s["ground_m"],
                input_to_rans=False,
                Uwrf=output("innovation"),
                U=output("conditioned"),
            )
        rr.save(a.out / f"{day}-conditioned-stations.json", snapshot)
    analysis["scores"] = scores(all_rows)
    analysis["holdout_scores"] = scores([s for s in all_rows if s["fold"] == "holdout"])
    rr.save(a.out / "network-check.json", analysis)


if __name__ == "__main__":
    main()
