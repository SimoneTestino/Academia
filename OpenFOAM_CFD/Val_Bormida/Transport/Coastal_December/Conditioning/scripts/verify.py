"""Recompute the spatial exclusions, station scores and wind-to-tracer linkage."""

import argparse
import copy
import json
from pathlib import Path
import tempfile
import sys

import numpy as np
from pyproj import Transformer

import condition as c


def check_scores(rows, summary):
    observed = np.asarray([s["observed"]["speed_m_s"] for s in rows])
    for method, score in summary.items():
        speeds = np.asarray([s[method]["speed_m_s"] for s in rows])
        delta = speeds - observed
        angles = []
        for record in rows:
            result = record[method]
            obs = record["observed"]
            ref = obs["from_deg"]
            signed = result["speed_m_s"] - obs["speed_m_s"]
            np.testing.assert_allclose(signed, result["bias_m_s"])
            if obs["speed_m_s"] > 0:
                np.testing.assert_allclose(
                    100 * abs(signed) / obs["speed_m_s"], result["abs_pct"]
                )
            elif result["abs_pct"] is not None:
                raise ValueError("Undefined percentage displayed")
            if ref is not None and min(obs["speed_m_s"], result["speed_m_s"]) >= 0.5:
                d = np.radians(ref - result["from_deg"])
                err = float(abs(np.degrees(np.arctan2(np.sin(d), np.cos(d)))))
                np.testing.assert_allclose(err, result["dir_error_deg"], atol=1e-8)
                angles.append(err)
            elif result["dir_error_deg"] is not None:
                raise ValueError("Unresolved direction displayed")
        if (
            len(rows) != score["n"]
            or len(angles) != score["dir_n"]
            or int(np.sum((abs(delta) <= 0.2 * observed) & (observed > 0)))
            != score["within20"]
        ):
            raise ValueError("Inconsistent denominator or count")
        np.testing.assert_allclose(
            [
                score[k]
                for k in ("bias_m_s", "mae_m_s", "rmse_m_s", "wape_pct", "dir_mae_deg")
            ],
            [
                delta.mean(),
                abs(delta).mean(),
                np.linalg.norm(delta) / np.sqrt(len(rows)),
                100 * abs(delta).sum() / observed.sum(),
                np.mean(angles),
            ],
        )


def check_network(study, network, coastal):
    if c.sample_digest(network, study["days"]) != study["network_sha256"]:
        raise ValueError("Network samples differ from published digest")
    pairs = []
    for day, report in study["days"].items():
        rows = report["stations"]
        stamp = report["interval_utc"].removesuffix("Z") + ":00Z"
        source = network["stations"]
        if set(rows) | set(report["excluded"]) != source.keys():
            raise ValueError("Missing stations")
        xy = Transformer.from_crs(4326, 32632, always_xy=True)
        for key, row in rows.items():
            pos = xy.transform(row["longitude"], row["latitude"])
            np.testing.assert_allclose(pos, [row["x_m"], row["y_m"]], atol=0.01, rtol=0)
            if (
                row["observed"] != source[key]["hours"][stamp]
                or not source[key]["eligible"]
            ):
                raise ValueError(f"{key}: measurement mismatch")
            fold = "holdout" if key in c.HOLDOUT else c.group(*pos)
            if row["fold"] != fold:
                raise ValueError("Unexpected validation fold")
        for fold, meta in report["folds"].items():
            excluded = {
                key for key, row in rows.items() if row["fold"] in ("holdout", fold)
            }
            donors = set()
            for key, row in rows.items():
                obs = row["observed"]
                if not (
                    obs["speed_m_s"] == 0
                    or (obs["speed_m_s"] >= 0.5 and obs["from_deg"] is not None)
                ):
                    continue
                if all(
                    np.hypot(row["x_m"] - rows[k]["x_m"], row["y_m"] - rows[k]["y_m"])
                    > 1000
                    for k in excluded
                ):
                    donors.add(key)
            if set(meta["excluded"]) != excluded or set(meta["donors"]) != donors:
                raise ValueError("Donor set is inconsistent with exclusion geometry")
            flux = [
                p[1] for p in meta["boundary_volume_flux_before_after_m3_s"].values()
            ]
            if (
                abs(sum(flux)) / sum(map(abs, flux)) > 1e-8
                or meta["volume_projection"]["maxAbsDivergenceAfter"] > 1e-7
            ):
                raise ValueError("Numerical continuity failed")
        for method in ("wrf", "rans"):
            original = json.loads(
                (coastal / f"data/{day}-{method}-stations.json").read_bytes()
            )["stations"]
            for key, label in zip(
                c.HOLDOUT, ("Dego", "Cadibona", "Savona Istituto Nautico")
            ):
                v = rows[key][method]
                native = original[label]["U"]
                np.testing.assert_allclose(
                    [v["speed_m_s"], v["from_deg"]],
                    [native["speed_m_s"], native["source_deg"]],
                    atol=1e-8,
                    rtol=0,
                )
        check_scores(list(rows.values()), report["scores"])
        check_scores([rows[key] for key in c.HOLDOUT], report["holdout_scores"])
        pairs.extend(rows.values())
    check_scores(pairs, study["scores"])
    check_scores([s for s in pairs if s["fold"] == "holdout"], study["holdout_scores"])
    return len(pairs)


def check_transport(study, coastal, data):
    import reader_fields
    import regional_results as rr

    lid = rr.read(data / "lid-check.json")
    with tempfile.TemporaryDirectory() as tmp:
        bundle = Path(tmp)
        mesh = coastal / "data/mesh.npz"
        (bundle / "mesh.npz").symlink_to(mesh)
        with np.load(mesh) as f:
            thickness = f["thickness_m"]
        for day, report in study["days"].items():
            primary = report["folds"]["holdout"]
            for site in ("ferrania", "cengio"):
                name = f"{day}-{site}-conditioned"
                qa = rr.read(data / f"{name}.json")
                old = rr.read(coastal / f"data/{day}-{site}-wrf.json")
                for ext in (".json", ".npz"):
                    (bundle / (name + ext)).symlink_to(data / (name + ext))
                if (
                    qa["case_id"] != name
                    or qa["method"] != "conditioned"
                    or qa["interval_utc"] != report["interval_utc"]
                ):
                    raise ValueError("Wrong case identity or timestamp")
                for key in ("U", "phi"):
                    if qa["native_input_sha256"][key] != primary["sha256"][key]:
                        raise ValueError("Carrier mismatch")
                if (
                    qa["native_input_sha256"]["nut"]
                    != old["native_input_sha256"]["nut"]
                ):
                    raise ValueError("Turbulent viscosity changed")
                snap = qa["snapshots"][-1]
                if (
                    snap["negative_cells"]
                    or abs(sum(snap["net_tracer_flux_per_patch"].values()) - 1) > 1e-3
                    or snap["relative_L1_change_since_previous_write"] > 1e-3
                ):
                    raise ValueError("Unbalanced transport")
                if (
                    snap["field_sha256"] != lid[name]["primary"]["tracer_sha256"]
                    or abs(lid[name]["zero_lid_diffusion"]["lid"]["net_diffusion"])
                    > 1e-9
                ):
                    raise ValueError("Boundary sensitivity mismatch")
                fpath = data / f"{name}.npz"
                if c.digest(fpath) != qa["volume_export"]["scalar_npz_sha256"]:
                    raise ValueError("Invalid scalar digest")
                with np.load(fpath) as volume:
                    reconstructed = (volume["scalar"].astype(float) * thickness).sum(
                        axis=2
                    )
                columns = np.asarray(qa["columns"])
                if abs(reconstructed.ravel() - columns).sum() / columns.sum() > 1e-7:
                    raise ValueError("Column integral mismatch")
        payload, audit = reader_fields.assemble(
            bundle,
            coastal / "data/marine-mask.png",
            coastal.parent / "December_Valley/data",
            drivers=("conditioned",),
        )
        if audit != rr.read(data / "shoreline-check.json"):
            raise ValueError("Invalid shoreline shares or receptors")
        if (data / "reader.json").exists() and payload != rr.read(data / "reader.json"):
            raise ValueError("Display payload differs from scalar fields")
        return len(payload["cases"])


def check_native(study, coastal, native):
    import regional_results as rr

    c.rr = rr
    rr.modules(coastal.parent.parent)
    geo = c.Geometry(native, coastal)
    for day, report in study["days"].items():
        raw = geo.read(native / f"wrf-{day}/0/Uwrf")
        for meta in report["folds"].values():
            rows = report["stations"]
            baseline, _ = c.innovate(geo, raw, rows, meta["excluded"])
            altered = copy.deepcopy(rows)
            for key in meta["excluded"]:
                altered[key]["observed"] = {"speed_m_s": 99, "from_deg": 10}
            modified, _ = c.innovate(geo, raw, altered, meta["excluded"])
            np.testing.assert_array_equal(baseline, modified)
            np.testing.assert_array_equal(baseline[:, :, :, 2], raw[:, :, :, 2])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("data", type=Path)
    parser.add_argument("--native", type=Path)
    args = parser.parse_args()
    coastal = args.project.resolve() / "Transport/Coastal_December"
    sys.path.insert(0, str(coastal / "scripts"))
    data = args.data.resolve()
    study = json.loads((data / "network-check.json").read_bytes())
    network = json.loads((coastal / "WRF/Network/data/stations.json").read_bytes())
    pairs = check_network(study, network, coastal)
    tracers = check_transport(study, coastal, data)
    if args.native:
        check_native(study, coastal, args.native.resolve())
    print(
        json.dumps(
            dict(
                station_pairs=pairs,
                native_exclusion_test=bool(args.native),
                tracer_cases=tracers,
            )
        )
    )


if __name__ == "__main__":
    main()
