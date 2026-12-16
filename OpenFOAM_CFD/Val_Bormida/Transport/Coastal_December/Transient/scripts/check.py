"""Recompute the published balances and scores from the portable numerical records.

This audit has no solver, network or browser dependency. A complete native replay
is a separate step, documented in README.md.
"""

import argparse
from pathlib import Path
import numpy as np
from account import compact, check_handoff, summarise
from contrasts import contrasts
from column_plate import material
from moving_source import MOVING
from reduction import KEYS, load, require, sha
from verify_carriers import CARRIERS, UNASSIMILATED

SITES = ("ME00338", "ME00200", "ME00045")


def wind(data):
    reference = load(data / "projected-wind.json")
    rows = {}
    readings = []
    methods = {}
    for k in CARRIERS:
        report = [t for day in (5, 8) for t in load(data / f"wind-{day}-{k}.json")]
        require(
            [r["utc"] for r in report] == reference["utc"] and len(report) == 24,
            "Weather period changed",
        )
        subset = []
        obs = []
        for r in report:
            p = r["projection"]
            audit = p["volume_projection"]
            require(
                p["boundary_relative_closure"] < 1.0e-8
                and audit["meanAbsDivergenceAfter"] < 1.0e-10
                and audit["maxAbsDivergenceAfter"] < 1.0e-7,
                "Air projection did not close",
            )
            require(
                not set(p["donors"]) & set(SITES)
                and (k not in UNASSIMILATED or not p["donors"]),
                "Shared target",
            )
            rows[k, r["utc"]] = p["sha256"]["phi"]
            subset.extend(
                [
                    [
                        r["withheld"][c]["projected"][v]
                        for v in ("speed_m_s", "from_deg")
                    ]
                    for c in SITES
                ]
            )
            obs.extend([r["withheld"][c]["observed"] for c in SITES])
        if readings:
            require(obs == readings, "Observation changed between fields")
        readings = obs
        methods[k] = np.asarray(subset, dtype=float)
    s, d = np.array([[r["speed_m_s"], r["from_deg"]] for r in readings], float).T
    require(len(s) == 72 and np.isfinite(s).all(), "Missing paired speeds")
    common = (s >= 0.5) & np.isfinite(d)
    for x in methods.values():
        common &= (x[:, 0] >= 0.5) & np.isfinite(x[:, 1])
    for k, v in methods.items():
        speed, angle = v.T
        for scope in ("all", *SITES):
            take = (
                np.ones(len(s), dtype=bool)
                if scope == "all"
                else np.arange(len(s)) % 3 == SITES.index(scope)
            )
            r = (
                reference["scores"]["fixed_three"][k]
                if scope == "all"
                else reference["stations"][scope]["scores"]["together"][k]
            )
            error = (speed - s)[take]
            heading = common & take
            diff = np.abs((angle[heading] - d[heading] + 180.0) % 360.0 - 180.0)
            for key, number in (
                ("pairs", take.sum()),
                ("bias_m_s", error.mean()),
                ("mae_m_s", abs(error).mean()),
                ("rmse_m_s", np.sqrt(np.mean(error**2))),
                ("nmae", abs(error).sum() / s[take].sum()),
                (
                    "within20",
                    np.sum((abs(error) <= 0.20 * s[take] + 1.0e-12) & (s[take] > 0)),
                ),
                ("direction_pairs", len(diff)),
                ("direction_mae_deg", diff.mean()),
                ("false_calms", np.sum((s[take] >= 0.5) & (speed[take] < 0.5))),
            ):
                np.testing.assert_allclose(
                    number,
                    r[key],
                    atol=5.0e-6,
                    rtol=0.0,
                    err_msg=k + " " + scope + " " + key,
                )
    return rows


def balances(data, flux):
    accounts = load(data / "accounts.json")
    require(
        sorted(accounts["cases"]) == KEYS and len(KEYS) == 84, "Experimental matrix"
    )
    files = {f.stem: f for f in (data / "runs").glob("*.json")}
    require(sorted(files) == KEYS, "Orphan or missing solver results")
    runs = {k: load(v) for k, v in files.items()}
    for key in KEYS:
        r = runs[key]
        require(
            key == r["id"] == f"{r['day']}-{r['site']}-{r['variant']}-{r['step_s']}",
            "Run ID",
        )
        ref = runs[f"{r['day']}-{r['site']}-tag-60"]
        if r["variant"] in MOVING:
            check_handoff(data, r, ref)
        elif r.get("grid") == [130, 121, 17]:
            require(
                r["reference_source_sha256"] == ref["source_sha256"]
                and r["injection_xy_m"] == ref["injection_xy_m"],
                "Padded source",
            )
            require(
                all(h["source_sha256"] == r["source_sha256"] for h in r["hours"]),
                "Changed high-lid release",
            )
        else:
            require(r["source_sha256"] == ref["source_sha256"], "Inlet changed")
        if r["carrier"] == "fixed":
            require(
                r["variant"] == "stationary_tag"
                and len({h["phi_sha256"] for h in r["hours"]}) == 1,
                "Unsteady reference",
            )
        else:
            for h in r["hours"]:
                require(
                    flux[r["carrier"], h["utc"]] == h["phi_sha256"], "Wrong face flux"
                )
        summary = compact(summarise(r))
        require(
            summary["max_negative_inventory"] < 1.0e-6, "Excessive negative inventory"
        )
        entry = accounts["cases"][key]
        require(
            all(entry[k] == v for k, v in summary.items()), "Budget or sample changed"
        )
        for field in ("vs_reference", "step_change"):
            if field in entry:
                v = entry[field]
                require(
                    0.0 <= v["min_overlap"] <= v["final_overlap"] <= 1.0 + 1.0e-9
                    and 0.0 <= v["final_L1"] <= v["max_L1"]
                    and v["reference"] in runs,
                    "Invalid column comparison",
                )
    require(
        contrasts(accounts) == load(data / "contrasts.json"),
        "Paired comparisons changed",
    )
    return runs


def response(data, runs):
    obj = load(data / "surface-response.json")
    stations = load(data / "stations.json")["sites"]
    require(
        len(stations) == len({r["id"] for r in stations}) == 15,
        "Incomplete receptor registry",
    )
    cases = obj["cases"]
    require(
        sorted(cases) == [k for k in KEYS if k.endswith("-60") and "regional" not in k],
        "Station ensemble",
    )
    for key, entries in cases.items():
        run = runs[key]
        for station, v in zip(stations, entries, strict=True):
            require(station["id"] == v["id"], "Station identity")
            samples = np.array(v["hourly"])
            sq = np.array(v["nine_means_south_to_north"])
            require(
                samples.shape == (12,) and sq.shape == (3, 3),
                "Spatial or hourly coverage",
            )
            np.testing.assert_allclose(
                [samples.mean(), samples.max(), sq.min(), sq.max(), sq[1, 1]],
                [v["mean"], v["peak"], *v["mean_range"], v["mean"]],
                rtol=1.0e-10,
                atol=1.0e-28,
            )
            require(
                run["hours"][int(samples.argmax())]["utc"] == v["peak_utc"],
                "Peak timestamp",
            )
            if station in [*stations[:3], stations[-1]]:
                j = [*stations[:3], stations[-1]].index(station)
                native = [t["mean"]["cells_s_m3"][j] for t in run["hours"]]
                require(
                    all(
                        s["name"] == station["name"]
                        and s["cell"] == station["main"]["cell"]
                        for s in native
                    ),
                    "Sampling address",
                )
                np.testing.assert_allclose(
                    samples,
                    [v["value"] * 1.0e6 for v in native],
                    rtol=1.0e-12,
                    atol=1.0e-30,
                )
        if run["site"] == "ferrania":
            pairs = obj["paired"][f"{run['day']}-{run['variant']}"]
            for f, c, r in zip(
                entries, cases[key.replace("ferrania", "cengio")], pairs, strict=True
            ):
                require(f["id"] == c["id"] == r["id"], "Inconsistent pairs")
                delta = (
                    np.array(c["nine_means_south_to_north"])
                    - f["nine_means_south_to_north"]
                )
                np.testing.assert_array_equal(delta, r["difference_at_same_neighbour"])
                sign = np.sign(delta[1, 1])
                n = int((np.sign(delta) == sign).sum()) if sign != 0 else None
                require(n == r["cells_sharing_central_sign"], "Wrong count")
                for tag, field in (
                    ("alternative_difference", "at_alternative"),
                    ("bilinear_difference", "bilinear"),
                    ("cengio_minus_ferrania", "mean"),
                ):
                    if field == "mean":
                        require(r[tag] == delta[1, 1], "Cell difference")
                        # A vectorised twelve-row sum and a scalar sum need not round identically.
                        np.testing.assert_allclose(
                            c[field] - f[field],
                            r[tag],
                            rtol=0,
                            atol=12
                            * np.finfo(float).eps
                            * (abs(c[field]) + abs(f[field])),
                        )
                    else:
                        require(c[field] - f[field] == r[tag], "Source contrast")
    require(len(obj["paired"]) * 2 == len(cases), "Incomplete comparison")
    return len(cases) * len(stations)


def displays(data, runs):
    material(data, None)
    packet = load(data / "display.json")
    require(
        len(packet["audit"]) == 4
        and packet["max_rel_L1"] <= 0.02
        and packet["max_omission"] < 2.0e-5,
        "Display error",
    )
    for k, frames in packet["audit"].items():
        require(k.endswith("-tag-60"), "Wrong viewer series")
        for frame, hour in zip(frames, runs[k]["hours"], strict=True):
            require(
                frame["utc"] == hour["utc"] and frame["field"] == hour["output_sha256"],
                "Wrong frame",
            )
            require(
                frame["rel_L1"] <= packet["max_rel_L1"]
                and frame["not_drawn"] <= packet["max_omission"],
                "Missed display error",
            )
    summary = load(data / "stack-volume.json")["volumes"]
    require(set(summary) == {"3", "6"}, "Jet speeds")
    for speed in summary:
        r = summary[speed]
        tag = r["source"]
        result = load(data / "nearfield" / (tag + ".json"))
        require(
            result["passed"]
            and result["field_sha256"]
            == r["native_field_sha256"]
            == sha(data / "fields" / (tag + ".npz")),
            "Unverified native thermal field",
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--data", type=Path, default=Path(__file__).resolve().parents[1] / "data"
    )
    a = parser.parse_args()
    require(__debug__, "Run without -O")
    flux = wind(a.data)
    runs = balances(a.data, flux)
    count = response(a.data, runs)
    displays(a.data, runs)
    print(
        f"Verified {len(flux)} air-flux references, {len(runs)} budgets, {count} local histories and 48 display frames."
    )


if __name__ == "__main__":
    main()
