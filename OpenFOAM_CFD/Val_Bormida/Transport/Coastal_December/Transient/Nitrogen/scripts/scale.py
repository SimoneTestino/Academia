"""Trace and compare nitrogen-oxide mass scales. No chemistry or risk inference."""

from datetime import datetime, timedelta
from pathlib import Path
import math
import argparse
import hashlib
import json
from statistics import mean
import numpy as np


DATA = Path(__file__).resolve().parents[1] / "data"
ROOT = DATA.parent.parent / "data"
GAS = 46 / 30
NORMAL = 101300 * 46 / (8.31446261815324 * 293) * 1.0e-3
SITES = ("1043", "1044", "1187")
START = {5: 2, 8: 5}
RATES = ("ferrania", "cengio")
MONTHS = (2014, 2023)


def demand(ok, reason):
    if not ok:
        raise ValueError(reason)


def get(p):
    return json.loads(Path(p).read_bytes())


def put(p, x):
    bits = json.dumps(
        x, separators=(",", ":"), sort_keys=True, ensure_ascii=False, allow_nan=False
    )
    p.write_text(bits + "\n", encoding="utf-8")


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def stamp(day, hr):
    return datetime(2026, 12, day, hr)


def period(day):
    return [stamp(day, START[day] + k) for k in range(12)]


def sources(args):
    units = args.project / "Observations/Stack_Scenarios/Traffic/data"
    signals = args.project / "Observations/Cairo_Stations/Wind_Pairing/data/pairs.json"
    values = get(signals)
    demand(
        values["columns"][2::2] == [k + "_NO2" for k in SITES],
        "Unexpected OPAS columns",
    )
    demand(values["units"][2::2] == ["µg/m³"] * 3, "Check units")
    registry = get(ROOT / "stations.json")["sites"][:3]
    demand([s["id"] for s in registry] == list(SITES), "Receptor IDs")
    series = get(units / "inputs.json")["annual"]
    demand(
        [r["year"] for r in series] == list(range(MONTHS[0], MONTHS[1] + 1)),
        "Operating record",
    )
    return units, signals, values, registry, series


def capture(args):
    units, signals, database, registry, series = sources(args)
    output = {}
    for site in registry:
        key = site["id"]
        record = database["source"][key]["second"]
        path = args.obs / (
            "mazzucca-opas.json" if key == "1043" else record["feed"].split("/")[-1]
        )
        demand(sha(path) == record["sha256"], "Use pinned OPAS input")
        rows = get(path)
        demand(len(rows) == 720, "OPAS window")
        samples = {}
        for i, r in enumerate(rows):
            day = datetime.strptime(r["STR_DATA_OSSERVAZIONE"], "%d-%m-%Y %H")
            demand(day == datetime(2026, 11, 15) + timedelta(hours=i), "Gap or repeat")
            demand(
                r["NOME_STAZIONE"] + ".json" == record["feed"].split("/")[-1],
                "Station label",
            )
            if (
                day.month != 12
                or day.day not in START
                or not START[day.day] <= day.hour <= START[day.day] + 13
            ):
                continue
            demand(r["VALIDAZIONE"] == "OPERATORE_PRIMO_LIVELLO", "Status")
            vals = [float(r[name]) for name in ("NO", "NO2", "NOx")]
            demand(
                all(math.isfinite(x) and x >= 0 for x in vals), "Invalid joint reading"
            )
            offset = int(
                (day - datetime.fromisoformat(database["first"])).total_seconds()
                // 3600
            )
            demand(
                vals[1]
                == database["values"][offset][database["columns"].index(key + "_NO2")],
                "NO2 archive overlap",
            )
            samples[day.isoformat(timespec="hours")] = vals
        demand(len(samples) == 28, "Incomplete clock shifts")
        output[key] = dict(
            name=site["name"], source=record, cell=site["main"]["cell"], samples=samples
        )
    weather = {}
    for day in START:
        refs = get(ROOT / f"wind-{day}-regional.json")
        for t, r in zip(period(day), refs, strict=True):
            utc = t.isoformat() + "Z"
            demand(r["utc"] == utc, "Weather clock")
            f = args.sequence / "regional" / (t.strftime("%d-%H") + ".wind.npz")
            with np.load(f) as x:
                pt = {}
                for item in registry:
                    i, j = item["main"]["cell"]
                    pt[item["id"]] = [float(x[v][j, i]) for v in ("PSFC", "T2")]
            weather[utc] = dict(cell_pa_kelvin=pt, profiles=r["profiles"])
    remap(args, weather)
    return dict(
        observed=output,
        weather=weather,
        columns=["NO", "NO2", "NOx"],
        convention=["µg/m³", "µg/m³", "ppb"],
        qualification="Assumed ARPAL units where the rolling JSON has no channel-unit label. First-level records only.",
        observation_register=sha(signals),
        emission_table=sha(units / "inputs.json"),
        arpae=get(units / "sources.json")["sources"]["modena_2023"],
    )


def evidence(data, site, day):
    stamps = period(day)
    obs = data["observed"][site]
    factors = []
    for t in stamps:
        p, temp = data["weather"][t.isoformat() + "Z"]["cell_pa_kelvin"][site]
        demand(7.0e4 < p < 1.1e5 and 235.0 < temp < 335.0, "Air state out of range")
        factors.append(temp * 101300 / (293 * p))
    records = {}
    for shift in (-1, 0, 1):
        times = [
            (t + timedelta(hours=1 + shift)).isoformat(timespec="hours") for t in stamps
        ]
        no, no2, ppb = np.array([obs["samples"][e] for e in times]).T
        x = no2 + GAS * no
        demand(
            np.all(x > 0) and np.isfinite(x).all(),
            "Positive full-window measurements required",
        )
        records[str(shift)] = dict(
            labels=[times[0], times[-1]],
            n=len(x),
            no=float(no.mean()),
            no2=float(no2.mean()),
            as_no2=float(x.mean()),
            check_as_no2_ppb=float(ppb.mean() * NORMAL),
            peak_pair_difference=float(abs(x - ppb * NORMAL).max()),
            mean_pair_relative=float(abs(x - ppb * NORMAL).sum() / x.sum()),
        )
    return dict(
        hourly_volume_factors=factors,
        readings_by_clock=records,
        observed=records["0"]["as_no2"],
        name=obs["name"],
        cell=obs["cell"],
    )


def remap(args, archive):
    """Check cell air state against a separate interpolation from the parent WRF crops."""
    from scipy.interpolate import LinearNDInterpolator
    from datetime import timedelta

    with np.load(args.project / "Transport/Coastal_December/data/mesh.npz") as grid:
        east, north = grid["x_m"], grid["y_m"]
    for date, raw in archive.items():
        t = datetime.fromisoformat(date)
        xy = []
        local = []
        for code in SITES:
            i, j = get(ROOT / "stations.json")["sites"][SITES.index(code)]["main"][
                "cell"
            ]
            xy.append([east[i], north[j]])
            local.append(raw["cell_pa_kelvin"][code])
        atm = []
        for inc in (0, 1):
            u = t + timedelta(hours=inc)
            f = args.obs / "wrf-profiles" / (u.strftime("%d-%H") + ".npz")
            with np.load(f) as z:
                h = hashlib.sha256()
                for k in sorted(z.files):
                    if z[k].dtype.kind == "f":
                        h.update(k.encode() + b" " + z[k].astype("<f8").tobytes())
                demand(
                    h.hexdigest() == raw["profiles"][inc]
                    and str(z["utc"]) == u.isoformat().replace("+00:00", "Z"),
                    "Mixing time",
                )
                callback = LinearNDInterpolator(
                    np.c_[z["x_m"].ravel(), z["y_m"].ravel()],
                    np.c_[z["PSFC"].ravel(), z["T2"].ravel()],
                )
                atm.append(callback(xy))
        np.testing.assert_allclose(np.mean(atm, axis=0), local, atol=1.0e-8, rtol=0.0)


def contextualise(mean_cell, ambient, q):
    factors = np.array(ambient["hourly_volume_factors"])
    hourly = np.array(mean_cell["hourly"])
    demand(hourly.shape == factors.shape == (12,), "Pairing")
    corrected = float(np.mean(hourly * factors))
    unadjusted = float(hourly.mean())
    demand(
        math.isclose(unadjusted, mean_cell["mean"], rel_tol=1.0e-10, abs_tol=1.0e-26),
        "Different temporal support",
    )
    result = dict(
        per_g_s=corrected,
        at_reference_rate=corrected * q,
        relative_scale_pct=100 * corrected * q / ambient["observed"],
        without_volume_adjustment_pct=100 * unadjusted * q / ambient["observed"],
    )
    return result


def annual_ledger(series):
    demand(
        series[-1]["year"] == 2023
        and series[-1]["NOx_kg"] == 62404
        and series[-1]["hours"] == 8287,
        "Modena 2023",
    )
    return [
        {
            "year": row["year"],
            "mass_kg": row["NOx_kg"],
            "hours": row["hours"],
            "g_s": row["NOx_kg"] / 3.6 / row["hours"],
        }
        for row in series
    ]


def assemble(args, data):
    units, signals, database, registry, series = sources(args)
    demand(
        sha(units / "inputs.json") == data["emission_table"]
        and sha(signals) == data["observation_register"],
        "Upstream tables",
    )
    demand(
        data["arpae"] == get(units / "sources.json")["sources"]["modena_2023"],
        "Cross-study provenance",
    )
    for day in START:
        for t, r in zip(
            period(day), get(ROOT / f"wind-{day}-regional.json"), strict=True
        ):
            stamp = t.isoformat() + "Z"
            demand(
                r["utc"] == stamp
                and r["profiles"] == data["weather"][stamp]["profiles"],
                "Changed model time",
            )
    for site in registry:
        k = site["id"]
        o = data["observed"][k]
        demand(
            o["cell"] == site["main"]["cell"]
            and o["source"] == database["source"][k]["second"],
            "Instrument mapping",
        )
        for label, (_, no2, _) in o["samples"].items():
            offset = int(
                (
                    datetime.fromisoformat(label)
                    - datetime.fromisoformat(database["first"])
                ).total_seconds()
                // 3600
            )
            demand(
                database["values"][offset][database["columns"].index(k + "_NO2")]
                == no2,
                "Different observed hour",
            )
    emissions = annual_ledger(series)
    q = emissions[-1]["g_s"]
    initial = get(ROOT / "accounts.json")["cases"]
    cases = get(ROOT / "surface-response.json")["cases"]
    terrain = get(ROOT / "terrain-comparison.json")
    runs = {}
    for d in START:
        block = {}
        for j, k in enumerate(SITES):
            air = evidence(data, k, d)
            tests = {}
            for s in RATES:
                prefix = f"{d}-{s}-"
                variants = {
                    a[len(prefix) :]: b[j]
                    for a, b in cases.items()
                    if a.startswith(prefix)
                }
                demand(
                    len(variants) == 18
                    and all(y["id"] == k for y in variants.values()),
                    "Station pairing",
                )
                figures = {z: contextualise(r, air, q) for z, r in variants.items()}
                anchor = figures["tag-60"]
                estimates = {
                    key: value["relative_scale_pct"] for key, value in figures.items()
                }
                rates = anchor["per_g_s"] * 100 / air["observed"]
                history = [rates * v["g_s"] for v in emissions]
                zone = terrain["means"][prefix[:-1]][k]["nearest"]["values"]
                demand(
                    math.isclose(
                        zone[0],
                        variants["tag-60"]["mean"],
                        rel_tol=1.0e-9,
                        abs_tol=1.0e-24,
                    ),
                    "Terrain control",
                )
                warm = initial[prefix + "regional-60"]["samples"][air["name"]]
                cold = initial[prefix + "tag-60"]["samples"][air["name"]]
                np.testing.assert_allclose(
                    variants["tag-60"]["hourly"],
                    cold["hourly"],
                    atol=1.0e-25,
                    rtol=1.0e-9,
                )
                raw_case = get(ROOT / "runs" / (prefix + "regional-60.json"))
                raw_hours = [t["mean"]["cells_s_m3"][j] for t in raw_case["hours"]]
                demand(
                    all(
                        row["name"] == air["name"] and row["cell"] == air["cell"]
                        for row in raw_hours
                    ),
                    "Sampling changed between cases",
                )
                values = [row["value"] * 1.0e6 for row in raw_hours]
                np.testing.assert_allclose(
                    values, warm["hourly"], rtol=1.0e-9, atol=1.0e-25
                )
                carry = contextualise({"mean": mean(values), "hourly": values}, air, q)
                tests[s] = dict(
                    reference=anchor,
                    reference_with_preexisting_material=carry,
                    pct_by_treatment=estimates,
                    low=min(estimates.values()),
                    high=max(estimates.values()),
                    time_shift_pct={
                        shift: 100 * anchor["at_reference_rate"] / values["as_no2"]
                        for shift, values in air["readings_by_clock"].items()
                    },
                    observed_rate_year_range_pct=[min(history), max(history)],
                    observed_rate_year_median_pct=float(np.median(history)),
                    grid_without_volume_adjustment_pct={
                        label: 100 * x * q / air["observed"]
                        for label, x in zip(terrain["series"], zone, strict=True)
                    },
                )
            block[k] = dict(**air, scenarios=tests)
        runs[str(d)] = block
    return dict(
        unit="µg/m³ as NO2 for total NOx, not a prediction of NO2",
        definition="Index = 100 × (mean standardised passive tracer at the selected rate) / (mean ambient NOx as NO2). Do not add these two series.",
        diagnostics="All 18 60 s passive treatments. Range over tested settings, not an uncertainty interval.",
        release="A rate analogy only, 12 h from empty tag, no initial inventory, chemistry or removal.",
        convention=dict(gas_mass_ratio=GAS, one_ppb_NO2=NORMAL, T_K=293, P_Pa=101300),
        emission_rates=emissions,
        model_rate_g_s=q,
        period_hours=12,
        days=runs,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("--obs", type=Path)
    parser.add_argument("--sequence", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    path = DATA / "sampling.json"
    dest = DATA / "comparison.json"
    if args.obs or args.sequence:
        demand(args.obs and args.sequence, "Both native inputs required")
        raw = capture(args)
        if args.write:
            put(path, raw)
        demand(get(path) == raw, "Sampling table mismatch")
    data = get(path)
    out = assemble(args, data)
    if args.write:
        put(dest, out)
    demand(get(dest) == out, "Rate comparison changed")
    print("g/s", out["model_rate_g_s"])
    for day, rows in out["days"].items():
        for code, x in rows.items():
            print(
                day,
                code,
                "measured",
                round(x["observed"], 2),
                "NOx channel discrepancy",
                round(100 * x["readings_by_clock"]["0"]["mean_pair_relative"], 2),
                "scales %, F and C",
                [
                    round(s["reference"]["relative_scale_pct"], 5)
                    for s in x["scenarios"].values()
                ],
            )


if __name__ == "__main__":
    main()
