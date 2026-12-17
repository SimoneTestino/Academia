"""Compare ninety-six hours of tracer with properly matched measured NOx mass.

This is dimensionally matched context, not a local emissions or exposure forecast.
"""

import json
import math
import sys
from argparse import ArgumentParser
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
from assess import FLOOR, assemble
from scipy.interpolate import LinearNDInterpolator
from window import HERE, START, fingerprint, read, require, save, utc

NIT = next(
    HERE.parent / x for x in ("Nitrogen", "nitrogen") if (HERE.parent / x).is_dir()
)
sys.path.insert(0, str(NIT / "scripts"))
import scale as short

DATA = HERE / "data"
H = timedelta(hours=1)
TIMES = [START + (48 + i) * H for i in range(96)]
LABELS = [(TIMES[0] + i * H).isoformat(timespec="hours") for i in range(98)]


def sample(args):
    units, signals, archive, registry, _ = short.sources(args)
    raw = {}
    for s in registry:
        k = s["id"]
        rec = archive["source"][k]["second"]
        path = args.obs / (
            "mazzucca-opas.json" if k == "1043" else rec["feed"].split("/")[-1]
        )
        require(
            short.sha(path) == rec["sha256"], "OPAS changed, use the retained samples"
        )
        rows = read(path)
        retained = {}
        for i, r in enumerate(rows):
            day = datetime.strptime(r["STR_DATA_OSSERVAZIONE"], "%d-%m-%Y %H")
            require(day == datetime(2026, 11, 15) + i * H, "Gap or duplicate")
            name = day.isoformat(timespec="hours")
            if name in LABELS:
                require(
                    r["NOME_STAZIONE"] + ".json" == rec["feed"].split("/")[-1],
                    "Source station",
                )
                require(
                    r["VALIDAZIONE"] == "OPERATORE_PRIMO_LIVELLO", "Measurement flags"
                )
                retained[name] = [float(r[p]) for p in ("NO", "NO2", "NOx")]
        require(list(retained) == LABELS, "Missing time label")
        raw[k] = dict(
            source=rec, name=s["name"], cell=s["main"]["cell"], samples=retained
        )
    with np.load(args.project / "Transport/Coastal_December/data/mesh.npz") as grid:
        x, y = grid["x_m"], grid["y_m"]
    points = [[x[i], y[j]] for i, j in [s["main"]["cell"] for s in registry]]
    weather = {}
    history = None
    profiles = read(DATA / "atmosphere.json")["hours"]
    for i, t in enumerate(TIMES + [TIMES[-1] + H]):
        ref = profiles[i + 48]["low"]
        require(ref["utc"] == utc(t), "Weather hour")
        with np.load(args.obs / "wrf-profiles" / ref["file"]) as raw_meteo:
            require(
                str(raw_meteo["utc"]) == utc(t)
                and fingerprint(raw_meteo) == ref["arrays_sha256"],
                "Unverified atmosphere",
            )
            xy = np.column_stack([raw_meteo[key].ravel() for key in ("x_m", "y_m")])
            state = np.column_stack([raw_meteo[key].ravel() for key in ("PSFC", "T2")])
            current = LinearNDInterpolator(xy, state)(points)
        if history is not None:
            v = (history + current) * 0.5
            weather[utc(t - H)] = dict(
                cell_pa_kelvin={s: v[j].tolist() for j, s in enumerate(short.SITES)},
                profiles=[
                    profiles[i + 47]["low"]["arrays_sha256"],
                    ref["arrays_sha256"],
                ],
            )
        history = current
    short.remap(args, weather)
    return dict(
        observed=raw,
        weather=weather,
        columns=["NO", "NO2", "NOx"],
        convention=["µg/m³", "µg/m³", "ppb"],
        qualification="First-level OPAS, CET start assumed. Unit hypotheses are checked against the separate NOx column.",
        observation_register=short.sha(signals),
        emission_table=short.sha(units / "inputs.json"),
    )


def check(a, raw):
    units, signals, archive, registry, series = short.sources(a)
    require(
        short.sha(signals) == raw["observation_register"]
        and short.sha(units / "inputs.json") == raw["emission_table"],
        "Unmatched archives",
    )
    old = read(NIT / "data" / "sampling.json")
    require(list(raw["weather"]) == [utc(t) for t in TIMES], "Weather support")
    profiles = read(DATA / "atmosphere.json")["hours"]
    for i, t in enumerate(TIMES):
        record = raw["weather"][utc(t)]
        require(
            record["profiles"]
            == [profiles[j]["low"]["arrays_sha256"] for j in (i + 48, i + 49)],
            "Changed weather data",
        )
    for s in registry:
        k = s["id"]
        r = raw["observed"][k]
        require(
            list(r["samples"]) == LABELS
            and r["cell"] == s["main"]["cell"]
            and r["source"] == archive["source"][k]["second"],
            "Station and labels",
        )
        for day, v in r["samples"].items():
            idx = (
                datetime.fromisoformat(day) - datetime.fromisoformat(archive["first"])
            ) // H
            require(0 <= idx < len(archive["values"]), "NO2 overlap")
            require(
                all(math.isfinite(z) and z >= 0 for z in v)
                and v[1]
                == archive["values"][idx][archive["columns"].index(k + "_NO2")],
                "NO2 archive",
            )
        for label, v in old["observed"][k]["samples"].items():
            require(v == r["samples"][label], "Changed gas values")
        for time, previous in old["weather"].items():
            np.testing.assert_allclose(
                previous["cell_pa_kelvin"][k],
                raw["weather"][time]["cell_pa_kelvin"][k],
                rtol=0,
                atol=1.0e-8,
            )
    return short.annual_ledger(series)


def measures(raw, key, start=0, stop=96):
    vals = np.asarray(list(raw["observed"][key]["samples"].values()))
    require(vals.shape == (98, 3), "Channel count")
    gas = {}
    for shift in (-1, 0, 1):
        a, b, c = vals[start + 1 + shift : stop + 1 + shift].T
        x = a * short.GAS + b
        check = c * short.NORMAL
        err = float(abs(x - check).sum() / x.sum())
        require(
            np.min(x) > 0 and err < 0.01,
            "Check NOx units before comparing mass at " + key,
        )
        gas[str(shift)] = dict(
            count=len(x),
            as_NO2=float(x.mean()),
            mean_NO=float(a.mean()),
            mean_NO2=float(b.mean()),
            mean_NOx_ppb=float(c.mean()),
            channel_relative_mae=err,
            channel_max_ug_m3=float(abs(x - check).max()),
        )
    p, t = np.asarray([raw["weather"][utc(h)]["cell_pa_kelvin"][key] for h in TIMES]).T
    require(
        7.0e4 < p.min() <= p.max() < 1.1e5 and 235.0 < t.min() <= t.max() < 335.0,
        "Air state",
    )
    return gas, (t * 101300 / (293 * p))[start:stop]


def scale(values, conversion, gas, rates):
    z = float(np.mean(values * conversion))
    require(z >= 0, "Nonphysical time mean")

    def index(v, ref):
        return 100 * z * v / ref if z >= FLOOR else None

    v = rates[-1]["g_s"]
    return dict(
        raw_per_g_s=float(values.mean()),
        per_g_s=z,
        at_reference_rate_ug_m3=z * v,
        fraction_percent=index(v, gas["0"]["as_NO2"]),
        clock_percent={k: index(v, a["as_NO2"]) for k, a in gas.items()},
        by_year_percent={
            str(row["year"]): index(row["g_s"], gas["0"]["as_NO2"]) for row in rates
        },
    )


def analyse(a, raw):
    rates = check(a, raw)
    baseline = json.loads(json.dumps(assemble(), allow_nan=False))
    require(baseline == read(DATA / "assessment.json"), "Rerun the assessment")
    require(baseline["NOx_rate_g_s"] == rates[-1]["g_s"], "Different emission scale")
    info = dict(
        units="Mean gas concentrations in µg/m³ as NO2 at 293 K and 101.3 kPa",
        definition="100 times mean passive tracer at reference rate divided by mean measured NOx as NO2. No chemical conversion, health estimate or future reading.",
        first_utc=utc(TIMES[0]),
        end_utc_exclusive=utc(TIMES[-1] + H),
        rates=rates,
        floor=FLOOR,
        sample_sha256=short.sha(DATA / "matched-inputs.json"),
        assessment_sha256=short.sha(DATA / "assessment.json"),
        stations={},
    )
    for j, key in enumerate(short.SITES):
        gas, conversion = measures(raw, key)
        source = raw["observed"][key]
        item = dict(name=source["name"], cell=source["cell"], clocks=gas, fields={})
        days = {str(i + 5): measures(raw, key, i * 24, (i + 1) * 24) for i in range(4)}
        item["daily_clocks"] = {d: q[0] for d, q in days.items()}
        for shift in gas:
            np.testing.assert_allclose(
                np.mean([d[0][shift]["as_NO2"] for d in days.values()]),
                gas[shift]["as_NO2"],
                rtol=0,
                atol=1.0e-10,
            )
        for field, r in baseline["methods"].items():
            item["fields"][field] = {}
            for site, h in r["sites"].items():
                rows = read(DATA / "runs" / f"{site}-{field}-history.json")["hours"][
                    48:
                ]
                require(
                    [v["utc"] for v in rows] == [utc(t) for t in TIMES], "Tracer time"
                )
                by = {}
                for support in ("cell", "patch"):
                    values = np.asarray([v[support][j] for v in rows])
                    rec = scale(values, conversion, gas, rates)
                    require(
                        abs(rec["raw_per_g_s"] - h["last_96"][support]["continuous"][j])
                        < 1.0e-12,
                        "Reading support",
                    )
                    if support == "cell":
                        for day, (start, stop) in baseline["windows"].items():
                            section = slice(start - 48, stop - 48)
                            signal = float(
                                np.mean(values[section] * conversion[section])
                            )
                            ref = h["episodes"][day]["NOx_scale"][key]["continuous"][
                                "cell_ug_m3"
                            ]
                            np.testing.assert_allclose(
                                signal, ref, rtol=1.0e-12, atol=1.0e-19
                            )
                    rec["daily"] = {
                        d: scale(values[24 * i : 24 * (i + 1)], v, g, rates)
                        for i, (d, (g, v)) in enumerate(days.items())
                    }
                    np.testing.assert_allclose(
                        np.mean([x["per_g_s"] for x in rec["daily"].values()]),
                        rec["per_g_s"],
                        rtol=0,
                        atol=1.0e-12,
                    )
                    by[support] = rec
                item["fields"][field][site] = by
        info["stations"][key] = item
    return info


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument(
        "--obs", type=Path, help="Pinned observation and cropped weather archive"
    )
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    f, g = DATA / "matched-inputs.json", DATA / "matched.json"
    if args.obs:
        sampled = sample(args)
        if args.write:
            save(f, sampled)
        require(sampled == read(f), "Changed sampled inputs")
    raw = read(f)
    result = analyse(args, raw)
    if args.write:
        save(g, result)
    require(result == read(g), "Changed paired results")
    for k, item in result["stations"].items():
        print(
            k,
            "NOx",
            item["clocks"]["0"]["as_NO2"],
            "channel err",
            item["clocks"]["0"]["channel_relative_mae"],
        )
        for m, r in item["fields"].items():
            print(
                m, *[r[z]["cell"]["fraction_percent"] for z in ("ferrania", "cengio")]
            )
