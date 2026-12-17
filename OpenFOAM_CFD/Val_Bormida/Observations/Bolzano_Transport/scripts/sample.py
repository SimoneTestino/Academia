"""Reduce every native ten-minute history on the original window supports."""

import csv
import io
from collections import defaultdict
from datetime import datetime
from types import SimpleNamespace
from zipfile import ZipFile

import basin as b
import flow
import numpy as np
import pulse
from basin import ensure
from scipy.stats import rankdata

GAS = 8.31446261815324
MOLAR_KG = 0.146055
THRESHOLD = 30.0


def stamp(t):
    return int((datetime.fromisoformat(t) - b.START).total_seconds())


def read_samples(a):
    for name, dig in flow.INPUT.items():
        ensure(b.sha(a.archives / name) == dig, "Unexpected " + name)
    with ZipFile(a.archives / "series.zip") as z:
        f = io.StringIO(z.read("datasets/BTEX_SF6.tab").decode().split("*/\n", 1)[1])
    with ZipFile(a.archives / "original.zip") as z:
        g = io.StringIO(z.read("OriginalFiles/BTEX_SF6.dat").decode())
    tab, campaign = {}, {}
    for table, names, stream in (
        (
            tab,
            (
                "Sample ID",
                "Date/Time (sampling start)",
                "Date/Time (sampling end)",
                "Method comm (VB: vacuum-filled glass bottl...)",
                "SF6 [pptv]",
            ),
            f,
        ),
        (campaign, ("ID", "SamplingStart", "SamplingEnd", "Method", "SF6 [ppt]"), g),
    ):
        for r in csv.DictReader(stream, delimiter="\t"):
            if not any((v or "").strip() for v in r.values()):
                continue
            k, ti, tf, dev, c = [r[x].strip() for x in names]
            start, end = stamp(ti), stamp(tf)
            key = (k, start // 60, end // 60, dev)
            ensure(
                key not in table and 0 <= start < end <= b.STEPS * b.SEG,
                "Invalid sample window",
            )
            coords = tuple(
                float(r[j])
                for j in (
                    ("Longitude", "Latitude", "Elevation [m a.s.l.]")
                    if table is tab
                    else ("Lon. [E]", "Lat. [N]", "Alt. [m ASL]")
                )
            )
            ensure(not c or float(c) >= THRESHOLD, "Reported value below threshold")
            table[key] = SimpleNamespace(
                site=k,
                t0=start,
                t1=end,
                device=dev,
                coordinates=coords,
                value=float(c) if c else None,
            )
    matched = {k: campaign[k] for k in tab}
    ensure(
        (len(tab), len(matched), len(campaign)) == (79, 79, 84), "Unexpected archive"
    )
    diff = [k for k in tab if tab[k].value != matched[k].value]
    shift = [k for k in tab if (tab[k].t0, tab[k].t1) != (matched[k].t0, matched[k].t1)]
    ensure(
        [x[0] for x in diff] == ["ASP14"] * 3 and [x[0] for x in shift] == ["ASP11"],
        "Unresolved archive differences",
    )
    origin = {r.site: r.coordinates for r in tab.values()}
    ensure(
        all(r.coordinates == origin[r.site] for r in campaign.values()), "Station moved"
    )
    return {
        name: [s[k] for k in sorted(s)]
        for name, s in (("table", tab), ("matched", matched), ("archive", campaign))
    }


def conversion(a, met):
    # Reference pressure at in-domain station 83200MS, paired to the same ten-minute interval.
    # Temperature is the same measured column used for stability.
    with ZipFile(a.archives / "series.zip") as z:
        f = io.StringIO(
            z.read("datasets/BTEX_Import_weatherSt.tab").decode().split("*/\n", 1)[1]
        )
    by = {}
    for row in csv.DictReader(f, delimiter="\t"):
        if row["Event"] != "83200MS":
            continue
        t = datetime.fromisoformat(row["Date/Time"])
        if b.START < t <= b.END:
            ensure(
                float(row["Elevation [m a.s.l.]"]) == 254 and t not in by, "Barometer"
            )
            by[t] = 100.0 * float(row["PPPP [hPa]"])
    ensure(
        len(by) == b.STEPS and min(by.values()) > 93000 and max(by.values()) < 105000,
        "Invalid pressure",
    )
    heights = {s: height for s, (p, height) in b.points(a).items()}
    output = defaultdict(list)
    for i in range(b.STEPS):
        v, temp, _ = flow.t_profile(met, i)
        for k, height in heights.items():
            T = np.interp(height - b.BASE, v, temp)
            P = by[b.climate(i + 1)] * np.exp(-9.80665 * (height - 254) / (287.05 * T))
            output[k].append(1.0e12 * GAS * T / (P * MOLAR_KG))
    return {k: np.array(v) for k, v in output.items()}


def weights(a, g):
    def width(t, y):
        return np.maximum(
            0.0, np.minimum(t + a.dx / 2, y + 375) - np.maximum(t - a.dx / 2, y - 375)
        )

    output = {}
    for k, (p, h) in b.points(a).items():
        mat = width(g.y, p.imag)[:, None] * width(g.x, p.real)[None, :] / 750**2
        cell = (int((p.imag - a.bounds[1]) / a.dx), int((p.real - a.bounds[0]) / a.dx))
        x, y = g.xy[cell].real, g.xy[cell].imag
        ensure(
            abs(p.real - x) <= a.dx / 2
            and abs(p.imag - y) <= a.dx / 2
            and abs(mat.sum() - 1) < 1.0e-12,
            "Sampler support",
        )
        idx = np.where(mat > 0)
        output[k] = cell, idx, mat[idx]
    return output


def reduce(a, g, test, conversion_table, samples):
    ledger = b.read(pulse.footprint(a, test))
    pdir = pulse.storage(a, test)
    hourly = weights(a, g)
    dt = ledger["dt"]
    stamps = np.arange(0, b.STEPS * b.SEG, dt)
    local = {k: np.empty((len(stamps), 2)) for k in hourly}
    for i, rec in enumerate(ledger["intervals"]):
        with np.load(pdir / ("%02d.npz" % i)) as saved:
            series = saved["ground"]
        ensure(
            b.digest(series.tobytes()) == rec["ground_sha"]
            and series.shape == (int(b.SEG / dt), *g.xy.shape),
            "Near-surface time series",
        )
        for code, (cell, idx, w) in hourly.items():
            direct = series[:, cell[0], cell[1]]
            support = series[:, idx[0], idx[1]] @ w
            chunk = slice(i * len(series), (i + 1) * len(series))
            local[code][chunk] = (
                np.column_stack((direct, support)) * conversion_table[code][i]
            )
    answer = {}
    for name, subset in samples.items():
        values = []
        for r in subset:
            d = np.maximum(
                0.0, np.minimum(stamps + dt, r.t1) - np.maximum(stamps, r.t0)
            )
            ensure(d.sum() == r.t1 - r.t0 and r.t1 > r.t0, "Truncated sample")
            c = (d / d.sum()) @ local[r.site]
            values.append([float(x) for x in c])
        answer[name] = values
    return answer


def rank(x, y):
    a = rankdata(x)
    c = rankdata(y)
    if a.max() == a.min() or c.max() == c.min():
        return None
    return float(np.corrcoef(a, c)[0, 1])


def errors(obs, pred):
    quantified = np.array([v is not None for v in obs], bool)
    y = np.array([float(v or 0.0) for v in obs])
    rc = np.asarray(pred)
    estimate = rc >= THRESHOLD
    hit = quantified & estimate
    missed = quantified & ~estimate
    false_alarm = ~quantified & estimate
    off = ~quantified & ~estimate
    delta = (rc - y)[quantified]
    score = dict(
        n=len(obs),
        measured=int(quantified.sum()),
        modelled=int(estimate.sum()),
        hit=int(hit.sum()),
        miss=int(missed.sum()),
        false_alarm=int(false_alarm.sum()),
        below_both=int(off.sum()),
        rank=rank(y, rc),
        rank_model_tied=rank(y, rc * estimate),
        mean_absolute_pptv=float(np.mean(abs(delta))) if len(delta) else None,
        nmae=float(np.sum(abs(delta)) / np.sum(y)) if y.sum() > 0 else None,
        bias_pptv=float(np.mean(delta)) if len(delta) else None,
        within_factor_two=int(
            np.sum(
                (rc[quantified] >= 0.5 * y[quantified])
                & (rc[quantified] <= 2 * y[quantified])
            )
        ),
        additive_bound_min_nmae=float(
            np.sum(np.maximum(0, np.maximum(delta, -delta - THRESHOLD))) / np.sum(y)
        )
        if y.sum() > 0
        else None,
    )
    ensure(
        score["hit"] + score["miss"] + score["false_alarm"] + score["below_both"]
        == len(obs),
        "Detection table",
    )
    return score


def summarize(samples, pred, name, values):
    records = [
        (r, y) for r, y in zip(samples, pred, strict=True) if r.site.startswith(name)
    ]
    sites = sorted(set(r.site for r, y in records))
    ensure(len(sites) == 14, "Site count changed")
    obs = [r.value for r, _ in records]
    scores = errors(obs, [y for _, y in records])
    observed = []
    model = []
    loo = {}
    for s in sites:
        pairs = [(r.value or 0.0, y) for r, y in records if r.site == s]
        x, z = zip(*pairs)
        # Means of censored records are not interpretable as observed concentrations.
        # Site rankings use the highest sampled value, keeping all non-detects tied.
        observed.append(max(x))
        model.append(max(z))
        keep = [(r.value or 0.0, y) for r, y in records if r.site != s]
        loo[s] = rank(*zip(*keep))
    scores["site_peak_rank"] = rank(observed, model)
    scores["sample_rank_omitting_each_site"] = loo
    valid = [v for v in loo.values() if v is not None]
    scores["range_omitting_one"] = [min(valid), max(valid)] if valid else None
    if name == "A":
        differing = [(r.value, y) for r, y in records if r.site == "ASP14"]
        scores["site_14"] = errors(*zip(*differing))
    suspect = [
        (r.value, y) for r, y in records if abs(values[r.site]["raw_minus_m"]) <= 15.0
    ]
    scores["terrain_agreement_15m"] = errors(*zip(*suspect))
    return scores


def assess(a, test, pred, samples):
    geom = b.read(b.OUT / ("mesh-" + str(a.dx) + ".json"))["elevation_errors"]
    ledger = b.read(pulse.footprint(a, test))
    surface = b.read(flow.footprint(a, ledger["fields"]))
    rows = ledger["intervals"]
    ensure(len(surface["intervals"]) == len(rows) == b.STEPS, "Ledger gaps")
    stats = {}
    for tag in ("M", "A"):
        by = defaultdict(float)
        for i, r in enumerate(rows):
            ensure(r["phi"] == surface["intervals"][i]["hashes"]["phi"], "Flow support")
            if r["input_kg"] > 0 and (i < 33) == (tag == "M"):
                by[r["location"]["kind"]] += r["input_kg"]
        stats[tag] = dict(by)
    out = {}
    for dataset, obs in samples.items():
        pair = np.array(pred[dataset])
        ensure(
            pair.shape == (len(obs), 2) and np.isfinite(pair).all(),
            "Sample/matrix alignment",
        )
        out[dataset] = {
            s: {tag: summarize(obs, y, tag, geom) for tag in ("M", "A")}
            for s, y in zip(("cell", "square"), pair.T, strict=True)
        }
    return dict(
        pulse_by_handoff_kg=stats,
        field=ledger["fields"],
        residual_kg=ledger["residual_kg"],
        max_co=ledger["peak_co"],
        dt=ledger["dt"],
        K_factor=ledger["K_factor"],
        grid_m=a.dx,
        results=out,
    )


def report(a):
    b.activate(a.project)
    samples = read_samples(a)
    if a.probe:
        met = flow.weather(a)
        conv = conversion(a, met)
        print(
            {k: len(v) for k, v in samples.items()},
            len(conv),
            {
                s: sum(
                    r.value is not None
                    for r in samples["table"]
                    if r.site.startswith(s)
                )
                for s in ["M", "A"]
            },
        )
        return
    if a.reduce:
        g = b.grid(a)
        conv = conversion(a, flow.weather(a))
    for k in a.tests:
        reg = flow.tag(a, k)
        f = b.OUT / ("samples-" + reg + ".json")
        if a.reduce:
            z = reduce(a, g, k, conv, samples)
            if a.write:
                b.save(f, z)
            ensure(b.read(f) == z, "Sampler integration changed")
        index = assess(a, k, b.read(f), samples)
        path = b.OUT / ("assessment-" + reg + ".json")
        if a.write:
            b.save(path, index)
        ensure(b.read(path) == index, "Scores changed")
        print(reg)
        for tag, item in index["results"]["table"]["cell"].items():
            print(
                tag,
                {
                    q: round(item[q], 3) if item[q] is not None else None
                    for q in [
                        "n",
                        "measured",
                        "hit",
                        "miss",
                        "false_alarm",
                        "rank",
                        "nmae",
                    ]
                },
                flush=True,
            )


if __name__ == "__main__":
    p = b.arg()
    p.add_argument("--probe", action="store_true")
    p.add_argument("--reduce", action="store_true")
    p.add_argument("--tests", nargs="+", default=["surface"], choices=list(pulse.CASES))
    report(b.prepare(p.parse_args()))
