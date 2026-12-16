"""Reduce *every* completed paired variant to auditable 12 h source contrasts."""

from pathlib import Path
import argparse
import json
import math

SITES = ("ferrania", "cengio")
POINTS = ("Bragno", "Mazzucca", "Villa Sanguinetti", "Savona · Istituto Nautico")


def contrasts(ledger):
    cases = ledger["cases"]

    def ident(day, source, label):
        return f"{day}-{source}-{label}"

    labelled = set()
    for key, row in cases.items():
        if row["tag"]:
            parts = key.split("-")
            if len(parts) != 4 or parts[1] not in SITES or parts[0] not in {"5", "8"}:
                raise ValueError(key)
            labelled.add("-".join(parts[-2:]))
    if "tag-60" not in labelled:
        raise ValueError("Reference field missing")
    if len(labelled) * 4 != sum(r["tag"] for r in cases.values()):
        raise ValueError(
            "Require both sites and both dates for every matched experiment"
        )
    if (
        ledger["sample_units"]
        != "microgram per cubic metre per gram per second of passive tracer"
    ):
        raise ValueError("Check scale")
    rows = {}
    for day in (5, 8):
        daily = {}
        for loc in POINTS:
            entries = {}
            for tag in sorted(labelled):
                means = {}
                for site in SITES:
                    record = cases[ident(day, site, tag)]
                    if record["initial_s"] != 0 or len(record["timeline"]) != 12:
                        raise ValueError("Exposure window")
                    r = record["samples"][loc]
                    if (
                        not math.isfinite(r["mean"])
                        or len(r["hourly"]) != 12
                        or not math.isclose(
                            sum(r["hourly"]) / 12,
                            r["mean"],
                            rel_tol=1.0e-7,
                            abs_tol=1.0e-20,
                        )
                    ):
                        raise ValueError(f"{day} {loc} {tag} {site} sample reduction")
                    means[site] = r["mean"]
                a, b = (means[s] for s in SITES)
                entries[tag] = dict(
                    **means,
                    difference_F_minus_C=a - b,
                    larger="equal" if a == b else ("ferrania" if a > b else "cengio"),
                )
            summary = {}
            for site in SITES:
                seq = {k: x[site] for k, x in entries.items()}
                summary[site] = dict(
                    reference=seq["tag-60"],
                    minimum=min(seq.values()),
                    maximum=max(seq.values()),
                    smallest_case=min(seq, key=seq.get),
                    largest_case=max(seq, key=seq.get),
                )
            summary["paired"] = len(entries)
            summary["larger_count"] = {
                k: sum(r["larger"] == k for r in entries.values())
                for k in (*SITES, "equal")
            }
            daily[loc] = dict(summary=summary, results=entries)
        rows[str(day)] = daily
    return dict(
        observation="modelled 0–20 m layer in the cell containing the station, not an instrument reading",
        unit=ledger["sample_units"],
        windows={"5": "2026-12-05 02–14 UTC", "8": "2026-12-08 05–17 UTC"},
        label="one paired variant contains four site × window runs, including the time-step refinement",
        qualification="Correlated sensitivity tests. Counts are not probabilistic weights. Near-zero differences do not imply detectability.",
        variants=sorted(labelled),
        days=rows,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("ledger", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    res = contrasts(json.loads(a.ledger.read_bytes()))
    if a.write:
        a.output.write_text(
            json.dumps(res, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
        )
    if res != json.loads(a.output.read_bytes()):
        raise ValueError("Site/window contrasts differ")
    for day, z in res["days"].items():
        for name, x in z.items():
            s = x["summary"]
            print(
                day,
                name,
                s["larger_count"],
                *[round(s[v]["reference"], 6) for v in SITES],
            )
