"""Compare annual station concentrations with separate reference levels.

No individual hazard, exposure or cause is calculated by this module.
"""

from pathlib import Path
import math
import argparse
import json

HERE = Path(__file__).resolve().parent
CAIRO = ("Bragno", "Mazzucca", "Villa Sanguinetti")


def build():
    meta = json.loads((HERE / "references.json").read_bytes())
    obs = json.loads((HERE.parent / meta["observations"]).read_bytes())
    metrics = []
    for variable in meta["annual"]:
        stations = {}
        for r in obs:
            if r["metric"] != "annual_mean" or r["pollutant"] != variable["code"]:
                continue
            if r["unit"] != variable["unit"]:
                raise ValueError(f"Different measurement units for {variable['code']}")
            for name, v in r["stations"].items():
                if name in stations or not math.isfinite(v) or v < 0:
                    raise ValueError(f"Ambiguous record for {name}")
                stations[name] = dict(
                    observed=v,
                    page=r["page"],
                    minus_who=v - variable["who2021"] if variable["who2021"] else None,
                    minus_2030=v - variable["italy2030"],
                )
        if set(CAIRO) - set(stations):
            raise ValueError(f"Missing Cairo station for {variable['code']}")
        metrics.append(dict(**variable, stations=stations))
    values = {r["code"]: [r["stations"][n]["observed"] for n in CAIRO] for r in metrics}
    differences = dict(
        pm10_difference_ug_m3=values["PM10"][0] - values["PM10"][2],
        bap_ratio=values["BaP"][0] / values["BaP"][2],
    )
    local = json.loads((HERE / "bap.json").read_bytes())
    series = local["values"]
    if local["unit"] != "ng/m³" or local["target_annual"] != 1:
        raise ValueError("Check units and annual target in table A5")
    if [series[c]["2025"] for c in CAIRO] != values["BaP"]:
        raise ValueError("Regional and local results disagree")
    both_years = [
        y
        for y in range(2017, 2026)
        if all(series[c][str(y)] > local["target_annual"] for c in CAIRO[:2])
    ]
    if both_years != list(range(2019, 2026)):
        raise ValueError("Verify the sequence of annual means above target")
    if (
        not math.isclose(differences["bap_ratio"], 3)
        or differences["pm10_difference_ug_m3"] != 1
    ):
        raise ValueError("Check published Bragno–Villa Sanguinetti comparison")
    return dict(
        year=meta["year"],
        as_of=meta["as_of"],
        sites=CAIRO,
        annual=metrics,
        bap_above_target_bragno_and_mazzucca=both_years,
        bap_source_discrepancy=local["discrepancy"],
        bragno_vs_villa=differences,
        sources=meta["sources"],
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    out = json.dumps(build(), ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    dest = HERE / "comparison.json"
    if args.write:
        dest.write_text(out)
    elif dest.read_text() != out:
        raise SystemExit("Annual comparison changed. Verify the source edition.")
    for row in build()["annual"]:
        print(
            row["label"], row["unit"], [row["stations"][s]["observed"] for s in CAIRO]
        )
