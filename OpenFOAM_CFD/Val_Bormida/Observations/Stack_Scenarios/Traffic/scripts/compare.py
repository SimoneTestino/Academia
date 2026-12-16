"""Annual emission mass comparison. All inputs are in ../data, no live requests."""

import argparse
import json
from math import isclose, isfinite
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parents[1]
GASES = ("NOx", "CO")


def equivalence(mass_kg, g_km, km):
    """Return a distance and a count of standard travel budgets for one substance."""
    if not all(map(isfinite, (mass_kg, g_km, km))) or mass_kg < 0 or min(g_km, km) <= 0:
        raise ValueError(
            "Mass must be non-negative. Distance and factor must be positive."
        )
    vehicle_km = 1000 * mass_kg / g_km
    return {"vehicle_km": vehicle_km, "cars_at_km": vehicle_km / km}


def describe(values):
    return {"min": min(values), "median": median(values), "max": max(values)}


def build():
    meta = json.loads((ROOT / "data/sources.json").read_text())
    d = json.loads((ROOT / "data/inputs.json").read_text())
    last, km, tonnes = d["annual"][-1], meta["base_km"], meta["comparison_t"]
    if [r["year"] for r in d["annual"]] != list(range(2014, 2024)):
        raise ValueError("Unexpected history")
    output = {
        "km": km,
        "comparison_t": tonnes,
        "reference": last,
        "basis": "annual_mass_only",
        "gases": {},
    }
    for gas in GASES:
        key = gas + "_kg"
        intensity = [r[key] / r["waste_t"] for r in d["annual"]]
        values = [i * tonnes for i in intensity]
        result = {
            "operating_g_s": last[key] * 1000 / (last["hours"] * 3600),
            "kg_per_t": describe(intensity),
            "comparison_kg": describe(values),
            "by_vehicle": {},
        }
        for kind, factors in d["g_per_km"].items():
            f = factors[gas]
            mileage = meta["diesel_km"] if kind == "diesel" else km
            n = equivalence(last[key], f, mileage)
            if not isclose(
                n["cars_at_km"] * mileage * f / 1000, last[key], rel_tol=1e-12
            ):
                raise ArithmeticError("Mass balance error")
            result["by_vehicle"][kind] = {
                "g_per_km": f,
                "km": mileage,
                "constant_mileage": equivalence(last[key], f, km),
                "reference": n,
                "reference_factor_2022": equivalence(
                    last[key], d["g_per_km_2022"][kind][gas], mileage
                ),
                "comparison_cars": describe(
                    [equivalence(v, f, mileage)["cars_at_km"] for v in values]
                ),
            }
        output["gases"][gas] = result
    # Three scenarios under an explicit full-throughput assumption. Page 3 describes
    # a market consultation and cannot establish the rating of a winning proposal.
    output["throughput"] = []
    for amount in (tonnes, *meta["early_capacity_t"]):
        cases = {}
        for gas in GASES:
            by_year = [r[gas + "_kg"] / r["waste_t"] * amount for r in d["annual"]]
            cases[gas] = {"kg": describe(by_year)}
            for group, km_y in (("fleet", km), ("diesel", meta["diesel_km"])):
                cases[gas][group] = describe(
                    [
                        equivalence(v, d["g_per_km"][group][gas], km_y)["cars_at_km"]
                        for v in by_year
                    ]
                )
        output["throughput"].append(
            dict(
                tonnes=amount,
                basis="minimum" if amount == tonnes else "exploratory",
                gases=cases,
            )
        )
    nox, co = [
        output["gases"][k]["by_vehicle"]["fleet"]["reference"]["cars_at_km"]
        for k in GASES
    ]
    output["nox_over_co_count"] = nox / co
    # Compare declared stacks for the same calendar year. A shared denominator of
    # tonnes burned is not available here for all plants. Do not rank efficiency.
    output["plants_2023"] = {}
    for plant, history in {"Modena": d["annual"], **d["other_plants"]}.items():
        (sample,) = [r for r in history if r["year"] == 2023]
        specs = {}
        for gas in GASES:
            mass = sample[gas + "_kg"]
            specs[gas] = dict(mass_kg=mass)
            for key, vals in output["gases"][gas]["by_vehicle"].items():
                specs[gas][key] = equivalence(mass, vals["g_per_km"], vals["km"])
        output["plants_2023"][plant] = specs
    output["torino_intensity_kg_t"] = {
        gas: [row[gas + "_kg"] / row["waste_t"] for row in d["other_plants"]["Torino"]]
        for gas in GASES
    }
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    o = build()
    path = ROOT / "data/comparison.json"
    if args.write:
        path.write_text(json.dumps(o, indent=2) + "\n")
    elif o != json.loads(path.read_text()):
        raise SystemExit("Derived file differs from arithmetic. Reconcile the inputs.")
    for gas, study in o["gases"].items():
        for name, row in study["by_vehicle"].items():
            print(
                gas,
                name,
                "reference car-years",
                round(row["reference"]["cars_at_km"], 1),
                "million vehicle-km",
                round(row["reference"]["vehicle_km"] / 1e6, 3),
                "sensitivity (same mass with 2022 factors)",
                round(row["reference_factor_2022"]["cars_at_km"], 1),
                "scaled ten-year range",
                [round(v, 1) for v in row["comparison_cars"].values()],
            )
