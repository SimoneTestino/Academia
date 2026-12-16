"""Cross-check the archived calculations without importing the production code."""

from decimal import Decimal
from pathlib import Path
import json

root = Path(__file__).resolve().parents[1] / "data"


def read(key):
    return json.loads(
        (root / (key + ".json")).read_text(), parse_float=Decimal, parse_int=Decimal
    )


o, d = read("comparison"), read("inputs")


def close(a, b):
    if abs(a - b) > Decimal("1e-8"):
        raise ArithmeticError(f"{a} vs {b}")


for city, group in {"Modena": d["annual"], **d["other_plants"]}.items():
    (cur,) = [r for r in group if r["year"] == 2023]
    for gas in ("NOx", "CO"):
        row = o["plants_2023"][city][gas]
        mass = cur[gas + "_kg"]
        close(row["mass_kg"], mass)
        for fleet, km in (("fleet", 10949), ("diesel", 13383)):
            close(
                row[fleet]["cars_at_km"] * km * d["g_per_km"][fleet][gas] / 1000, mass
            )
            close(row[fleet]["vehicle_km"] * d["g_per_km"][fleet][gas] / 1000, mass)
for gas in ("NOx", "CO"):
    annual = sorted(t[gas + "_kg"] * 220000 / t["waste_t"] for t in d["annual"])
    estimates = o["gases"][gas]["comparison_kg"]
    for key, v in zip(
        ("min", "median", "max"),
        (annual[0], (annual[4] + annual[5]) / 2, annual[-1]),
        strict=True,
    ):
        close(estimates[key], v)
    for r, k in zip(
        d["other_plants"]["Torino"], o["torino_intensity_kg_t"][gas], strict=True
    ):
        close(k * r["waste_t"], r[gas + "_kg"])
print(
    "12 inventory-to-distance identities, three plant records and two ten-year scenarios checked"
)
