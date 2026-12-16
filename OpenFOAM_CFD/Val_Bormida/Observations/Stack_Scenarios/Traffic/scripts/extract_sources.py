"""Re-extract the numerical inputs from the dated reports and two workbook vintages."""

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess

from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parents[1]
META = json.loads((ROOT / "data/sources.json").read_text())


def verified(path, name):
    if hashlib.sha256(path.read_bytes()).hexdigest() != META["sources"][name]["sha256"]:
        raise ValueError(
            f"{name}: the digital object changed. Check the edition and cells."
        )
    return path


def page(path, number):
    return subprocess.check_output(
        ["pdftotext", "-layout", "-f", str(number), "-l", str(number), str(path), "-"],
        text=True,
    )


def annual(path, last):
    text = page(path, 11)
    text = text[text.index("FLUSSI DI MASSA ANNUALI") :]
    years = list(range(last - 9, last + 1))
    if not re.search(r"\s+".join(map(str, years)), text):
        raise ValueError("Unexpected report period")

    def values(label):
        row = re.search("^" + label + r"[ \t]+(.*)$", text, re.M)
        if not row or len(row[1].split()) != 10:
            raise ValueError(f"Missing series: {label}")
        return [float(v) for v in row[1].split()]

    columns = {
        "hours": values("Ore di Funzionamento"),
        "waste_t": values("Rifiuti Inceneriti"),
        "NOx_kg": values("Ossidi di Azoto"),
        "CO_kg": values("Monossido di Carbonio"),
    }
    out = [
        {k: v[i] for k, v in columns.items()} | {"year": y} for i, y in enumerate(years)
    ]
    # Check that the selected series is the actual mass and not an allowed load.
    summary = page(path, 12)
    for k, label in (("NOx_kg", "Ossidi di Azoto"), ("CO_kg", "Monossido di Carbonio")):
        row = re.search("^" + label + r" +\(kg/anno\) +(.*)$", summary, re.M | re.I)
        if not row or float(row[1].split()[-2]) != out[-1][k]:
            raise ValueError(f"{last}: actual mass and summary disagree for {k}")
    return out


def external_plants(root):
    """Keep the other plants' reporting boundaries and unit conversions explicit."""
    data = {}
    for key, filename, number, years, unit, foot, scale in (
        ("Parma", "parma-2023.pdf", 42, [2021, 2022, 2023], "kg/a", "E25-E26", 1),
        (
            "Torino",
            "torino-2024.pdf",
            26,
            [2022, 2023, 2024],
            "t",
            "E1-1, E1-2, E1-3",
            1000,
        ),
    ):
        path = verified(root / filename, key.lower())
        text = page(path, number)
        if not re.search(r"\s+".join(map(str, years)), text) or foot not in text:
            raise ValueError(f"{key}: plant boundary or period changed")
        series = [dict(year=y) for y in years]
        for label in ("CO", "NOx"):
            matches = re.findall(
                r"^\s*"
                + label
                + r"\s+"
                + unit
                + r"\s+([0-9.,]+)\s+([0-9.,]+)\s+([0-9.,]+)",
                text,
                re.M | re.I,
            )
            if len(matches) != 1:
                raise ValueError(f"{key}: ambiguous mass row for {label}")
            for row, raw in zip(series, matches[0], strict=True):
                row[label + "_kg"] = round(
                    float(raw.replace(".", "").replace(",", ".")) * scale, 2
                )
        if key == "Torino":
            # Use material incinerated, not the weight received at the gate.
            tonnes = re.findall(
                r"^\s*Inceneriti\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)", page(path, 12), re.M
            )
            if len(tonnes) != 1:
                raise ValueError("Missing Torino incineration totals")
            for row, value in zip(series, tonnes[0], strict=True):
                row["waste_t"] = int(value.replace(".", ""))
        data[key] = series
    return data


def fleet(file, dated):
    book = load_workbook(file, read_only=True, data_only=True)
    factors = {}
    for key, tab, row, cols in (
        ("fleet", "categoria", 2, {"NOx": "E", "CO": "B"}),
        ("diesel", "categoria_alimentazione", 5, {"NOx": "F", "CO": "C"}),
    ):
        sh = book[tab]
        if sh[f"A{row}"].value != "Passenger Cars" or (
            key == "diesel" and sh[f"B{row}"].value != "Diesel"
        ):
            raise ValueError(f"{tab}: vehicle category changed")
        factors[key] = {}
        for gas, col in cols.items():
            label = " ".join(sh[col + "1"].value.split())
            expected = gas + (" 2022" if dated else "") + " g/km TOTALE"
            if label != expected:
                raise ValueError(f"Expected {expected}, found {label}")
            factors[key][gas] = sh[f"{col}{row}"].value
    book.close()
    return factors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sources", type=Path)
    parser.add_argument(
        "--previous", type=Path, help="Optional ISPRA file with the 2022 headers"
    )
    parser.add_argument(
        "--write",
        action="store_true",
        help="Replace the checked input after matching all digests",
    )
    args = parser.parse_args()
    src = args.sources
    prev = annual(verified(src / "modena-2022.pdf", "modena_2022"), 2022)
    recent = annual(verified(src / "modena-2023.pdf", "modena_2023"), 2023)
    if prev[1:] != recent[:-1]:
        raise ValueError("The adjacent annual reports disagree on the overlap")
    km = page(verified(src / "istat-km-2023.pdf", "istat"), 3).split("PROSPETTO 3.")[1]
    row = re.search(r"Autoveicoli trasporto passeggeri \(M1\).*?([\d.]+)\s*$", km, re.M)
    if not row or int(row[1].replace(".", "")) != META["base_km"]:
        raise ValueError("ISTAT distance does not agree")
    fuel = page(verified(src / "istat-km-2023.pdf", "istat"), 8).split("PROSPETTO 6.")[
        1
    ]
    for label, attr in [("Gasolio", "diesel_km"), ("Totale", "base_km")]:
        r = re.search(r"^\s*" + label + r"\s+.*?([\d.]+)\s*$", fuel, re.M)
        if not r or int(r[1].replace(".", "")) != META[attr]:
            raise ValueError(f"{label}: average passenger-car distance not reproduced")
    capacity = page(verified(src / "arlir-wte-avviso.pdf", "arlir"), 6)
    minimum = re.search(r"minimo ([0-9.]+) t/anno", capacity)
    if not minimum or int(minimum[1].replace(".", "")) != META["comparison_t"]:
        raise ValueError("Check consultation capacity against the public notice")
    initial = " ".join(page(verified(src / "arlir-wte-avviso.pdf", "arlir"), 3).split())
    band = re.search(r"compresa tra ([0-9.]+) e ([0-9.]+) tonnellate/anno", initial)
    options = re.search(
        r"riducibili a ([0-9.]+) t/anno od espandibili fino a ([0-9.]+) t/anno", initial
    )
    for found, label in ((band, "early_capacity_t"), (options, "early_options_t")):
        if (
            not found
            or [int(v.replace(".", "")) for v in found.groups()] != META[label]
        ):
            raise ValueError(f"{label} differs from page 3 of the ARLIR notice")
    fleet_factors = fleet(verified(src / "isprafleet.xlsx", "ispra"), False)
    out = ROOT / "data/inputs.json"
    frozen = json.loads(out.read_text()) if out.exists() else {}
    if not args.previous and args.write:
        raise ValueError("Both workbook vintages are needed to replace inputs")
    previous = (
        fleet(verified(args.previous, "ispra_2022"), True)
        if args.previous
        else frozen["g_per_km_2022"]
    )
    obj = {
        "annual": recent,
        "other_plants": external_plants(src),
        "g_per_km": fleet_factors,
        "g_per_km_2022": previous,
    }
    if args.write:
        out.write_text(json.dumps(obj, indent=2) + "\n")
    elif obj != frozen:
        raise ValueError("Input file and extracted results differ")
    print(
        "2014–23 time series checked, nine matching years, both annual totals, M1 distance and factors."
    )
    if not args.previous:
        print("The 2022 sensitivity uses frozen inputs only.")


if __name__ == "__main__":
    main()
