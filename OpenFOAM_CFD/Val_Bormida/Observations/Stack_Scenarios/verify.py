"""Recheck the reference dataset and, optionally, the publisher's original PDF tables."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent
MONTH_ROWS = {"NOx": "NOx", "SOx": "SO2", "dust": "Polveri", "CO": "CO"}
ANNUAL_ROWS = {"NOx": "Ossidi di Azoto", "SOx": "Ossidi di Zolfo", "dust": "Polveri", "CO": "Monossido di Carbonio"}


def matched_mass_kg_h(c_ref, q_dry_measured, o2_measured_dry, o2_reference=11):
    """Same interval, dry concentration in mg/Nm3 at Oref, dry normal flow at measured O2."""
    if not 0 <= o2_measured_dry < 21 or not 0 <= o2_reference < 21 or min(q_dry_measured, c_ref) < 0:
        raise ValueError("Check dry oxygen convention, volume and concentration")
    return c_ref * q_dry_measured * (21 - o2_measured_dry) / (21 - o2_reference) / 1e6


def extract_page(pdf, page):
    return subprocess.check_output(
        ["pdftotext", "-layout", "-f", str(page), "-l", str(page), str(pdf), "-"], text=True
    )


def pdf_checks(data, directory):
    for name, row in data["sources"].items():
        if "sha256" in row:
            file = directory / (name + ".pdf")
            assert hashlib.sha256(file.read_bytes()).hexdigest() == row["sha256"], name
    month = extract_page(directory / "modena-dec25.pdf", 11)
    month_rows = {**{k: data["monthly"]["pollutants"][s] for s, k in MONTH_ROWS.items()},
                  **{k: data["monthly"][s] for s, k in [
                      ("flow", "PORTATA"), ("gas_temperature_degC", "T"),
                      ("O2_vol_pct", "O2"), ("H2O_vol_pct", "H2O")]}}
    for label, expected in month_rows.items():
        row = next(s for s in month.splitlines() if s.split()[:1] == [label])
        actual = [float(v.replace(",", ".")) for v in row.split()[-3:]]
        assert actual == expected, (label, actual, expected)
    mass = extract_page(directory / "modena-23.pdf", 12)
    years = extract_page(directory / "modena-23.pdf", 11)
    for species, label in ANNUAL_ROWS.items():
        row = next(s for s in mass.splitlines() if s.strip().startswith(label) and "anno" in s)
        assert int(row.split()[-2]) == data["annual"]["actual_emitted_mass"][species], species
    for label, field in [("Ore di Funzionamento", "hours_operating"), ("Rifiuti Inceneriti", "waste_incinerated_t")]:
        row = next(s for s in years.splitlines() if s.strip().startswith(label))
        assert int(row.split()[-1]) == data["annual"][field]
    legal = extract_page(directory / "gu-it.pdf", 58)
    for label, value in [("Polvere totale", 10), ("Biossido di zolfo", 50), ("Monossido di azoto", 200)]:
        row = next(s for s in legal.splitlines() if s.strip().startswith(label))
        assert row.split()[-1] == str(value), label
    assert "50 mg/Nm3 come valore medio giornaliero" in extract_page(directory / "gu-it.pdf", 60)
    european = directory / "bat-eu.pdf"
    for page, pattern in [(22,r"Polveri\s+<\s*2–5"), (24,r"SO2\s+5–30"),
                          (25,r"NOX\s+50–120"), (25,r"CO\s+10-50")]:
        assert re.search(pattern, extract_page(european, page)), pattern


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, help="Local originals named SOURCE-KEY.pdf")
    args = parser.parse_args()
    data = json.loads((HERE / "stack-reference.json").read_text())
    m, annual, rules = data["monthly"], data["annual"], data["regulatory_context"]
    assert m["hours_operating"] + m["hours_without_waste_feed"] == 31 * 24
    assert m["period"] == "2025-12" and annual["period"] == "2023"
    assert set(annual["actual_emitted_mass"]) == set(m["pollutants"]) == set(MONTH_ROWS)
    for minimum, maximum, average in list(m["pollutants"].values()) + [m[k] for k in ("flow","gas_temperature_degC","H2O_vol_pct","O2_vol_pct")]:
        assert minimum <= average <= maximum
    for s in MONTH_ROWS:
        assert rules["eu_new_installation"][s]["upper"] <= rules["italy_national"]["daily_limits"][s]
    # Two synthetic unit tests with matched intervals, not a reconstruction of plant releases.
    assert math.isclose(matched_mass_kg_h(10, 100000, 11), 1)
    assert math.isclose(matched_mass_kg_h(10, 100000, 12), 0.9)
    assert matched_mass_kg_h(0, 100000, 11) == 0
    assert all(v is None for k, v in data["liguria"].items() if k.startswith("project_specific_"))
    if args.source_dir:
        pdf_checks(data, args.source_dir)
    print("Specie | kg 2023 | kg per ora registrata | g per t di rifiuto incenerito")
    for s, mass in annual["actual_emitted_mass"].items():
        per_hour = mass / annual["hours_operating"]
        per_tonne = 1000 * mass / annual["waste_incinerated_t"]
        print(f"{s:5} {mass:9d} {per_hour:12.5f} {per_tonne:16.5f}")
    print("OK", "(incluse impronte, tabelle PDF e condizioni di unità)" if args.source_dir else "(dati e unità)")


if __name__ == "__main__":
    main()
