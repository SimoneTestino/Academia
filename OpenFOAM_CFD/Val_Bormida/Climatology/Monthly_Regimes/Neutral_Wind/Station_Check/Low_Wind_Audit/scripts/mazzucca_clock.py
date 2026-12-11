"""Locate OPAS row labels within EEA NO2 reporting intervals at Cairo–Mazzucca."""

import argparse
import hashlib
import json
from datetime import datetime, timedelta
from decimal import Decimal
from pathlib import Path
from statistics import mean

OPAS = "https://opas.isprambiente.it/ws/val/SV-MAZZUCCA-MONTENOTTE.json"
EEA = (
    "https://eeadmz1batchservice02.blob.core.windows.net/airquality-p/IT/"
    "SPO.IT2107A_8_chemi_2012-01-01_00_00_00.parquet"
)
HOUR = timedelta(hours=1)
SHIFTS = (-1, 0, 1)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def compare(opas_path, eea_path):
    import duckdb

    if json.loads(opas_path.with_suffix(".receipt.json").read_bytes())[
        "sha256"
    ] != digest(opas_path):
        raise ValueError("OPAS response differs from the original capture")
    opas = {}
    for row in json.loads(opas_path.read_bytes(), parse_float=Decimal):
        if row["NOME_STAZIONE"] != "SV-MAZZUCCA-MONTENOTTE":
            raise ValueError("Unexpected OPAS station")
        if row["NO2"] is None or row["VALIDAZIONE"] != "OPERATORE_PRIMO_LIVELLO":
            continue
        t = datetime.strptime(row["STR_DATA_OSSERVAZIONE"], "%d-%m-%Y %H")
        if t in opas:
            raise ValueError("Duplicate OPAS row label")
        opas[t] = Decimal(row["NO2"])
    connection = duckdb.connect()
    rows = connection.execute(
        'SELECT Samplingpoint, Pollutant, Start, "End", Value, Unit, AggType '
        "FROM read_parquet(?) WHERE Validity = 1 AND Value >= 0 ORDER BY Start",
        [str(eea_path)],
    ).fetchall()
    pairs = []
    previous = None
    for station, pollutant, t, end, value, unit, aggregation in rows:
        if (
            station != "IT/SPO.IT2107A_8_chemi_2012-01-01_00:00:00"
            or pollutant != 8
            or unit != "ug.m-3"
            or aggregation != "hour"
            or end - t != HOUR
            or t == previous
        ):
            raise ValueError("Unexpected or duplicate EEA observation")
        previous = t
        labels = [t + shift * HOUR for shift in SHIFTS]
        if all(label in opas for label in labels):
            pairs.append(
                [
                    t.isoformat(timespec="minutes"),
                    str(value.normalize()),
                    *[str(opas[label]) for label in labels],
                ]
            )
    if not pairs:
        raise ValueError("No complete three-label comparisons")
    scores = {}
    for i, shift in enumerate(SHIFTS, 2):
        residuals = [abs(Decimal(row[i]) - Decimal(row[1])) for row in pairs]
        scores[str(shift)] = {
            "within_0_01_ug_m3": sum(d <= Decimal("0.01") for d in residuals),
            "mae_ug_m3": round(float(mean(residuals)), 6),
        }
    return {
        "source": {
            "OPAS": OPAS,
            "EEA": EEA,
            "dataflow": "E2a",
            "EEA_documentation": "https://eeadmz1-downloads-webapp.azurewebsites.net/",
            "OPAS_sha256": digest(opas_path),
            "EEA_sha256": digest(eea_path),
        },
        "interpretation": (
            "EEA hourly Start and End are in UTC+1. Compare the same EEA intervals "
            "with OPAS NO2 on the row labelled Start - 1 h, Start and Start + 1 h. "
            "The wind fields share the OPAS row. The averaging window of the "
            "anemometer requires separate instrument metadata."
        ),
        "paired_hours": len(pairs),
        "first_CET": pairs[0][0],
        "last_CET": pairs[-1][0],
        "scores_by_OPAS_hours_after_EEA_start": scores,
        "columns": [
            "EEA_start_CET",
            "EEA_NO2",
            "OPAS_previous",
            "OPAS_same",
            "OPAS_next",
        ],
        "pairs": pairs,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("opas", type=Path)
    cli.add_argument("eea", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    args.output.write_text(json.dumps(compare(args.opas, args.eea), indent=2) + "\n")
