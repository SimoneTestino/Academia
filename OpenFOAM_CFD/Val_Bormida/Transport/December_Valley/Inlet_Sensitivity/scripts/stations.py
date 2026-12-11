"""Sample the two Ferrania footprint pairs in the same OPAS station cells."""

import argparse
import json
from pathlib import Path

import numpy as np
from profile_check import digest
from diagnostics import field, native_centres


def compare(case_root, case_results, archived):
    reference = json.loads((archived / "receptors.json").read_bytes())
    if reference["horizontal_m"] != 500 or reference["layer_agl_m"] != [0, 20]:
        raise ValueError("Unexpected archived station support")
    days = {}
    for day in ("5", "8"):
        label = f"{day}-ferrania-thermal"
        central = json.loads((archived / (label + ".json")).read_bytes())
        station_info = reference["cases"][label]
        if central["snapshots"][-1]["field_sha256"] != station_info["field_sha256"]:
            raise ValueError("Published station and grid records do not match")
        samples = {}
        for variant in ("reference", "matched"):
            key = f"{day}-{variant}"
            case = case_root / key
            qa = json.loads((case_results / (key + ".json")).read_bytes())
            snap = qa["snapshots"][-1]
            path = case / str(int(snap["time_label"])) / "T"
            if (
                digest(path) != snap["field_sha256"]
                or qa["bounds_m"] != central["bounds_m"]
                or qa["native_wind_sha256"] != central["native_wind_sha256"]
            ):
                raise ValueError(
                    "Native field differs from the checked grid or recorded solution"
                )
            n = qa["cells"]
            c = native_centres(case / "0/C", n)
            ix, iy = np.floor(c[:, :2] / 500).astype(int).T
            values = field(path.read_text(), "internalField", n)
            for station in station_info["stations"]:
                x, y = station["cell_xy"]
                ids = np.flatnonzero((ix == x) & (iy == y))
                if len(ids) != 13:
                    raise ValueError("Invalid receptor column")
                low = ids[np.argmin(c[ids, 2])]
                row = samples.setdefault(
                    station["id"], dict(name=station["name"], cell_xy=[x, y])
                )
                row[variant + "_s_m3"] = float(values[low])
        for row in samples.values():
            row["matched_minus_reference_s_m3"] = (
                row["matched_s_m3"] - row["reference_s_m3"]
            )
        days[label] = samples
    return dict(
        unit="s/m³",
        support="500 m by 500 m, lowest 0–20 m AGL, continuous unit-rate inert release",
        cases=days,
        interpretation="Differences between two calculations using the same paired winds and coarse industrial grid. The 5 December matched carrier is numerically unresolved. No station concentration measurement was used or predicted.",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("case_root", type=Path)
    cli.add_argument("results", type=Path)
    cli.add_argument("archived", type=Path)
    cli.add_argument("output", type=Path)
    a = cli.parse_args()
    a.output.write_text(
        json.dumps(
            compare(a.case_root, a.results, a.archived),
            indent=2,
            ensure_ascii=False,
            allow_nan=False,
        )
        + "\n"
    )
