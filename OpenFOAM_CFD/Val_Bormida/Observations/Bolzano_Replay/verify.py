"""Independent check using integer replication and ordinary SciPy Spearman correlations."""

import argparse
from collections import Counter
from math import lcm
from pathlib import Path
import csv
import json
from scipy.stats import spearmanr


def verify(folder):
    with (folder / "paired-windows.csv").open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    replay = json.loads((folder / "observational-replay.json").read_text())
    report = json.loads((folder / "results.json").read_text())
    conflicts = {
        (item["key"][0], item["key"][1])
        for item in replay["measurement_reconciliation"]["mismatched_values"]
    }
    errors = []
    for phase, variants in report["campaigns"].items():
        for variant, summary in variants.items():
            samples = [
                row
                for row in rows
                if row["phase"] == {"morning": "M", "afternoon": "A"}[phase]
            ]
            if variant == "without_disputed":
                samples = [
                    r for r in samples if (r["station"], r["start"]) not in conflicts
                ]
            for trial in [summary, *summary["leave_one_site_out"]]:
                subset = [
                    r for r in samples if r["station"] != trial.get("omitted_site")
                ]
                counts = Counter(r["station"] for r in subset)
                common = lcm(*counts.values())
                assert (len(subset), len(counts)) == (trial["windows"], trial["sites"])
                for weighting in ("per_window", "equal_site"):
                    observed = []
                    footprint = []
                    distance = []
                    for r in subset:
                        copies = (
                            1
                            if weighting == "per_window"
                            else common // counts[r["station"]]
                        )
                        observed.extend(
                            [
                                float(r["observed_pptv"])
                                if r["observed_pptv"]
                                else float("-inf")
                            ]
                            * copies
                        )
                        footprint.extend([float(r["score_per_m2"])] * copies)
                        distance.extend([-float(r["horizontal_distance_m"])] * copies)
                    for key, score in [
                        ("footprint", footprint),
                        ("distance", distance),
                    ]:
                        result = float(spearmanr(score, observed).statistic)
                        errors.append(abs(result - trial[weighting][key]))
    assert len(errors) == 176 and max(errors) < 1e-12, (len(errors), max(errors))
    (folder / "verification.json").write_text(
        json.dumps(
            {
                "method": "integer replication within each site, ordinary scipy.stats.spearmanr",
                "coefficients_checked": len(errors),
                "maximum_absolute_error": max(errors),
            },
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("replay_dir", type=Path)
    verify(parser.parse_args().replay_dir)
