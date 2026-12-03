"""Audit the local field inventory and test support matching against published windows."""

import argparse
from collections import Counter
import csv
from datetime import timedelta
from hashlib import sha256
import json
from pathlib import Path
import tarfile
from zipfile import ZipFile

from support import (
    BASIS,
    HEIGHT,
    observations,
    persistence,
    score,
    interval_average,
    strict_time,
    write_json,
)


def audit_archives(folder):
    inventory = {}
    for name in ("series.zip", "original.zip"):
        path = folder / name
        with ZipFile(path) as z:
            files = [n for n in z.namelist() if not n.endswith("/")]
            nested = []
            for n in files:
                if n.endswith(".tar.gz"):
                    with (
                        z.open(n) as stream,
                        tarfile.open(fileobj=stream, mode="r|gz") as t,
                    ):
                        nested.extend(m.name for m in t if m.isfile())
        inventory[name] = dict(
            sha256=sha256(path.read_bytes()).hexdigest(),
            members=files,
            contained_archives=nested,
        )
    return inventory


def verify(folder, native, paired_file):
    prior = json.loads((native / "comparison.json").read_text())[
        "prior_observation_tracer_baseline"
    ]
    supports, checksum = observations(folder / "series.zip")
    base = persistence(supports)
    paired = score(supports, base)
    for k in paired:
        assert paired[k]["numeric_residuals"] == prior[k]["both_quantified_pairs"]
        assert (
            abs(paired[k]["rmse_pptv"] - prior[k]["both_quantified_rmse_pptv"]) < 1.0e-9
        )
    # Audit the existing native cases, all solved fields and diagnostic gradients.
    cases = []
    for log in sorted(native.rglob("log.laplacianFoam")):
        case = log.parent
        sets = {}
        for d in case.iterdir():
            if d.is_dir() and d.name.isdecimal():
                for f in d.iterdir():
                    if f.is_file():
                        sets.setdefault(f.name, set()).add(d.name)
        assert set(sets) == {"T", "gradTx", "gradTy", "gradTz", "DT", "flux"}
        cases.append(
            dict(
                case=str(case.relative_to(native)),
                fields=sorted(sets),
                temperature_times=len(sets["T"]),
                log_sha256=sha256(log.read_bytes()).hexdigest(),
            )
        )
    assert len(cases) == 10
    with paired_file.open() as f:
        reader = csv.DictReader(f)
        projection_columns = reader.fieldnames
        counts = Counter(r["phase"] for r in reader)
    assert (
        "observed_pptv" in projection_columns and "score_per_m2" in projection_columns
    )
    # Numerical control on a genuine measured window and support. Values below
    # come from two real, quantified observations at the same archived support.
    s = next(
        s
        for s in supports
        if sum(
            x["support_key"] == s["support_key"] and x["observed"] is not None
            for x in supports
        )
        >= 2
    )
    a, b = s["start"], s["end"]
    mid = a + (b - a) / 3
    vals = [
        r["observed"]
        for r in supports
        if r["support_key"] == s["support_key"] and r["observed"] is not None
    ][:2]

    def row(left, right, val, unit):
        return dict(
            support_key=s["support_key"],
            observation_key=s["observation_key"],
            species="SF6",
            basis=BASIS,
            height_basis=HEIGHT,
            start=left.isoformat(),
            end=right.isoformat(),
            value=val,
            unit=unit,
        )

    bins = [row(a, mid, vals[0] / 1000, "ppbv"), row(mid, b, vals[1], "pptv")]
    expected = (
        (mid - a).total_seconds() * vals[0] + (b - mid).total_seconds() * vals[1]
    ) / (b - a).total_seconds()
    value, status = interval_average(s, list(reversed(bins)))
    assert status == "matched" and abs(value - expected) < 1e-8
    for changes, reason in [
        ({"value": ""}, "missing_model_value"),
        ({"value": "nan"}, "invalid_model_value"),
        ({"unit": "m^-2"}, "incompatible_quantity"),
        ({"unit": "µg/m³"}, "incompatible_quantity"),
        ({"species": "other"}, "incompatible_quantity"),
        ({"basis": "source-increment"}, "incompatible_quantity"),
        ({"support_key": "wrong"}, "spatial_support_mismatch"),
        ({"height_basis": "ASL only"}, "vertical_support_unverified"),
        (
            {"start": (a - timedelta(seconds=1)).isoformat()},
            "bin_straddles_window_edge",
        ),
        ({"end": (mid + timedelta(seconds=1)).isoformat()}, "overlapping_bins"),
        ({"end": (mid - timedelta(seconds=1)).isoformat()}, "time_gap"),
    ]:
        assert interval_average(s, [dict(bins[0], **changes), bins[1]]) == (
            None,
            reason,
        )
    assert interval_average(s, []) == (None, "prediction_absent")
    for item in (a.replace(tzinfo=None).isoformat(),):
        try:
            strict_time(item)
        except ValueError:
            pass
        else:
            raise AssertionError("Naive time accepted")
    censored = next(r for r in supports if r["observed"] is None)
    # This observation expressed only as an upper limit never generates a numeric residual.
    with_censor = [
        dict(
            bins[0],
            support_key=censored["support_key"],
            observation_key=censored["observation_key"],
            start=censored["start"].isoformat(),
            end=censored["end"].isoformat(),
        )
    ]
    scores = score([censored], with_censor)[censored["phase"]]
    assert (
        scores["numeric_residuals"] == 0
        and scores["censored_with_prediction"] == 1
        and scores["bias_pptv"] is None
    )
    return dict(
        observation_table_sha256=checksum,
        observation_archives=audit_archives(folder),
        native_cases=cases,
        existing_horizontal_replay=dict(
            columns=projection_columns,
            rows_by_campaign=dict(counts),
            sha256=sha256(paired_file.read_bytes()).hexdigest(),
        ),
        sensor_support="Horizontal position and catalogued site elevation included in the key. Observation inlet height AGL is not separately listed in the tracer table.",
        numerical_tests=dict(
            weighted_intervals_and_unit_conversion_passed=True,
            incompatible_and_missing_guards_passed=13,
            exact_censoring_exclusion=True,
            replicated_prior_quantified_rmse_pptv={
                k: v["rmse_pptv"] for k, v in paired.items()
            },
        ),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive_directory", type=Path)
    cli.add_argument("thermal_cases", type=Path)
    cli.add_argument("replay_pairs", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    write_json(
        args.output,
        verify(args.archive_directory, args.thermal_cases, args.replay_pairs),
    )
