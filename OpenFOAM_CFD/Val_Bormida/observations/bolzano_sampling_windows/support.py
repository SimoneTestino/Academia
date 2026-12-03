"""Observation operator for historical BTEX measurements.

Consumes time means already collocated by the producer. No geographical
transport calculation, spatial interpolation or reconstruction from ranks.
"""

import argparse
import csv
from collections import Counter, defaultdict
from datetime import datetime, timedelta, timezone
from decimal import Decimal
from hashlib import sha256
import json
from math import fsum, isfinite, sqrt
from pathlib import Path
import sys
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "bolzano_thermal_column"))
from btex_table import DAY, LIMIT, load_table

CET = timezone(timedelta(hours=1))
UTC = timezone.utc
FACTORS = {"pptv": 1.0, "ppbv": 1000.0}
FIELDS = (
    "support_key",
    "observation_key",
    "start",
    "end",
    "species",
    "unit",
    "basis",
    "height_basis",
    "value",
)
BASIS = "ambient-volume-mixing-ratio"
HEIGHT = "matched-sampling-support"
CLOCKSTART = "Date/Time (sampling start)"
CLOCKEND = "Date/Time (sampling end)"


def strict_time(value):
    t = datetime.fromisoformat(value)
    if t.utcoffset() is None:
        raise ValueError(f"An explicit time-zone offset is required: {value}")
    return t.astimezone(UTC)


def token(*parts):
    return sha256(
        json.dumps(parts, ensure_ascii=True, separators=(",", ":")).encode()
    ).hexdigest()[:24]


def observations(archive):
    with ZipFile(archive) as z:
        rows, digest = load_table(z, "BTEX_SF6")
    output = []
    for row in rows:
        a = datetime.fromisoformat(row[CLOCKSTART]).replace(tzinfo=CET)
        b = datetime.fromisoformat(row[CLOCKEND]).replace(tzinfo=CET)
        assert a.date() == datetime.fromisoformat(DAY.rstrip("T")).date() and b > a
        assert (b - a).total_seconds() == 60 * int(
            row["Obs duration [min] (of sampling)"]
        )
        # Stable support includes actual published coordinates/ASL site elevation.
        # ASL is a site descriptor; sampler inlet AGL is not identified by the table.
        coords = tuple(
            format(Decimal(row[k]).normalize(), "f")
            for k in ("Longitude", "Latitude", "Elevation [m a.s.l.]")
        )
        support = token("BTEX PANGAEA.898757", row["Sample ID"], *coords)
        method = row[next(k for k in row if k.startswith("Method comm"))]
        key = token(support, a.isoformat(), b.isoformat(), method)
        raw = row["SF6 [pptv]"].strip()
        value = (
            float(raw) if raw else None
        )  # this table specifically documents blank = below limit
        assert value is None or value >= LIMIT
        output.append(
            dict(
                support_key=support,
                observation_key=key,
                phase="morning" if a.hour < 12 else "afternoon",
                start=a.astimezone(UTC),
                end=b.astimezone(UTC),
                method=method,
                observed=value,
            )
        )
    if len({r["observation_key"] for r in output}) != len(output):
        raise ValueError("Duplicate observation")
    return output, digest


def interval_average(sample, rows):
    """Only integrate exact time bins; clipped means need unresolved intrabin information."""
    if not rows:
        return None, "prediction_absent"
    for r in rows:
        if r["support_key"] != sample["support_key"]:
            return None, "spatial_support_mismatch"
        if r["species"] != "SF6" or r["basis"] != BASIS or r["unit"] not in FACTORS:
            return None, "incompatible_quantity"
        if r["height_basis"] != HEIGHT:
            return None, "vertical_support_unverified"
    bins = []
    for r in rows:
        a, b = strict_time(r["start"]), strict_time(r["end"])
        if b <= a:
            raise ValueError("Nonpositive bin")
        if b <= sample["start"] or a >= sample["end"]:
            continue
        if a < sample["start"] or b > sample["end"]:
            return None, "bin_straddles_window_edge"
        raw = r["value"]
        if raw is None or str(raw).strip() == "":
            return None, "missing_model_value"
        v = float(raw) * FACTORS[r["unit"]]
        if not isfinite(v) or v < 0:
            return None, "invalid_model_value"
        bins.append((a, b, v))
    if not bins:
        return None, "no_temporal_overlap"
    cursor = sample["start"]
    integral = []
    for a, b, v in sorted(bins):
        if a < cursor:
            return None, "overlapping_bins"
        if a > cursor:
            return None, "time_gap"
        integral.append((b - a).total_seconds() * v)
        cursor = b
    if cursor != sample["end"]:
        return None, "time_gap"
    return fsum(integral) / (sample["end"] - sample["start"]).total_seconds(), "matched"


def score(samples, input_rows):
    by_key = defaultdict(list)
    valid_keys = {s["observation_key"] for s in samples}
    for r in input_rows:
        if r["observation_key"] not in valid_keys:
            raise ValueError("Unknown observation key")
        by_key[r["observation_key"]].append(r)
    output = {}
    for phase in ("morning", "afternoon"):
        windows = [s for s in samples if s["phase"] == phase]
        if not windows:
            continue
        status = Counter()
        residuals = []
        censored_with_value = 0
        censored_below_limit = 0
        for s in windows:
            v, reason = interval_average(s, by_key[s["observation_key"]])
            status[reason] += 1
            if reason != "matched":
                continue
            if s["observed"] is None:
                censored_with_value += 1
                censored_below_limit += int(v < LIMIT)
            else:
                residuals.append(v - s["observed"])
        n = len(residuals)
        output[phase] = dict(
            windows=len(windows),
            distinct_supports=len({r["support_key"] for r in windows}),
            methods=dict(Counter(r["method"] for r in windows)),
            under_limit=sum(s["observed"] is None for s in windows),
            min_duration_min=min(
                (s["end"] - s["start"]).total_seconds() / 60 for s in windows
            ),
            max_duration_min=max(
                (s["end"] - s["start"]).total_seconds() / 60 for s in windows
            ),
            predicted_windows=status["matched"],
            statuses=dict(status),
            numeric_residuals=n,
            bias_pptv=fsum(residuals) / n if n else None,
            mae_pptv=fsum(map(abs, residuals)) / n if n else None,
            rmse_pptv=sqrt(fsum(v * v for v in residuals) / n) if n else None,
            censored_with_prediction=censored_with_value,
            censored_predicted_below_30_pptv=censored_below_limit,
        )
    return output


def persistence(samples):
    """Constant check value from a unique prior, quantified sample, not a physical field."""
    rows = []
    for s in samples:
        history = [
            x
            for x in samples
            if x["phase"] == s["phase"]
            and x["support_key"] == s["support_key"]
            and x["end"] <= s["start"]
        ]
        if not history:
            continue
        last = max(x["end"] for x in history)
        candidates = [x for x in history if x["end"] == last]
        if len(candidates) != 1 or candidates[0]["observed"] is None:
            continue
        v = candidates[0]["observed"]
        # Unequal contiguous bins exercise exact duration-weighted integration.
        cut = s["start"] + (s["end"] - s["start"]) / 3
        for a, b, unit in [(s["start"], cut, "ppbv"), (cut, s["end"], "pptv")]:
            rows.append(
                dict(
                    support_key=s["support_key"],
                    observation_key=s["observation_key"],
                    start=a.isoformat(),
                    end=b.isoformat(),
                    species="SF6",
                    unit=unit,
                    basis=BASIS,
                    height_basis=HEIGHT,
                    value=v / FACTORS[unit],
                )
            )
    return rows


def write_json(path, obj):
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument(
        "--predictions", type=Path, help="Pre-collocated interval means CSV; see README"
    )
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--window-keys",
        type=Path,
        help="Write local join keys and sampling intervals",
    )
    args = parser.parse_args()
    samples, digest = observations(args.archive)
    if args.window_keys:
        with args.window_keys.open("w") as f:
            writer = csv.DictWriter(
                f,
                fieldnames=(
                    "support_key",
                    "observation_key",
                    "phase",
                    "method",
                    "start",
                    "end",
                ),
            )
            writer.writeheader()
            for s in samples:
                writer.writerow({k: s[k] for k in writer.fieldnames})
    if args.predictions:
        with args.predictions.open() as f:
            reader = csv.DictReader(f)
            if set(reader.fieldnames or []) != set(FIELDS):
                raise ValueError("Unexpected columns")
            incoming = list(reader)
    else:
        incoming = []
    write_json(
        args.output,
        dict(
            observation_doi="10.1594/PANGAEA.898757",
            table_sha256=digest,
            prediction_sha256=sha256(args.predictions.read_bytes()).hexdigest()
            if args.predictions
            else None,
            comparison=score(samples, incoming),
            persistence_control=score(samples, persistence(samples)),
        ),
    )


if __name__ == "__main__":
    main()
