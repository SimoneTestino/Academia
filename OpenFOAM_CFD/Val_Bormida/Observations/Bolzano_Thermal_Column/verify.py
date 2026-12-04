"""Independent finite-volume assembly for the primary atmospheric case."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import numpy as np
from scipy.linalg import solve_banded
from zipfile import ZipFile
from btex_table import load_table
from campaign import HEIGHTS, field, temperatures


def independent(times, profiles, cells, dt, k):
    dz = 1000 / cells
    r = k * dt / dz**2
    centres = (np.arange(cells) + 0.5) * dz + 250
    state = np.interp(centres, HEIGHTS, profiles[0])
    band = np.zeros((3, cells))
    band[0, 1:] = -r
    band[2, :-1] = -r
    band[1, :] = 1 + 2 * r
    band[1, [0, -1]] = 1 + 3 * r
    result = []
    for t in range(dt, int(times[-1]) + 1, dt):
        rhs = state.copy()
        rhs[0] += 2 * r * np.interp(t, times, profiles[:, 0])
        rhs[-1] += 2 * r * np.interp(t, times, profiles[:, -1])
        state = solve_banded((1, 1), band, rhs)
        if t % 600 == 0:
            result.append(state.copy())
    return np.array(result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("runs", type=Path)
    args = parser.parse_args()
    with ZipFile(args.archive) as z:
        temp, stamp = load_table(z, "BTEX_TempProfiler")
    summary = json.loads((args.runs / "comparison.json").read_text())
    assert summary["thermal_tab_sha256"] == stamp
    result = {
        "primary_native_vs_independently_assembled_backward_euler_C": {},
        "native_cases": {},
    }
    for phase in ("morning", "afternoon"):
        times, obs = temperatures(temp, phase)
        case = args.runs / phase / "100cells_10s_K1.0"
        native = np.array([field(case, int(t), 100) for t in times[1:]])
        independent_result = independent(times, obs, 100, 10, 1)
        error = float(abs(native - independent_result).max())
        assert error < 1e-6
        result["primary_native_vs_independently_assembled_backward_euler_C"][phase] = (
            error
        )
    for log in sorted(args.runs.rglob("log.laplacianFoam")):
        text = log.read_text()
        assert "FOAM FATAL" not in text and re.search(r"\bEnd\s*$", text)
        steps = [int(t) for t in re.findall(r"^Time = (\d+)$", text, re.M)]
        residuals = [float(r) for r in re.findall(r"Final residual = ([^,]+),", text)]
        assert len(steps) == len(residuals) > 0
        result["native_cases"][str(log.parent.relative_to(args.runs))] = {
            "steps": len(steps),
            "physical_seconds": steps[-1],
            "largest_final_linear_residual": max(residuals),
        }
    assert len(result["native_cases"]) == 10
    for sh in summary["independent_sine_decay_max_abs_error_C"].values():
        assert sh < 5e-6
    note = summary["prior_observation_tracer_baseline"]
    assert [note[p]["windows"] for p in ("morning", "afternoon")] == [28, 51]
    assert [note[p]["censored_windows"] for p in ("morning", "afternoon")] == [14, 0]
    assert [
        note[p]["pairs_with_unambiguous_preceding_sample"]
        for p in ("morning", "afternoon")
    ] == [14, 36]
    result["input_archive_sha256"] = sha256(args.archive.read_bytes()).hexdigest()
    result["comparison_sha256"] = sha256(
        (args.runs / "comparison.json").read_bytes()
    ).hexdigest()
    (args.runs / "verification.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    print(result["primary_native_vs_independently_assembled_backward_euler_C"])


if __name__ == "__main__":
    main()
