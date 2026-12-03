"""Compare two meteorological columns and strictly prior tracer observations."""

import argparse
from datetime import datetime
import json
from pathlib import Path
import re
import subprocess
from zipfile import ZipFile

import numpy as np

from btex_table import DAY, LIMIT, load_table

HEIGHTS = np.arange(250, 1251, 50)
# The last complete profile before the first in-campaign retrieval initialises each column.
PHASES = {
    "morning": ("06:50", "07:00", "08:00"),
    "afternoon": ("12:40", "12:50", "14:10"),
}
PRIMARY_K = 1.0
CONFIGS = ((100, 10, PRIMARY_K), (200, 5, PRIMARY_K), (100, 10, 0.1), (100, 10, 10.0))


def temperatures(rows, phase):
    initial, first, final = (datetime.fromisoformat(DAY + s) for s in PHASES[phase])
    assert (first - initial).total_seconds() == 600
    times, values = [], []
    for row in rows:
        date = datetime.fromisoformat(row["Date/Time (UTC+1)"])
        if initial <= date <= final:
            times.append(int((date - initial).total_seconds()))
            values.append([float(row[f"TTT [°C] (at {h} m a.s.l.)"]) for h in HEIGHTS])
    assert times == list(range(0, int((final - initial).total_seconds()) + 1, 600))
    assert np.isfinite(values).all()
    return np.array(times), np.array(values)


def dictionary(path, body, field=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    klass = "volScalarField" if field else "dictionary"
    path.write_text(
        "FoamFile { version 2.0; format ascii; class "
        + klass
        + "; object "
        + path.name
        + "; }\n"
        + body
        + "\n"
    )


def case_files(
    case, times, initial_C, bottom_C, top_C, cells, dt, diffusivity, exact_initial=None
):
    edges = np.linspace(HEIGHTS[0], HEIGHTS[-1], cells + 1)
    centres = (edges[:-1] + edges[1:]) / 2
    initial_K = (
        np.interp(centres, HEIGHTS, initial_C)
        if exact_initial is None
        else exact_initial(centres)
    ) + 273.15
    dictionary(
        case / "system/blockMeshDict",
        """
scale 1;
vertices ((0 0 0)(20 0 0)(20 20 0)(0 20 0)(0 0 1000)(20 0 1000)(20 20 1000)(0 20 1000));
blocks (hex (0 1 2 3 4 5 6 7) (1 1 %d) simpleGrading (1 1 1));
edges ();
boundary (
    bottom { type patch; faces ((0 3 2 1)); }
    top { type patch; faces ((4 5 6 7)); }
    sides { type symmetry; faces ((0 1 5 4)(1 2 6 5)(2 3 7 6)(3 0 4 7)); }
);
"""
        % cells,
    )
    dictionary(
        case / "system/fvSchemes",
        """ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; } divSchemes { default none; }
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; } snGradSchemes { default orthogonal; }""",
    )
    dictionary(
        case / "system/fvSolution",
        """solvers { T { solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; } }
SIMPLE { nNonOrthogonalCorrectors 0; }""",
    )
    dictionary(
        case / "system/controlDict",
        f"""application laplacianFoam; startFrom startTime; startTime 0;
stopAt endTime; endTime {times[-1]}; deltaT {dt}; writeControl timeStep; writeInterval {600 // dt};
writeFormat ascii; writePrecision 12; writeCompression off; runTimeModifiable false;""",
    )
    dictionary(case / "constant/transportProperties", f"DT {diffusivity};")

    def boundary(name, observed):
        pairs = " ".join(f"({t} {x + 273.15:.8f})" for t, x in zip(times, observed))
        return f"{name} {{ type uniformFixedValue; uniformValue table ({pairs}); value uniform {observed[0] + 273.15:.8f}; }}"

    dictionary(
        case / "0/T",
        "dimensions [0 0 0 1 0 0 0];\ninternalField nonuniform List<scalar> "
        + str(cells)
        + " (\n"
        + "\n".join(f"{v:.11f}" for v in initial_K)
        + "\n);\nboundaryField {\n"
        + boundary("bottom", bottom_C)
        + "\n"
        + boundary("top", top_C)
        + "\nsides {type symmetry;}\n}",
        True,
    )
    return centres


def field(case, time, n):
    text = (case / str(time) / "T").read_text()
    match = re.search(
        r"internalField\s+nonuniform\s+List<scalar>\s+(\d+)\s*\(([^)]*)\)", text
    )
    if not match or int(match[1]) != n:
        raise ValueError("Missing expected native thermal field")
    values = np.fromstring(match[2], sep=" ") - 273.15
    assert len(values) == n and np.isfinite(values).all()
    return values


def run(case, times, first, low, high, n, dt, k, exact_initial=None):
    centres = case_files(case, times, first, low, high, n, dt, k, exact_initial)
    for name in ("blockMesh", "checkMesh", "laplacianFoam"):
        with (case / ("log." + name)).open("w") as log:
            subprocess.run(
                [name, "-case", str(case)],
                check=True,
                stdout=log,
                stderr=subprocess.STDOUT,
            )
    assert "Mesh OK" in (case / "log.checkMesh").read_text()
    native = np.array([field(case, int(t), n) for t in times[1:]])
    return (
        np.array([np.interp(HEIGHTS[1:-1], centres, v) for v in native]),
        centres,
        native,
    )


def scores(pred, obs):
    delta = pred - obs
    return {
        "pairs": delta.size,
        "bias_C": float(delta.mean()),
        "mae_C": float(np.abs(delta).mean()),
        "rmse_C": float(np.sqrt(np.mean(delta**2))),
    }


def compare(cases, summary, temp):
    for phase in PHASES:
        times, observed = temperatures(temp, phase)
        interior = observed[1:, 1:-1]
        persistence = np.broadcast_to(observed[0, 1:-1], interior.shape)
        curves = {}
        for n, dt, k in CONFIGS:
            label = f"{n}cells_{dt}s_K{k}"
            pred, _, _ = run(
                cases / phase / label,
                times,
                observed[0],
                observed[:, 0],
                observed[:, -1],
                n,
                dt,
                k,
            )
            curves[label] = pred
        primary, fine = list(curves.values())[:2]
        base = scores(persistence, interior)
        metrics = {name: scores(pred, interior) for name, pred in curves.items()}
        summary[phase] = {
            "profile_times_CET": PHASES[phase],
            "levels_m_ASL": [300, 1200, 50],
            "profile_count": len(times) - 1,
            "persistence": base,
            "configs": metrics,
            "primary_rmse_skill_against_persistence": 1
            - scores(primary, interior)["rmse_C"] / base["rmse_C"],
            "primary_first_250m_5_interior_levels": scores(
                primary[:, :5], interior[:, :5]
            ),
            "coarse_fine": scores(primary, fine),
            "max_abs_coarse_fine_C": float(np.max(np.abs(primary - fine))),
        }
        np.savez_compressed(
            cases / phase / "held_out.npz",
            elapsed_s=times[1:],
            heights_m_ASL=HEIGHTS[1:-1],
            forecast_C=primary,
            observed_C=interior,
            persistence_C=persistence,
        )


def analytic(cases):
    # Independent exact initial condition at every native cell centre; Dirichlet eigenmode.
    t = np.arange(0, 3601, 600)
    reference = np.sin(np.pi * (HEIGHTS - 250) / 1000)
    errors = {}
    for n, dt in ((100, 10), (200, 5)):
        _, z, native = run(
            cases / f"analytic_{n}",
            t,
            reference,
            np.zeros(len(t)),
            np.zeros(len(t)),
            n,
            dt,
            1,
            exact_initial=lambda z: np.sin(np.pi * (z - 250) / 1000),
        )
        exact = np.exp(-(np.pi**2) * t[1:, None] / 1000**2) * np.sin(
            np.pi * (z[None, :] - 250) / 1000
        )
        errors[str(n)] = float(np.max(np.abs(exact - native)))
    return errors


def temporal_tracer(rows, similar_support=False, exclude_conflicts=False):
    # Blind baseline: most recent previously *completed* sample at the same anonymised sampling identifier.
    # This scores temporal repeatability. It needs no release coordinates, wind or dosage.
    def interval(raw):
        return (0.0, LIMIT) if raw == "" else (float(raw), float(raw))

    result = {}
    for label, noon in [("morning", False), ("afternoon", True)]:
        records = []
        for r in rows:
            a = datetime.fromisoformat(r["Date/Time (sampling start)"])
            if (a.hour >= 12) != noon:
                continue
            b = datetime.fromisoformat(r["Date/Time (sampling end)"])
            method = r[next(k for k in r if k.startswith("Method comm"))]
            if exclude_conflicts and (
                r["Sample ID"],
                r["Date/Time (sampling start)"],
            ) in {("ASP14", DAY + t) for t in ("13:30", "14:30", "15:30")}:
                continue
            records.append((r["Sample ID"], a, b, method, interval(r["SF6 [pptv]"])))
        bounds = []
        squared = []
        det = []
        gaps = []
        for site, start, end, method, y in records:
            past = [
                (b, v)
                for sid, a, b, m, v in records
                if sid == site
                and b <= start
                and (not similar_support or (m == method and b - a == end - start))
            ]
            if not past:
                continue
            last = max(b for b, _ in past)
            candidates = [v for b, v in past if b == last]
            if len(candidates) != 1:
                continue
            x = candidates[0]
            gaps.append((start - last).total_seconds() / 60)
            lo = max(0.0, x[0] - y[1], y[0] - x[1])
            hi = max(abs(x[0] - y[1]), abs(x[1] - y[0]))
            bounds.append((lo, hi))
            if x[0] == x[1] and y[0] == y[1]:
                squared.append((x[0] - y[0]) ** 2)
            det.append((x[0] == x[1], y[0] == y[1]))
        b = np.array(bounds)
        d = np.array(det)
        result[label] = {
            "windows": len(records),
            "censored_windows": sum(y[0] != y[1] for *_, y in records),
            "pairs_with_unambiguous_preceding_sample": len(b),
            "gap_min_range": [min(gaps), max(gaps)] if gaps else [],
            "mean_abs_difference_bounds_pptv": b.mean(axis=0).tolist()
            if len(b)
            else [],
            "both_quantified_pairs": len(squared),
            "both_quantified_rmse_pptv": float(np.sqrt(np.mean(squared)))
            if squared
            else None,
            "detection_confusion_rows_actual_cols_previous_no_yes": [
                [int(np.sum((d[:, 1] == i) & (d[:, 0] == j))) for j in (False, True)]
                for i in (False, True)
            ]
            if len(d)
            else None,
        }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("runs", type=Path)
    args = parser.parse_args()
    cases = args.runs.resolve()
    cases.mkdir(parents=True, exist_ok=True)
    with ZipFile(args.archive) as z:
        temp, th = load_table(z, "BTEX_TempProfiler")
        tracer, ch = load_table(z, "BTEX_SF6")
    summary = {
        "OpenFOAM": "OpenCFD v2512 laplacianFoam",
        "axes": "vertical levels of the airport radiometer in metres above mean sea level",
        "thermal_data_doi": "10.1594/PANGAEA.898759",
        "tracer_data_doi": "10.1594/PANGAEA.898757",
        "thermal_tab_sha256": th,
        "tracer_tab_sha256": ch,
        "thermal_spec": "source-free 1D constant-diffusivity heat equation; observed boundary histories; no tuning. Campaign observations are supplied separately by PANGAEA under CC BY-NC 4.0.",
        "thermal": {},
        "prior_observation_tracer_baseline": temporal_tracer(tracer),
        "same_method_and_duration_tracer": temporal_tracer(
            tracer, similar_support=True
        ),
        "excluding_three_discordant_tabular_values_tracer": temporal_tracer(
            tracer, exclude_conflicts=True
        ),
    }
    compare(cases, summary["thermal"], temp)
    summary["independent_sine_decay_max_abs_error_C"] = analytic(cases)
    (cases / "comparison.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n"
    )
    print(json.dumps(summary, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
