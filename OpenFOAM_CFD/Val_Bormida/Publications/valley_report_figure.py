"""Build the bilingual Ferrania tracer-column plate used in the technical report."""

import argparse
import json
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, LogNorm
import numpy as np

from plot_typography import apply


def ground(case_root, mesh_input):
    if mesh_input is not None:
        with np.load(mesh_input) as data:
            return data["ground_m"]
    centre_file = case_root / "runs/5-ferrania-thermal/0/C"
    if centre_file.is_file():
        with np.load(centre_file.resolve().parents[1] / "mesh_input.npz") as data:
            return data["ground_m"]

    # The published compact dataset has no native 3-D fields. Reuse the
    # wind mesh builder on the archived DEM with the actual December filter.
    project = case_root.parents[1]
    audit = (
        project
        / "Climatology/Monthly_Regimes/Neutral_Wind/Station_Check/Low_Wind_Audit/data"
    )
    native = json.loads((audit / "december-native-streamlines.json").read_bytes())
    checks = json.loads((audit / "december-native-comparison.json").read_bytes())
    sys.path.insert(0, str(project / "scripts"))
    from solve import heights

    z, receipt = heights(60, False, terrain_sigma_m=native["terrain_filter_sigma_m"])
    if any(
        row["mazzucca_diagnostics"]["terrain_sha256"] != receipt["sha256"]
        for row in checks["rows"]
    ):
        raise ValueError("Elevation raster differs from the native December input")
    return z


def render(case_root, output_dir, mesh_input=None):
    results = case_root / "results"
    if not results.is_dir():
        results = case_root / "data"
    z = ground(case_root, mesh_input)
    if z.shape != (61, 61) or not np.isfinite(z).all():
        raise ValueError("Expected a complete 61 by 61 ground vertex grid")
    output_dir.mkdir(parents=True, exist_ok=True)
    apply()
    plt.rcParams.update({"pdf.fonttype": 42, "font.size": 9, "axes.linewidth": 0.55})
    ramp = LinearSegmentedColormap.from_list(
        "tracer", ["#422e69", "#21559b", "#2c94ae", "#eac14e", "#d26628", "#862031"]
    )
    paper = "#fff8e7"
    for lang in ("it", "en"):
        fig = plt.figure(figsize=(6.15, 3.15), facecolor=paper)
        for k, (day, hour) in enumerate([(5, "08"), (8, "11")]):
            qa = json.loads((results / f"{day}-ferrania-thermal.json").read_text())
            col = np.array(qa["columns"]).reshape(60, 60)
            ax = fig.add_axes([0.09 + 0.395 * k, 0.22, 0.35, 0.685])
            ax.set_facecolor(paper)
            ax.contour(
                np.arange(61) / 2,
                np.arange(61) / 2,
                z,
                levels=np.arange(200, 1401, 200),
                colors=["#b6a58f"],
                linewidths=0.34,
            )
            im = ax.imshow(
                np.ma.masked_less(col, 1e-8),
                extent=(0, 30, 0, 30),
                interpolation="nearest",
                origin="lower",
                norm=LogNorm(vmin=1e-8, vmax=1e-3),
                cmap=ramp,
                aspect="equal",
            )
            x, y = (np.array(qa["source_xy_m"]) - qa["bounds_m"][:2]) / 1000
            ax.plot(x, y, marker="o", mec="#261d16", mfc="#fff8e7", ms=4.2, mew=0.85)
            ax.set_xticks([0, 10, 20, 30])
            ax.set_yticks([0, 10, 20, 30])
            ax.tick_params(length=2.2, pad=2)
            ax.set_title(
                (f"{day} dicembre" if lang == "it" else f"{day} December")
                + f", {hour}:00 UTC",
                fontsize=10,
            )
            ax.set_xlabel("Est (km)" if lang == "it" else "Easting (km)", labelpad=1.5)
            if k == 0:
                ax.set_ylabel(
                    "Nord (km)" if lang == "it" else "Northing (km)", labelpad=1.5
                )
            else:
                ax.set_yticklabels([])
        cb = fig.colorbar(
            im,
            cax=fig.add_axes([0.856, 0.245, 0.016, 0.63]),
            ticks=10.0 ** np.arange(-8, -2),
        )
        cb.ax.tick_params(length=2, pad=2, labelsize=8)
        cb.ax.set_title(r"$\mathrm{s\,m^{-2}}$", fontsize=8)
        fig.savefig(output_dir / f"valley-columns-{lang}.pdf", facecolor=paper)
        plt.close(fig)


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    case_roots = (
        here.parent / "transport/december_valley",
        here.parent / "Transport/December_Valley",
    )
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--case-root",
        type=Path,
        default=next((p for p in case_roots if p.is_dir()), case_roots[0]),
        help="December_Valley package or its native case root",
    )
    parser.add_argument("--output-dir", type=Path, default=here / "figures/report")
    parser.add_argument(
        "--terrain-mesh", type=Path, help="Optional native mesh_input.npz with ground_m"
    )
    args = parser.parse_args()
    render(args.case_root.resolve(), args.output_dir, args.terrain_mesh)
