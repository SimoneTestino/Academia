"""Cross-sectional tracer centroids along the continuous jet from final native cell values."""

import argparse
from pathlib import Path
import json
import sys
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
LAB = HERE.parents[2]
sys.path.insert(0, str(LAB / "Thermal"))
for typography in (
    LAB / "Publications",
    LAB / "Climatology/Monthly_Regimes/Refinement",
):
    if (typography / "plot_typography.py").is_file():
        sys.path.insert(0, str(typography))
        break
from volume import field
from plot_typography import apply


def profiles(runs):
    check = json.loads((HERE / "assets/stability.json").read_bytes())
    rows = []
    for case in check["cases"]:
        folder = runs / case["id"]
        coords = field(folder / "0/C", check["native_cells"], 3)
        tracer = field(folder / "120/marker", check["native_cells"], 1)
        ix = np.rint(coords[:, 0] / 0.3 - 0.5).astype(int)
        mass = np.bincount(ix, weights=tracer)
        moment = np.bincount(ix, weights=tracer * coords[:, 2])
        x = (np.arange(len(mass)) + 0.5) * 0.3 - 5.1
        plane = np.isclose(abs(x - 5.4), 0.15)
        centroid = moment[plane].sum() / mass[plane].sum()
        assert (
            abs(centroid - case["samples"][-1]["marker_centroid_z_m_at_x10p5"]) < 1e-10
        )
        inside = (x > 0.3) & (x < 11.6) & (mass > 0)
        rows.append(
            (int(case["id"][1:]), x[inside], moment[inside] / mass[inside], centroid)
        )
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", type=Path, default=HERE / "runs")
    parser.add_argument("--output", type=Path, default=HERE / "assets")
    args = parser.parse_args()
    args.output.mkdir(exist_ok=True, parents=True)
    apply()
    matplotlib.rcParams["svg.hashsalt"] = "continuous-jet-tracer-centroid"
    rows = profiles(args.runs)
    for lang in ("it", "en"):
        it = lang == "it"
        fig, ax = plt.subplots(figsize=(6, 3.8))
        fig.subplots_adjust(left=0.14, right=0.98, top=0.95, bottom=0.2)
        ax.spines[["right", "top"]].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color("#877b6b")
        ax.set(
            xlim=(0, 12), ylim=(0, 8), xticks=[0, 3, 6, 9, 12], yticks=[0, 2, 4, 6, 8]
        )
        ax.grid(axis="y", color="#a4937d", linewidth=0.4, alpha=0.5)
        ax.set_xlabel(
            "Distanza sottovento dalla bocca (m)"
            if it
            else "Downwind distance from the outlet (m)"
        )
        ax.set_ylabel("Quota sul pavimento (m)" if it else "Height above the floor (m)")
        ax.axvline(5.4, color="#75685b", lw=0.8, ls=(0, (2, 4)))
        for (temp, x, z, zref), colour, style in zip(
            rows, ("#30261f", "#845d40", "#a5683f"), ("-", "--", ":")
        ):
            label = f"{temp - 273.15:.2f} °C"
            (line,) = ax.plot(
                x,
                z,
                color=colour,
                lw=2,
                ls=style,
                label=label.replace(".", ",") if it else label,
            )
            ax.plot(5.4, zref, "o", ms=4, color=line.get_color())
        ax.legend(
            loc="upper left",
            title="Aria ambiente" if it else "Ambient air",
            frameon=False,
            ncol=1,
            fontsize=9,
            title_fontsize=10,
        )
        svg = args.output / f"height-{lang}.svg"
        fig.savefig(svg, transparent=True, metadata={"Date": None})
        # Matplotlib ends path-command lines with spaces. SVG accepts the newline as a separator.
        svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
        plt.close(fig)


if __name__ == "__main__":
    main()
