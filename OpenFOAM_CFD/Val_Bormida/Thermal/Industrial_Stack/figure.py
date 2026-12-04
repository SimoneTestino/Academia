"""Plot native near-axis temperatures and vertical speeds against industrial-scale height."""

import argparse
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "Publications"))
from plot_typography import apply
from evaluate import field, solutions
from case import HEIGHT


def render(cases, output):
    apply()
    plt.rcParams.update(
        {
            "font.size": 12,
            "mathtext.fontset": "cm",
            "axes.formatter.use_mathtext": True,
            "axes.unicode_minus": False,
            "svg.fonttype": "path",
            "svg.hashsalt": "bormida-industrial-source",
            "text.color": "#392c23",
            "axes.labelcolor": "#392c23",
            "xtick.color": "#392c23",
            "ytick.color": "#392c23",
        }
    )
    output.mkdir(parents=True, exist_ok=True)
    for it in (True, False):
        tr = lambda a, b: a if it else b
        fig, axes = plt.subplots(1, 2, sharey=True, figsize=(7.1, 4.0))
        fig.subplots_adjust(left=0.12, right=0.98, bottom=0.18, top=0.81, wspace=0.10)
        legends = []
        for path, colour, style, label in zip(
            cases,
            ["#a86b40", "#235b7a", "#6e6257"],
            ["--", "-", ":"],
            [
                tr("Caldo, maglia base", "Hot, base mesh"),
                tr("Caldo, maglia fine", "Hot, finer mesh"),
                tr("Isotermo, maglia fine", "Isothermal, finer mesh"),
            ],
        ):
            t = solutions(path)[-1]
            _, z, temp, u = field(path, t.name)
            selected = (z >= HEIGHT) & (z <= HEIGHT + 47)
            for ax, g in zip(axes, (temp, u)):
                (line,) = ax.plot(
                    g[selected, 0],
                    z[selected],
                    style,
                    color=colour,
                    lw=1.8,
                    label=label,
                )
            legends.append(line)
        for ax, xlabel in zip(
            axes,
            [
                tr("Temperatura", "Temperature") + r" ($^\circ$C)",
                tr("Velocità verticale", "Vertical speed") + r" (m/s)",
            ],
        ):
            ax.set_xlabel(xlabel)
            ax.set_ylim(59, 106)
            ax.axhline(HEIGHT, color="#9c8b7b", lw=0.8)
            ax.spines[["top", "right"]].set_visible(False)
            ax.grid(True, alpha=0.16, color="#806957")
        axes[0].set_ylabel(tr("Quota sul suolo", "Height above ground") + " (m)")
        fig.legend(
            handles=legends, loc="upper center", ncols=3, fontsize=10, frameon=False
        )
        fig.savefig(
            output / ("stack-profiles-it.svg" if it else "stack-profiles-en.svg"),
            transparent=True,
            metadata={"Date": None},
        )
        plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("coarse", "fine", "isothermal", "output"):
        p.add_argument(name, type=Path)
    a = p.parse_args()
    render([a.coarse, a.fine, a.isothermal], a.output)
