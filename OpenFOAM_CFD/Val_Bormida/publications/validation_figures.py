"""Draw the handbook's bilingual rank comparison from six original summary coefficients."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import plot_typography


def draw(results, output):
    campaigns = results["campaigns"]
    morning, afternoon = campaigns["morning"], campaigns["afternoon"]
    retained = afternoon["without_disputed"]
    cases = [morning["full"], afternoon["full"], retained]
    assert [(case["windows"], case["sites"]) for case in cases] == [
        (28, 14),
        (51, 14),
        (48, 13),
    ]
    output.mkdir(exist_ok=True, parents=True)
    plot_typography.apply()
    blue, ink, sepia = "#285a75", "#342b23", "#98623c"
    for lang in ("it", "en"):
        it = lang == "it"
        figure, axis = plt.subplots(figsize=(7.1, 3.9))
        figure.subplots_adjust(left=0.30, right=0.95, top=0.79, bottom=0.26)
        labels = (
            ["Mattina", "Pomeriggio", "Pomeriggio¹"]
            if it
            else ["Morning", "Afternoon", "Afternoon¹"]
        )
        marks = [(sepia, "o"), (blue, "D")]
        for index, case in enumerate(cases):
            row = 2 - index
            cor = case["equal_site"]
            values = [cor["distance"], cor["footprint"]]
            axis.plot(values, [row, row], color="#bdaf9c", linewidth=1.5)
            for x, (colour, mark) in zip(values, marks):
                axis.scatter(x, row, color=colour, marker=mark, s=48, zorder=3)
                label = f"{x:.3f}"
                axis.annotate(
                    label.replace(".", ",") if it else label,
                    (x, row),
                    xytext=(0, 9),
                    textcoords="offset points",
                    ha="center",
                    fontsize=11,
                    color=ink,
                )
        axis.set(
            xlim=(0, 0.74),
            ylim=(-0.40, 2.45),
            yticks=[2, 1, 0],
            yticklabels=labels,
            xticks=[0, 0.2, 0.4, 0.6],
            xticklabels=["0", "0,2", "0,4", "0,6"]
            if it
            else ["0", "0.2", "0.4", "0.6"],
        )
        axis.set_xlabel(
            ("Correlazione di rango" if it else "Rank correlation") + r" $\rho$",
            fontsize=12,
        )
        axis.grid(axis="x", color="#d7cbbb", linewidth=0.6)
        axis.tick_params(axis="y", length=0, pad=10, labelsize=13)
        axis.spines[["left", "top", "right"]].set_visible(False)
        axis.spines["bottom"].set_color("#9e8e7c")
        handles = [
            Line2D([], [], linestyle="none", marker=m, color=c, markersize=7)
            for c, m in marks
        ]
        figure.legend(
            handles,
            ["Distanza", "Impronta del vento"]
            if it
            else ["Distance", "Wind footprint"],
            loc="upper center",
            ncols=2,
            frameon=False,
            fontsize=12,
        )
        figure.text(
            0.07,
            0.04,
            "¹ Escluse tre finestre discordanti di ASP14."
            if it
            else "¹ Three disputed ASP14 windows excluded.",
            fontsize=11,
            color=ink,
        )
        figure.savefig(output / f"btex-ranking-{lang}.png", dpi=180, transparent=True)
        plt.close(figure)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("statistics", type=Path)
    parser.add_argument("output", type=Path)
    opts = parser.parse_args()
    draw(json.loads(opts.statistics.read_text()), opts.output)
