"""Draw two bilingual panels from the checked site sensitivity results."""

import json
from pathlib import Path
import argparse
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, FuncFormatter


import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "publications"))
from plot_typography import apply

apply()


def draw(campaigns, it, output):
    cream, ink, muted, rule, blue, brown = (
        "#fff8e7",
        "#35291f",
        "#685441",
        "#d4c6ad",
        "#22567c",
        "#925b27",
    )
    txt = lambda a, b: a if it else b
    fmt = lambda x: (f"{x:.2f}".replace(".", ",") if it else f"{x:.2f}")
    label = [
        txt("Mattina", "Morning"),
        txt("Pomeriggio", "Afternoon"),
        txt("Pomeriggio*", "Afternoon*"),
    ]
    variants = [
        campaigns["morning"]["full"],
        campaigns["afternoon"]["full"],
        campaigns["afternoon"]["without_disputed"],
    ]
    fig, (left, right) = plt.subplots(
        1,
        2,
        figsize=(10.2, 4.9),
        gridspec_kw={"width_ratios": [1.2, 1]},
        facecolor=cream,
    )
    fig.subplots_adjust(left=0.16, right=0.963, bottom=0.32, top=0.75, wspace=0.18)
    for ax in (left, right):
        ax.set_facecolor(cream)
        ax.set_ylim(-0.5, 2.5)
        ax.tick_params(axis="both", length=0, labelsize=11, pad=6)
        ax.spines[["left", "right", "top"]].set_visible(False)
        ax.spines["bottom"].set_color(rule)
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: fmt(x)))
        ax.grid(axis="x", color=rule, alpha=0.5, lw=0.6)
        ax.set_axisbelow(True)
    left.set(yticks=[2, 1, 0], yticklabels=label, xlim=(0, 0.7))
    left.xaxis.set_major_locator(MultipleLocator(0.2))
    right.set(yticks=[], xlim=(0, 0.52))
    right.xaxis.set_major_locator(MultipleLocator(0.1))
    for i, rec in enumerate(variants):
        y = 2 - i
        a = rec["equal_site"]
        lo, hi = (
            min(v["equal_site"]["delta"] for v in rec["leave_one_site_out"]),
            max(v["equal_site"]["delta"] for v in rec["leave_one_site_out"]),
        )
        left.plot([a["distance"], a["footprint"]], [y, y], color=rule, lw=2)
        for k, shape, col in [("distance", "o", brown), ("footprint", "s", blue)]:
            left.plot(a[k], y, marker=shape, color=col, ms=7, lw=0)
            left.annotate(
                fmt(a[k]),
                (a[k], y),
                xytext=(0, 8),
                textcoords="offset points",
                ha="center",
                color=ink,
                fontsize=11,
            )
        right.plot([lo, hi], [y, y], color=blue, lw=2.2)
        right.plot([lo, hi], [y, y], "|", color=blue, ms=10)
        right.plot(a["delta"], y, "D", color=blue, ms=6)
        right.annotate(
            fmt(a["delta"]),
            (a["delta"], y),
            xytext=(0, 8),
            textcoords="offset points",
            ha="center",
            color=ink,
            fontsize=11,
        )
    left.set_title(
        txt("Accordo con le misure", "Agreement with measurements"),
        loc="left",
        fontsize=15,
        pad=9,
    )
    right.set_title(
        txt("Sensibilità al sito escluso", "Sensitivity to site omission"),
        loc="left",
        fontsize=15,
        pad=9,
    )
    left.set_xlabel(
        txt(
            r"Correlazione di rango $\rho$ a pari peso per sito",
            r"Rank correlation $\rho$, equal weight per site",
        ),
        fontsize=11,
    )
    right.set_xlabel(
        txt(
            r"Vantaggio sul criterio di distanza, $\Delta\rho$",
            r"Gain over distance alone, $\Delta\rho$",
        ),
        fontsize=11,
    )
    handles = [
        plt.Line2D([], [], marker=m, color=c, linestyle="none", label=l)
        for m, c, l in [
            ("o", brown, txt("Sola distanza", "Distance alone")),
            ("s", blue, txt("Impronta del tracciante", "Tracer footprint")),
        ]
    ]
    fig.legend(
        handles=handles,
        loc="upper right",
        bbox_to_anchor=(0.975, 0.965),
        frameon=False,
        ncols=2,
        fontsize=11,
        handletextpad=0.1,
        columnspacing=0.6,
    )
    fig.text(
        0.025,
        0.948,
        txt("Bolzano, 14 febbraio 2017", "Bolzano, 14 February 2017"),
        fontsize=19,
        va="top",
        color=ink,
    )
    fig.text(
        0.025,
        0.182,
        txt(
            "Il rombo usa tutti i siti. La linea copre i risultati ottenuti omettendo un sito alla volta.",
            "Diamonds use all sites. The line spans the results of omitting each site in turn.",
        ),
        fontsize=11,
        color=ink,
    )
    fig.text(
        0.025,
        0.125,
        txt(
            "* Escluse le tre finestre discordanti di ASP14. Rimangono 48 finestre su 13 siti.",
            "* Excludes the three disputed ASP14 windows, leaving 48 windows at 13 sites.",
        ),
        fontsize=10,
        color=muted,
    )
    fig.text(
        0.025,
        0.056,
        txt(
            "Fonte: Falocchi et al., osservazioni BTEX, PANGAEA.898757 (CC BY-NC 4.0). Elaborazione del progetto.",
            "Source: Falocchi et al., BTEX observations, PANGAEA.898757 (CC BY-NC 4.0). Project analysis.",
        ),
        fontsize=9,
        color=muted,
    )
    fig.savefig(
        output / ("bolzano-siti-it.png" if it else "bolzano-sites-en.png"),
        dpi=165,
        facecolor=cream,
    )
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("replay_dir", type=Path)
    directory = parser.parse_args().replay_dir
    for italian in (True, False):
        draw(
            json.loads((directory / "results.json").read_text())["campaigns"],
            italian,
            directory,
        )
