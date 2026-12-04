"""Plot observed hourly wind distributions for the monitoring audit, without fitting a model."""
import argparse
import json
from datetime import datetime
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np


SITE = Path(__file__).resolve().parent
PAPER, INK, SOFT = "#f4ede3", "#332c27", "#c5b7a5"
ACCENTS = ["#284e67", "#6e513a", "#445f4b", "#765777"]
BREAK = datetime(2024, 7, 9)


def style_axes(ax):
    ax.set_facecolor(PAPER)
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=SOFT, alpha=.62, lw=.6)
    ax.tick_params(length=0, pad=4, labelsize=10)


def draw(directory, output, lang):
    it = lang == "it"
    raw = json.loads((directory / "raw-audit.json").read_bytes())
    network = json.loads((directory / "neighbors.json").read_bytes())["hourly"]
    months = sorted(m for m in raw["monthly"] if "2023-01" <= m <= "2025-12")
    if len(months) != 36:
        raise ValueError("Expected 36 monthly observations per site")
    dates = [datetime.strptime(m + "-15", "%Y-%m-%d") for m in months]
    fig = plt.figure(figsize=(10.7, 9.0), facecolor=PAPER)
    grid = fig.add_gridspec(3, 2, left=.08, right=.965, bottom=.15, top=.84,
                            height_ratios=(1, 1, 1.15), hspace=.70, wspace=.16)
    fig.text(.08, .95, "I venti deboli nella serie di Dego" if it else "Low winds in the Dego record",
             fontsize=26, fontweight="bold", color=INK)
    fig.text(.08, .903, "Ore con vento medio sotto 0,5 m/s, in percentuale. Ogni pannello ha la propria scala."
             if it else "Hours with mean wind below 0.5 m/s, in percent. Each panel has its own vertical scale.",
             fontsize=13)
    names = ["Dego–Girini", "Colle di Cadibona", "Stella–Burdone", "Monte Settepani"]
    for i, (name, code) in enumerate(zip(names, ("ME00338", "ME00200", "ME00334", "ME00214"))):
        ax = fig.add_subplot(grid[i // 2, i % 2])
        style_axes(ax)
        if i == 0:
            values = []
            for month in months:
                meta = raw["monthly"][month]
                paired = meta["stations"][code]["paired"]
                values.append(paired["calm_fraction"] * 100 if paired["hours"] >= .75 * meta["expected_hours"] else np.nan)
        else:
            rows = network[code]["months"]
            values = [100 * rows[m]["neighbor_below_0p5"] / rows[m]["paired_hours"]
                      if rows[m]["paired_hours"] >= .75 * rows[m]["expected_hours"] else np.nan for m in months]
        ax.plot(dates, values, color=ACCENTS[i], marker="o", markersize=3.0, lw=1.6)
        ax.axvline(BREAK, color=INK, linewidth=.9, linestyle=(0, (3, 3)))
        if i == 0:
            ax.text(BREAK, .96, "  9 lug 2024" if it else "  9 Jul 2024",
                    va="top", fontsize=9, transform=ax.get_xaxis_transform())
        ax.set_title(name, loc="left", fontsize=15, color=INK)
        ax.set_ylim(bottom=-max(.1, max(v for v in values if np.isfinite(v)) * .028))
        ax.set_xlim(datetime(2023, 1, 1), datetime(2025, 12, 31))
        ax.xaxis.set_major_locator(mdates.YearLocator())
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
        ax.yaxis.set_major_locator(plt.MaxNLocator(4, integer=True, min_n_ticks=3))

    ax = fig.add_subplot(grid[2, :])
    style_axes(ax)
    ax.set_title("Dego, frequenza di ciascun valore riportato" if it else "Dego, frequency of each reported speed",
                 loc="left", fontsize=16)
    window = raw["seasonal_windows"]["january_to_october"]["before_after_on_identical_clock_slots"]
    for i, (key, label) in enumerate([("before_2021_2023", "2021–23"), ("after_2025_2026", "2025–26")]):
        group = window[key]["ME00338"]
        counts = np.asarray(group["exact_tenths"])
        ax.bar(np.arange(len(counts)) + (i - .5) * .34, counts * 100 / group["hours"],
               width=.32, color=(ACCENTS[1], ACCENTS[0])[i], label=label)
    ax.set_xticks(range(11), [(f"{n/10:.1f}".replace(".", ",") if it else f"{n/10:.1f}") for n in range(11)])
    ax.set_ylabel("%")
    ax.set_xlabel("Velocità media oraria (m/s)" if it else "Hourly mean speed (m/s)")
    ax.legend(loc="upper left", frameon=False, ncol=2, fontsize=11)
    foot = ("Fonte: archivio orario OMIRL. In alto, ore valide comuni a ogni stazione e Dego; per Dego, ore comuni a Cadibona.\nMesi con copertura inferiore al 75% omessi. "
            "In basso, gennaio–ottobre: stessi 6.410 orari di calendario per ciascun anno. "
            if it else "Source: OMIRL hourly archive. Top: each station paired with Dego; Dego paired with Cadibona.\nMonths below 75% coverage are omitted. "
            "Bottom: January–October, using the same 6,410 calendar-hour slots in every year. ")
    fig.text(.08, .035, foot, color="#685747", fontsize=9.6, linespacing=1.25)
    fig.savefig(output / f"dego-wind-record-{lang}.png", dpi=170, facecolor=PAPER)
    plt.close(fig)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--directory", type=Path, default=SITE.parent / "data")
    cli.add_argument("--out", type=Path, default=SITE.parent / "assets")
    args = cli.parse_args()
    candidates = (parent / name for parent in SITE.parents for name in ("publications", "Publications"))
    fonts = next((p for p in candidates if (p / "plot_typography.py").is_file()), None)
    if fonts:
        sys.path.insert(0, str(fonts))
        from plot_typography import apply
        apply()
    else:
        plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm"})
    for language in ("it", "en"):
        draw(args.directory, args.out, language)
