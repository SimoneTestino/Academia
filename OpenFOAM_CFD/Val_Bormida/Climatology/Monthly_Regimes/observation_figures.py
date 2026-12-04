"""Render the published Dego wind-frequency and two-station comparison figures.

Run `python observation_figures.py --output figures` from this checkout with
NumPy, Matplotlib, and the Latin Modern OpenType fonts discoverable by
`kpsewhich`. The paper edition uses NumPy 2.5.5 and Matplotlib 3.11.2.
The output contains four bilingual SVG charts and the Italian station chart
in PDF (figure 4 of the technical paper). All observations and model results
used here come from the two JSON files distributed in this directory tree.
"""
import argparse
import json
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize

from Refinement.plot_typography import apply

DATA = Path(__file__).resolve().parent
SECTORS = ("N", "NE", "E", "SE", "S", "SW", "W", "NW", "CALM")
PAPER = "#fff8e7"


def class_frequencies():
    rows = json.loads((DATA / "monthly-regimes.json").read_bytes())["months"]
    measured = np.array([[row["class_counts"].get(sector, 0) for sector in SECTORS] for row in rows])
    counts = measured.sum(axis=1)
    if measured.shape != (12, 9) or not np.array_equal(counts, [row["classified_wind_hours"] for row in rows]):
        raise ValueError("The monthly class totals and reported denominators differ.")
    if np.any(counts == 0):
        raise ValueError("A monthly frequency requires classifiable wind observations.")
    return 100 * measured / counts[:, None]


def frequency_chart(percent, lang, output):
    italian = lang == "it"
    months = ("Gen Feb Mar Apr Mag Giu Lug Ago Set Ott Nov Dic" if italian
              else "Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec").split()
    directions = ("N NE E SE S SO O NO" if italian else "N NE E SE S SW W NW").split()
    directions.append("Calma" if italian else "Calm")
    fig, ax = plt.subplots(figsize=(5.4, 4.7))
    fig.subplots_adjust(left=.1, right=.98, top=.9, bottom=.15)
    cmap = LinearSegmentedColormap.from_list("frequency", [PAPER, "#cdba9e", "#70553e", "#392b22"])
    ax.imshow(percent, aspect="auto", cmap=cmap, norm=Normalize(0, 40), interpolation="nearest")
    ax.set_xticks(range(9), directions)
    ax.set_yticks(range(12), months)
    ax.tick_params(length=0, labelsize=12)
    ax.xaxis.tick_top()
    for (month, sector), frequency in np.ndenumerate(percent):
        colour = PAPER if frequency >= 20 else "#30231b"
        ax.text(sector, month, str(round(frequency)), ha="center", va="center", color=colour, fontsize=10)
    for spine in ax.spines.values():
        spine.set_visible(False)
    caption = ("Frequenza sulle ore classificabili del mese (%)" if italian
               else "Frequency among classifiable hours in the month (%)")
    fig.text(.10, .055, caption, fontsize=12)
    fig.savefig(output / f"classes-{lang}.svg", transparent=True, metadata={"Date": None})
    plt.close(fig)


def station_chart(cases, lang, output):
    italian = lang == "it"
    fig, ax = plt.subplots(figsize=(5.2, 4.4))
    fig.subplots_adjust(left=.14, right=.98, top=.98, bottom=.18)
    ax.plot([0, 8.5], [0, 8.5], ls=(0, (3, 4)), color="#88725d", lw=.9, zorder=1)
    stations = (("dego", "Dego–Girini", "o", "#61442c"),
                ("cadibona", "Colle di Cadibona", "^", "none"))
    for key, label, marker, fill in stations:
        pairs = [(case[key]["observed_speed_m_s"], case[key]["model_speed_m_s"]) for case in cases]
        observed, modelled = np.array(pairs).T
        ax.scatter(observed, modelled, marker=marker, s=32, facecolor=fill, edgecolor="#544334",
                   linewidth=.9, label=label, zorder=3)
    ax.set(xlim=(-.2, 8.7), ylim=(-.2, 8.7), xticks=[0, 2, 4, 6, 8], yticks=[0, 2, 4, 6, 8])
    ax.set_aspect("equal", adjustable="box")
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_xlabel("Velocità osservata (m/s)" if italian else "Observed wind speed (m/s)", fontsize=12)
    ax.set_ylabel("Velocità simulata (m/s)" if italian else "Modelled wind speed (m/s)", fontsize=12)
    ax.legend(loc="lower right", frameon=False, fontsize=10)
    ax.grid(color="#aa9881", lw=.4, alpha=.4)
    fig.savefig(output / f"stations-{lang}.svg", transparent=True, metadata={"Date": None})
    if italian:
        fig.savefig(output / "stations-it.pdf", transparent=True, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("figures"), help="output directory (default: figures)")
    output = parser.parse_args().output
    percent = class_frequencies()
    cases = json.loads((DATA / "Neutral_Wind/assets/index.json").read_bytes())["cases"]
    if len(cases) != 36 or len({case["utc_start"] for case in cases}) != 36:
        raise ValueError("The reference station comparison requires 36 distinct modelled hours.")
    output.mkdir(parents=True, exist_ok=True)
    with matplotlib.rc_context({"svg.hashsalt": "Bormida wind"}):
        apply()
        for language in ("it", "en"):
            frequency_chart(percent, language, output)
            station_chart(cases, language, output)


if __name__ == "__main__":
    main()
