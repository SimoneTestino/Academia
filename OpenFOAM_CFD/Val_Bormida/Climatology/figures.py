"""Draw the seasonal and clock-hour wind roses from archived OMIRL frequencies."""

import json
from os import environ
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch

HERE = Path(__file__).resolve().parent
CACHE = Path(environ.get("BORMIDA_HISTORY_CACHE", HERE / "cache"))
FIGURES = Path(environ.get("BORMIDA_HISTORY_FIGURES", HERE / "figures"))
DATA = json.loads((CACHE / "wind-history.json").read_text())
colors = ["#8dc6ba", "#388e87", "#286177", "#dd865c"]
ink = "#1c3938"
background = "#faf9f2"
COMPASS = DATA["sectors"]
TXT = {
    "IT": {
        "title": "Il vento tra valle e valico",
        "subtitle": "Distribuzione della direzione di provenienza per stagione, 2021–2025",
        "dir": "Frequenze sulle ore con velocità ≥ 0,5 m/s e direzione utilizzabile. Anelli ogni 10 punti percentuali.",
        "date": "Ore UTC. Il sito al valico è esterno al bacino cartografico. Dati orari ARPAL / OMIRL.",
        "seas": ["Inverno", "Primavera", "Estate", "Autunno"],
        "hours": "La direzione del vento nelle 24 ore UTC",
        "key": "Velocità oraria (m/s)",
        "den": "ore direzionali",
    },
    "EN": {
        "title": "Winds in the valley and at the pass",
        "subtitle": "Wind direction frequencies by meteorological season, 2021–2025",
        "dir": "Frequencies among hours with speed ≥ 0.5 m/s and usable direction. Rings mark 10 percentage points.",
        "date": "Hours in UTC. The pass is outside the mapped catchment. Hourly observations from ARPAL / OMIRL.",
        "seas": ["Winter", "Spring", "Summer", "Autumn"],
        "hours": "Wind direction across the 24 UTC clock hours",
        "key": "Hourly speed (m/s)",
        "den": "directional hours",
    },
}


def format_rose(ax, r, small, lang):
    ax.set_facecolor(background)
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    theta = np.arange(16) * np.pi / 8
    bins = np.array(r["sector_speed_bin_hours"]) / r["eligible_direction"] * 100
    accumulated = np.zeros(16)
    for k in range(4):
        ax.bar(
            theta,
            bins[:, k],
            bottom=accumulated,
            width=np.pi / 8 * 0.92,
            color=colors[k],
            linewidth=0,
            zorder=3,
        )
        accumulated += bins[:, k]
    assert accumulated.max() <= 50
    ax.set_ylim(0, 50)
    ax.grid(color="#afc0b9", linewidth=0.45)
    ax.set_xticks(
        np.arange(4) * np.pi / 2,
        ["N", "E", "S", "O" if lang == "IT" else "W"],
        fontsize=6 if small else 9,
        color=ink,
    )
    ax.tick_params(pad=-2 if small else 0)
    ax.set_rgrids(
        [10, 20, 30, 40, 50],
        labels=["", "", "", "", ""] if small else ["", "20%", "", "40%", ""],
        angle=39,
        color="#49655b",
        fontsize=7,
    )
    ax.spines["polar"].set_color("#afc0b9")
    ax.spines["polar"].set_linewidth(0.5)


def foot(fig, t, lang):
    fig.legend(
        handles=[
            Patch(facecolor=c, label=s)
            for c, s in zip(
                colors, ["0,5–<2" if lang == "IT" else "0.5–<2", "2–<4", "4–<8", "≥8"]
            )
        ],
        title=t["key"],
        loc="lower center",
        bbox_to_anchor=(0.50, 0.057),
        ncol=4,
        frameon=False,
        fontsize=9,
        title_fontsize=9,
    )
    fig.text(0.5, 0.041, t["dir"], ha="center", color=ink, fontsize=9)
    fig.text(0.5, 0.015, t["date"], ha="center", color=ink, fontsize=8)


def save(fig, prefix):
    fig.savefig(FIGURES / (prefix + ".png"), dpi=185, facecolor=background)
    fig.savefig(FIGURES / (prefix + ".pdf"), facecolor=background)
    plt.close(fig)


def main(lang):
    t = TXT[lang]
    fig, axes = plt.subplots(
        2, 4, subplot_kw={"projection": "polar"}, figsize=(12, 7.8)
    )
    fig.set_facecolor(background)
    fig.subplots_adjust(
        left=0.075, right=0.965, top=0.76, bottom=0.18, hspace=0.71, wspace=0.27
    )
    fig.text(0.04, 0.946, t["title"], fontsize=25, weight="bold", color=ink)
    fig.text(0.04, 0.902, t["subtitle"], fontsize=13, color=ink)
    for row, (code, st) in enumerate(DATA["stations"].items()):
        station = "Dego–Girini" if code == "ME00338" else "Colle di Cadibona"
        fig.text(
            0.04,
            [0.84, 0.448][row],
            station + f"  /  {st['elevation_m']} m",
            fontsize=14,
            weight="bold",
            color=ink,
        )
        for col, season in enumerate(DATA["seasons"]):
            ax = axes[row, col]
            counts = st["by_season"][season]
            format_rose(ax, counts, False, lang)
            ax.text(
                0.5,
                -0.17,
                (f"{t['seas'][col]} · n = {counts['eligible_direction']:,}").replace(
                    ",", "." if lang == "IT" else ","
                ),
                ha="center",
                va="top",
                transform=ax.transAxes,
                color=ink,
                fontsize=9,
            )
    foot(fig, t, lang)
    save(fig, "roses_season_" + lang)
    for code, st in DATA["stations"].items():
        station = "Dego–Girini" if code == "ME00338" else "Colle di Cadibona"
        fig, axes = plt.subplots(
            4, 6, subplot_kw={"projection": "polar"}, figsize=(13, 10)
        )
        fig.set_facecolor(background)
        fig.subplots_adjust(
            left=0.045, right=0.957, bottom=0.17, top=0.87, wspace=0.18, hspace=0.43
        )
        fig.text(0.04, 0.951, station, fontsize=24, weight="bold", color=ink)
        fig.text(0.04, 0.912, t["hours"] + "  /  2021–2025", fontsize=14, color=ink)
        for h, ax in enumerate(axes.flat):
            r = st["by_hour_utc"][str(h)]
            format_rose(ax, r, True, lang)
            ax.text(
                0.5,
                -0.15,
                (f"{h:02d}:00  ·  n = {r['eligible_direction']:,}").replace(
                    ",", "." if lang == "IT" else ","
                ),
                ha="center",
                va="top",
                transform=ax.transAxes,
                color=ink,
                fontsize=8,
            )
        foot(fig, t, lang)
        save(fig, "roses_hour_" + code + "_" + lang)


if __name__ == "__main__":
    FIGURES.mkdir(parents=True, exist_ok=True)
    for lang in TXT:
        main(lang)
