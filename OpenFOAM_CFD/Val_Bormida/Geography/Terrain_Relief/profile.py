"""Render the two-language, six-kilometre profile shown in the Val Bormida notebook."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from run import source_bytes
from relief import evaluate, refined, sampled_axis


def draw_profiles(folder, grid, xs, ys, xc, yc, meta, evidence):
    maximum = evidence["1000m"]["maximum"]
    step = meta["step_m"]
    west, _, _, north = meta["bounds_utm_m"]
    east = maximum["easting_m"]
    row = (north - maximum["northing_m"]) // step
    col = (east - west) // step
    nodes = np.arange(col - 30, col + 31)
    distance = (nodes - col) * step / 1000
    z = grid[row, nodes]
    pub = evaluate(grid, xs, ys, nodes, row)
    candidate = evaluate(grid, xc, yc, nodes, row)
    assert abs(float((pub - z)[30]) - maximum["signed_residual_m"]) < 0.001
    plt.rcParams.update(
        {
            "font.family": "STIXGeneral",
            "mathtext.fontset": "stix",
            "axes.unicode_minus": True,
            "font.size": 11,
        }
    )
    for lang in ("it", "en"):

        def tr(it, en):
            return it if lang == "it" else en

        paper, ink, muted = "#fff8e7", "#302720", "#6d5b48"
        fig, (top, bottom) = plt.subplots(
            2,
            1,
            sharex=True,
            figsize=(9, 5.9),
            height_ratios=[2, 1],
            gridspec_kw={"hspace": 0.16},
        )
        fig.subplots_adjust(left=0.11, right=0.965, top=0.75, bottom=0.15)
        fig.patch.set_facecolor(paper)
        fig.text(
            0.11,
            0.94,
            tr("Quanto rilievo perde la mappa?", "How much relief does the map lose?"),
            fontsize=21,
            color=ink,
        )
        fig.text(
            0.11,
            0.883,
            tr(
                "Profilo ovest–est di 6 km attraverso il massimo scarto della maglia a 1.000 m.",
                "Six-kilometre west–east profile through the largest discrepancy in the 1,000 m mesh.",
            ),
            color=muted,
        )
        top.plot(distance, z, color=ink, lw=2, label="DSM · 100 m")
        top.plot(
            distance,
            pub,
            color="#ad632e",
            lw=1.8,
            ls="--",
            label=tr("Maglia · fino a 1.000 m", "Mesh · up to 1,000 m"),
        )
        top.plot(
            distance,
            candidate,
            color="#3b6d84",
            lw=1.7,
            ls="-.",
            label=tr("Maglia · fino a 500 m", "Mesh · up to 500 m"),
        )
        top.legend(
            loc="lower left",
            bbox_to_anchor=(0, 1.005),
            ncol=3,
            fontsize=9.5,
            frameon=False,
            borderaxespad=0,
        )
        for ax in (top, bottom):
            ax.set_facecolor(paper)
            ax.spines[["top", "right"]].set_visible(False)
            ax.spines[["left", "bottom"]].set_color("#9b8a73")
            ax.grid(axis="y", color="#d9cdb6", linewidth=0.65)
            ax.tick_params(colors=ink)
            ax.axvline(0, color="#887768", lw=0.8, ls=":")
            ax.set_xlim(-3, 3)
        top.set_ylabel(tr("Quota (m)", "Elevation (m)"))
        bottom.axhline(0, color=ink, lw=0.75)
        bottom.plot(distance, pub - z, color="#ad632e", lw=1.7, ls="--")
        bottom.plot(distance, candidate - z, color="#3b6d84", lw=1.6, ls="-.")
        bottom.plot(0, pub[30] - z[30], marker="o", ms=4, color="#ad632e")
        bottom.annotate(
            tr("+487,8 m", "+487.8 m"),
            (0, pub[30] - z[30]),
            xytext=(8, -5),
            textcoords="offset points",
            color=ink,
        )
        bottom.set_ylabel(tr("Mesh − DSM (m)", "Mesh − DSM (m)"))
        bottom.set_xlabel(
            tr(
                "Distanza verso est dal punto di controllo (km)",
                "Distance east of the check point (km)",
            )
        )
        fig.text(
            0.11,
            0.045,
            "EPSG:32632   ·   E 384600, N 4879500   ·   Copernicus GLO-90 / EGM2008",
            fontsize=9,
            color=muted,
        )
        fig.savefig(
            folder / f"relief-profile-{lang}.png",
            dpi=180,
            facecolor=paper,
            metadata={
                "Title": tr(
                    "Val Bormida · verifica della geometria web",
                    "Val Bormida · web terrain geometry check",
                )
            },
        )
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    evidence = json.loads((args.output / "geometry-check.json").read_bytes())
    meta = json.loads(source_bytes(args.inputs, "quality-wide-terrain.json", False))
    raw = source_bytes(args.inputs, "quality-wide-relief.bin", False)
    grid = np.frombuffer(raw, dtype="<i2").reshape(meta["rows"], meta["cols"])
    west, _, _, north = meta["bounds_utm_m"]
    step = meta["step_m"]
    xx = [p["easting_m"] - west for p in meta["points"]]
    yy = [north - p["northing_m"] for p in meta["points"]]
    xs = np.asarray(sampled_axis(meta["cols"], step, min(xx), max(xx)))
    ys = np.asarray(sampled_axis(meta["rows"], step, min(yy), max(yy)))
    draw_profiles(
        args.output,
        grid,
        xs,
        ys,
        refined(xs, 500 // step),
        refined(ys, 500 // step),
        meta,
        evidence,
    )
