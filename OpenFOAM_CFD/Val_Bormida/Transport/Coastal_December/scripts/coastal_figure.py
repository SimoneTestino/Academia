"""Draw two steady regional tracer columns with a common physical scale."""

import argparse
import json
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, LogNorm
from matplotlib.patches import Rectangle
from matplotlib import patheffects as pe
import numpy as np
from PIL import Image


def figure(results, mask, out, lang):
    from matplotlib.font_manager import fontManager
    import subprocess

    for weight in ("regular", "bold", "italic"):
        font = Path(
            subprocess.check_output(
                ["kpsewhich", f"lmroman10-{weight}.otf"], text=True
            ).strip()
        )
        fontManager.addfont(font)
    plt.rcParams.update(
        {
            "font.family": "Latin Modern Roman",
            "mathtext.fontset": "cm",
            "axes.unicode_minus": False,
            "pdf.fonttype": 42,
        }
    )
    eng = lang == "en"
    ink = "#332c27"
    paper = "#f4eee3"
    ramp = LinearSegmentedColormap.from_list(
        "tracer", ["#422e69", "#21559b", "#2c94ae", "#eac14e", "#d26628", "#862031"]
    )
    sea = (
        np.asarray(Image.open(mask).convert("L"))
        .reshape(130, 25, 121, 25)
        .mean(axis=(1, 3))[::-1]
        / 255.0
    )
    with np.load(results / "mesh.npz") as mesh:
        g = mesh["ground_m"]
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 3.8))
    fig.set_facecolor(paper)
    fig.subplots_adjust(left=0.018, right=0.982, bottom=0.19, top=0.915, wspace=0.04)
    for i, (ax, model) in enumerate(zip(axes, ("rans", "wrf"))):
        with (results / f"5-ferrania-{model}.json").open() as fp:
            case = json.load(fp)
        west, south, east, north = np.array(case["bounds_m"]) / 1000
        ext = (west, east, south, north)
        xx = np.arange(west, east) + 0.5
        yy = np.arange(south, north) + 0.5
        col = np.asarray(case["columns"]).reshape(130, 121)
        ax.set_facecolor("#e6dfd0")
        ax.contourf(xx, yy, sea, levels=[0.49, 1.01], colors=["#c5dae0"], zorder=1)
        ax.contour(
            np.arange(west, east + 1),
            np.arange(south, north + 1),
            g,
            levels=[200, 500, 800, 1100, 1500],
            colors=["#a3998c"],
            linewidths=0.32,
            zorder=2,
        )
        im = ax.imshow(
            np.ma.masked_less(col, 1e-8),
            extent=ext,
            origin="lower",
            norm=LogNorm(1e-8, 1e-3),
            cmap=ramp,
            interpolation="nearest",
            zorder=3,
        )
        ax.contour(
            xx, yy, sea, levels=[0.5], colors=["#524d49"], linewidths=0.4, zorder=4
        )
        ax.add_patch(
            Rectangle(
                (425, 4906),
                30,
                30,
                fill=False,
                edgecolor=ink,
                linestyle=(0, (3, 3)),
                linewidth=0.75,
                zorder=4,
            )
        )
        for name, (x, y), offset, marker in (
            ("Ferrania", np.array(case["source_xy_m"]) / 1000, (-3, 4), "*"),
            ("Savona", (458.767726, 4906.012643), (4, -10), "o"),
        ):
            ax.plot(
                x,
                y,
                marker=marker,
                ms=6 if marker == "*" else 3.4,
                mec=ink,
                mew=0.7,
                mfc="white",
                zorder=5,
            )
            ann = ax.annotate(
                name,
                (x, y),
                xytext=offset,
                textcoords="offset points",
                ha="right" if name == "Ferrania" else "left",
                fontsize=8,
                color=ink,
                zorder=6,
            )
            ann.set_path_effects([pe.withStroke(linewidth=2.2, foreground=paper)])
        ax.plot([387, 407], [4864, 4864], c=ink, lw=1.6)
        ax.text(397, 4866, "20 km", ha="center", fontsize=8, color=ink)
        ax.text(
            0.96,
            0.96,
            "N ↑",
            transform=ax.transAxes,
            ha="right",
            va="top",
            fontsize=8,
            color=ink,
        )
        ax.set(
            xlim=(west, east), ylim=(south, north), aspect="equal", xticks=[], yticks=[]
        )
        for spine in ax.spines.values():
            spine.set_color("#8d8171")
            spine.set_linewidth(0.5)
        ax.set_title(
            (
                ("Mazzucca · RANS neutro" if not eng else "Mazzucca · neutral RANS")
                if i == 0
                else "WRF · OpenFOAM"
            ),
            fontsize=11,
            color=ink,
            pad=4,
        )
    bar = fig.colorbar(
        im,
        cax=fig.add_axes([0.23, 0.115, 0.54, 0.026]),
        orientation="horizontal",
        extend="max",
        ticks=[10.0**x for x in range(-8, -2)],
    )
    bar.ax.tick_params(labelsize=8, length=2, pad=2)
    bar.set_label(
        (
            "Tracciante integrato sulla verticale"
            if not eng
            else "Vertically integrated tracer"
        )
        + r"  $\int (C/Q)\,\mathrm{d}z$  [s m$^{-2}$]",
        color=ink,
        fontsize=9,
        labelpad=1,
    )
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / f"coastal-columns-{lang}.pdf", facecolor=paper)
    if not eng:
        fig.savefig(out / "coastal-columns-it.png", facecolor=paper, dpi=240)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("results", "marine_mask", "output"):
        p.add_argument(name, type=Path)
    a = p.parse_args()
    for lang in ("it", "en"):
        figure(a.results, a.marine_mask, a.output, lang)
