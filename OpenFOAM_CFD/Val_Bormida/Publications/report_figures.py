"""Draw the three report plates in either publication language from the terrain, weather and native CFD records."""

from hashlib import sha256
import argparse
import gzip
import importlib.util
import sys
from tempfile import TemporaryDirectory
import json
import os
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import (
    BoundaryNorm,
    ListedColormap,
    LinearSegmentedColormap,
    to_rgb,
)
from matplotlib.patches import Rectangle
import numpy as np
import rasterio

HERE = Path(__file__).resolve().parent
LAB = HERE.parent
sys.path.insert(0, str(LAB / "Climatology/Monthly_Regimes/Refinement"))
from plot_typography import apply

OUT = HERE / "figures/report"
INPUT = HERE / "Report_Inputs"
PAPER = "#fff8e7"
INK = "#332c27"
EARTH = "#825a40"
GREEN = "#526e63"
LINE = "#bdab90"


def number(x, digits, lang):
    value = f"{x:.{digits}f}".replace("-", "−")
    return value.replace(".", ",") if lang == "it" else value


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def load(path):
    return json.loads(path.read_bytes())


def save(fig, name, lang):
    if lang == "en":
        name += "-en"
    file = OUT / (name + ".pdf")
    fig.savefig(
        file,
        format="pdf",
        backend="pgf",
        transparent=True,
        metadata={"Title": name, "CreationDate": None, "ModDate": None},
    )
    plt.close(fig)
    return {
        "filename": file.name,
        "size_in": list(fig.get_size_inches()),
        "sha256": digest(file),
    }


def title(ax, text):
    ax.set_title(text, loc="left", fontweight="bold", pad=5, fontsize=10)


def lidar(lang):
    en = lang == "en"
    source = load(INPUT / "sources.json")["terrain"]
    rows = {}
    edges = np.array([-10, -5, -2, -1, -0.25, 0.25, 1, 2, 5, 10])
    colors = ListedColormap(
        [
            "#385451",
            "#63817a",
            "#91a79b",
            "#c4cdb9",
            PAPER,
            "#e1c7a2",
            "#c6a37b",
            "#a67b57",
            "#805638",
        ]
    )
    colors.set_under("#263e3c")
    colors.set_over("#65412a")
    norm = BoundaryNorm(edges, colors.N)
    fig = plt.figure(figsize=(7.1, 4.75))
    gs = fig.add_gridspec(
        2,
        2,
        left=0.11,
        right=0.96,
        bottom=0.235,
        top=0.93,
        height_ratios=[2.5, 1.05],
        hspace=0.58,
        wspace=0.31,
    )
    for i, sector in enumerate(("ferrania", "cengio")):
        item = source[sector]
        file = INPUT / item["file"]
        assert digest(file) == item["sha256"]
        with rasterio.open(file) as ds:
            assert (
                (ds.width, ds.height) == (400, 400)
                and ds.descriptions[0] == "MASE PST minus Liguria DTM"
                and tuple(ds.res) == (5, 5)
            )
            delta = ds.read(1, masked=True).astype("float64").filled(np.nan)
        values = delta[np.isfinite(delta)]
        ref = item["statistics"]
        assert len(values) == ref["complete_cells"]
        qs = np.percentile(values, [5, 50, 95])
        rms = np.sqrt(np.mean(values**2))
        assert (
            np.allclose(qs, [ref[k] for k in ("p05_m", "median_m", "p95_m")], atol=2e-5)
            and abs(rms - ref["rmse_m"]) < 2e-5
        )
        # Native 5 m cells determine every statistic. Display cells require all 25 native observations.
        blocks = delta.reshape(80, 5, 80, 5).transpose(0, 2, 1, 3).reshape(80, 80, 25)
        has = np.isfinite(blocks).all(axis=2)
        represent = np.full((80, 80), np.nan)
        represent[has] = np.median(blocks[has], axis=1)
        ax = fig.add_subplot(gs[0, i])
        title(ax, ("A" if i == 0 else "B") + "   " + sector.title())
        ax.add_patch(
            Rectangle(
                (0, 0),
                2,
                2,
                facecolor="none",
                edgecolor="#aea188",
                hatch="////",
                linewidth=0,
                zorder=-1,
            )
        )
        plot = ax.pcolormesh(
            np.linspace(0, 2, 81),
            np.linspace(0, 2, 81),
            np.flipud(represent),
            cmap=colors,
            norm=norm,
            shading="flat",
            edgecolors="none",
            rasterized=False,
        )
        ax.set(
            aspect="equal", xlim=(0, 2), ylim=(0, 2), xticks=[0, 1, 2], yticks=[0, 1, 2]
        )
        ax.set_xlabel(("East (km)" if en else "Est (km)"))
        if i == 0:
            ax.set_ylabel(("North (km)" if en else "Nord (km)"))
        ax.text(
            1,
            1.02,
            number(100 * len(values) / delta.size, 1, lang) + ("% coverage" if en else "% dei dati"),
            ha="right",
            va="bottom",
            transform=ax.transAxes,
            fontsize=7.6,
            color=EARTH,
        )
        ax = fig.add_subplot(gs[1, i])
        x = np.sort(values)
        y = np.arange(1, len(x) + 1) / len(x) * 100
        ax.plot(x, y, color=EARTH if i == 0 else GREEN, lw=1.5)
        ax.axvline(0, color=LINE, lw=0.6)
        ax.plot(qs, [5, 50, 95], "o", ms=2.7, color=INK)
        lim = max(abs(np.percentile(values, [0.1, 99.9])))
        lim = min(30, np.ceil(lim / 5) * 5)
        ax.set(xlim=(-lim, lim), ylim=(0, 100), yticks=[0, 50, 100])
        ax.grid(axis="y", color=LINE, lw=0.4, alpha=0.55)
        ax.set_xlabel(("Height difference (m)" if en else "Differenza di quota (m)"))
        if i == 0:
            ax.set_ylabel(("Cumulative (%)" if en else "Cumulata (%)"))
        title(ax, ("Median " if en else "Mediana ") + number(qs[1], 2, lang) + " m   ·   RMS " + number(rms, 2, lang) + " m")
        rows[sector] = {
            "input_sha256": item["source_sha256"],
            "valid_native_5m_cells": len(values),
            "complete_25m_display_cells": int(has.sum()),
            "p05_median_p95_m": qs.tolist(),
            "rms_m": float(rms),
        }
    cax = fig.add_axes([0.18, 0.047, 0.59, 0.024])
    colorbar = fig.colorbar(
        plot,
        cax=cax,
        orientation="horizontal",
        ticks=[-10, -2, 0, 2, 10],
        extend="both",
        spacing="uniform",
    )
    colorbar.outline.set_visible(False)
    colorbar.ax.tick_params(labelsize=7.5, pad=1, length=2)
    fig.text(0.18, 0.087, ("MASE PST minus regional DTM (m)" if en else "MASE PST meno DTM regionale (m)"), fontsize=8)
    fig.text(
        0.80, 0.063, ("////  incomplete data" if en else "////  dati incompleti"), va="center", fontsize=7.2, color=EARTH
    )
    return {
        **save(fig, "lidar-finestre", lang),
        "sectors": rows,
        "display": "25 m median only where all 25 native 5 m cells are available; CDF and percentiles use every valid 5 m cell",
    }


def wind(lang):
    en = lang == "en"
    root = LAB / "Climatology/Monthly_Regimes"
    monthly = root / "monthly-regimes.json"
    index = root / "Neutral_Wind/assets/index.json"
    months = load(monthly)["months"]
    runs = load(index)["cases"]
    sectors = ("N", "NE", "E", "SE", "S", "SW", "W", "NW", "CALM")
    counts = np.array([[m["class_counts"].get(k, 0) for k in sectors] for m in months])
    total = counts.sum(axis=1)
    assert total.sum() == 40326 and all(
        total == [m["classified_wind_hours"] for m in months]
    )
    percent = counts / total[:, None] * 100
    assert (
        len({r["utc_start"] for r in runs}) == 36 and len({r["id"] for r in runs}) == 36
    )
    fig = plt.figure(figsize=(7.1, 4.4))
    gs = fig.add_gridspec(
        1,
        2,
        width_ratios=[1.55, 1],
        wspace=0.36,
        left=0.075,
        right=0.975,
        bottom=0.205,
        top=0.89,
    )
    ax = fig.add_subplot(gs[0, 0])
    title(ax, ("A   Wind classes at Dego–Girini" if en else "A   Regimi a Dego–Girini"))
    palette = LinearSegmentedColormap.from_list(
        "freq", [PAPER, "#cbba9e", "#916c4e", "#483328"]
    )
    vmax = max(40, np.ceil(percent.max() / 5) * 5)
    ax.pcolormesh(
        np.arange(10),
        np.arange(13),
        percent,
        cmap=palette,
        vmin=0,
        vmax=vmax,
        edgecolors=PAPER,
        linewidth=0.25,
        rasterized=False,
    )
    ax.invert_yaxis()
    ax.set(
        xticks=np.arange(9) + 0.5,
        xticklabels=(["N", "NE", "E", "SE", "S", "SW", "W", "NW", "C"] if en else ["N", "NE", "E", "SE", "S", "SO", "O", "NO", "C"]),
        yticks=np.arange(12) + 0.5,
        yticklabels=("Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec" if en else "Gen Feb Mar Apr Mag Giu Lug Ago Set Ott Nov Dic").split(),
    )
    ax.tick_params(length=0, pad=3, labelsize=8)
    ax.xaxis.tick_top()
    ax.spines[:].set_visible(False)

    def luminance(rgb):
        linear = np.where(
            np.asarray(rgb) <= 0.04045,
            np.asarray(rgb) / 12.92,
            ((np.asarray(rgb) + 0.055) / 1.055) ** 2.4,
        )
        return float(linear @ [0.2126, 0.7152, 0.0722])

    minimum_contrast = 100.0
    for (r, c), v in np.ndenumerate(percent):
        background = luminance(palette(v / vmax)[:3])
        dark = (background + 0.05) / (luminance(to_rgb(INK)) + 0.05)
        light = (luminance(to_rgb(PAPER)) + 0.05) / (background + 0.05)
        minimum_contrast = min(minimum_contrast, max(dark, light))
        ax.text(
            c + 0.5,
            r + 0.5,
            str(int(np.rint(v))),
            ha="center",
            va="center",
            color=PAPER if light > dark else INK,
            fontsize=7.8,
        )
    ax.set_xlabel(("Percentage of classifiable monthly hours" if en else "Percentuale delle ore classificabili del mese"), fontsize=8)
    ax = fig.add_subplot(gs[0, 1])
    title(ax, ("B   Error at Dego by class" if en else "B   Errore a Dego, per regime"))
    classes = ["N", "SE", "CALM", "E"]
    rows = {}
    markers = ["o", "s", "D", "^"]
    for k, cls in enumerate(classes):
        selected = [c for c in runs if c["wind_class"] == cls]
        errors = np.array(
            [
                c["dego"]["model_speed_m_s"] - c["dego"]["observed_speed_m_s"]
                for c in selected
            ]
        )
        assert len(selected) > 0 and np.allclose(
            errors,
            [c["dego"]["model_minus_observed_m_s"] for c in selected],
            atol=0.00021,
        )
        # Fixed month offsets make coincident values readable while preserving their measured vertical coordinates.
        loc = np.array([c["month"] for c in selected])
        x = k + (loc - 6.5) / 39
        ax.scatter(
            x,
            errors,
            s=15,
            facecolor="none",
            edgecolor=EARTH if k % 2 == 0 else GREEN,
            marker=markers[k],
            linewidth=0.85,
        )
        ax.plot([k - 0.23, k + 0.23], [np.median(errors)] * 2, color=INK, lw=1.3)
        rows[cls] = {
            "n": len(errors),
            "median_error_m_s": float(np.median(errors)),
            "mae_m_s": float(np.mean(np.abs(errors))),
        }
    ax.axhline(0, color=INK, linewidth=0.75, linestyle=(0, (3, 3)))
    ax.grid(axis="y", color=LINE, alpha=0.55, lw=0.4)
    ax.set(
        xlim=(-0.55, 3.55),
        xticks=range(4),
        xticklabels=[
            f"{s}\n({rows[k]['n']})" for s, k in zip(["N", "SE", "Calm" if en else "Calma", "E"], classes)
        ],
    )
    ax.set_ylabel(("Model minus observation (m/s)" if en else "Modello meno misura (m/s)"), fontsize=8.5)
    ax.set_xlabel(("Dego class (number of cases)" if en else "Classe a Dego (numero di casi)"), fontsize=8)
    fig.text(0.076, 0.036, ("C = calm (< 0.5 m/s)." if en else "C = calma (< 0,5 m/s)."), fontsize=8)
    fig.text(0.60, 0.036, ("The bar shows the median." if en else "Il tratto indica la mediana."), fontsize=8)
    return {
        **save(fig, "venti-stazioni", lang),
        "native_source_sha256": {
            monthly.name: digest(monthly),
            index.name: digest(index),
        },
        "minimum_cell_contrast_ratio": minimum_contrast,
        "classified_hours": int(total.sum()),
        "unique_hours": len(runs),
        "dego_errors": rows,
    }


def thermal(lang):
    en = lang == "en"
    folder = LAB / "Thermal/Flat_Jet/Continuous_Operation"
    file = folder / "profiles.py"
    spec = importlib.util.spec_from_file_location("continuous_jet_profiles", file)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    assets = load(INPUT / "sources.json")["thermal"]
    with TemporaryDirectory() as directory:
        runs = Path(directory)
        for case in ("A294", "A300", "A306"):
            for key, subpath in (("coordinates", "0/C"), (case, "120/marker")):
                record = assets[key]
                packed = INPUT / record["file"]
                assert digest(packed) == record["gzip_sha256"]
                raw = gzip.decompress(packed.read_bytes())
                assert sha256(raw).hexdigest() == record["sha256"]
                dest = runs / case / subpath
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.write_bytes(raw)
        records = module.profiles(runs)
    native = load(folder / "assets/stability.json")
    assert len(records) == len(native["cases"]) == 3
    fig, ax = plt.subplots(figsize=(7.1, 3.45))
    fig.subplots_adjust(left=0.095, right=0.96, bottom=0.185, top=0.91)
    ax.set(xlim=(0, 12), ylim=(0, 8), xticks=[0, 3, 6, 9, 12], yticks=[0, 2, 4, 6, 8])
    ax.set_xlabel(("Downwind distance from the outlet (m)" if en else "Distanza sottovento dalla bocca (m)"))
    ax.set_ylabel(("Centroid height above the floor (m)" if en else "Quota del baricentro sul pavimento (m)"))
    ax.grid(axis="y", color=LINE, alpha=0.55, lw=0.4)
    ax.axvline(5.4, color=LINE, linewidth=0.8, linestyle=(0, (2, 3)))
    ax.text(5.5, 7.77, ("section at 5.4 m" if en else "sezione a 5,4 m"), ha="left", va="top", fontsize=8, color=EARTH)
    series = {}
    for (T, x, z, c), ref, col, style, mk in zip(
        records, native["cases"], [INK, EARTH, GREEN], ["-", "--", ":"], ["o", "s", "D"]
    ):
        assert abs(c - ref["samples"][-1]["marker_centroid_z_m_at_x10p5"]) < 1e-10
        label = number(T - 273.15, 2, lang) + " °C  ·  " + number(c, 2, lang) + " m"
        ax.plot(x, z, style, color=col, lw=1.65, label=label)
        ax.scatter(
            [5.4], [c], s=22, facecolor=PAPER, edgecolor=col, marker=mk, zorder=4
        )
        series[ref["id"]] = {
            "T_K": T,
            "centroid_at_5p4m_m": float(c),
            "section_count": len(x),
            "source_marker_sha256": assets[ref["id"]]["sha256"],
        }
    ax.legend(
        loc="upper left",
        title=("Ambient air  ·  height at 5.4 m" if en else "Aria ambiente  ·  quota a 5,4 m"),
        frameon=False,
        fontsize=8.2,
        title_fontsize=8.4,
    )
    return {
        **save(fig, "tracciante-continuo", lang),
        "native_samples": series,
        "elapsed_s": 120,
        "observed_field": "normalised dimensionless passive marker under continuous inlet conditions",
    }


def main():
    global OUT
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lang", choices=("it", "en"), default="it")
    parser.add_argument("--output", type=Path, default=OUT)
    options = parser.parse_args()
    lang = options.lang
    OUT = options.output.resolve()
    os.environ.setdefault("SOURCE_DATE_EPOCH", "946684800")
    os.environ.setdefault("FORCE_SOURCE_DATE", "1")
    OUT.mkdir(exist_ok=True, parents=True)
    family = apply()
    plt.rcParams["pgf.preamble"] += r"\pdfvariable suppressoptionalinfo 1023\relax"
    plt.rcParams.update(
        {
            "font.size": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": LINE,
            "axes.linewidth": 0.6,
            "pdf.fonttype": 42,
            "axes.axisbelow": True,
            "figure.facecolor": "none",
            "axes.facecolor": "none",
        }
    )
    receipt = {
        "font_family": family,
        "background": "transparent; intended paper #fff8e7",
        "figures": [lidar(lang), wind(lang), thermal(lang)],
    }
    (OUT / ("verification-en.json" if lang == "en" else "verification.json")).write_text(
        json.dumps(receipt, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
