"""Four bilingual report plates. Invoke with Python's -m option from Publications."""

from pathlib import Path
import argparse
import hashlib
import json
from datetime import datetime, timezone

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap, LogNorm
import numpy as np
from PIL import Image

from plot_typography import apply

if not __debug__:
    raise RuntimeError("Plots require enabled quality checks. Do not use python -O.")

PAPER = "#fff8e7"
INK = "#32271f"
SEPIA = "#6c5546"
BLUE = "#235879"
OCHRE = "#a35424"
GRID = "#d2c2aa"
SITES = (("ME00338", "Dego–Girini"), ("ME00200", "Cadibona"), ("ME00045", "Savona"))
MAPPING = (380, 501, 4855, 4985)


def read(path):
    return json.loads(path.read_bytes())


def save(fig, out, name):
    f = out / (name + ".pdf")
    fig.savefig(
        f,
        facecolor=PAPER,
        dpi=315,
        metadata={
            "Title": name,
            "Creator": "Simone Testino",
            "CreationDate": datetime(2026, 12, 17, 0, 0, tzinfo=timezone.utc),
        },
    )
    print(f.name, hashlib.sha256(f.read_bytes()).hexdigest())
    plt.close(fig)


def wind(data, out, it):
    fig, ax = plt.subplots(3, 2, figsize=(6.15, 3.54))
    fig.subplots_adjust(
        left=0.169, right=0.981, top=0.805, bottom=0.115, wspace=0.131, hspace=0.345
    )
    labels = (
        ["Anemometro", "WRF e stazioni", "ICON con memoria locale"]
        if it
        else ["Anemometer", "WRF and stations", "ICON with local history"]
    )
    style = [
        dict(color=INK, marker="o", ms=3.1, lw=0.82, zorder=6, markeredgewidth=0.4),
        dict(color=BLUE, lw=1.27, zorder=5),
        dict(color=OCHRE, lw=0.98, linestyle=(0, (3, 1.8)), zorder=4),
    ]
    handles = [Line2D([], [], **s) for s in style]
    fig.legend(
        handles,
        labels,
        ncol=3,
        loc="upper center",
        bbox_to_anchor=(0.50, 1.024),
        frameon=False,
        handlelength=2.2,
        fontsize=9,
    )
    direct = read(data.parent / "Assimilation" / "data" / "direct.json")
    panel = {r["utc"]: r["cases"] for r in direct}
    assert len(direct) == len(panel) == 24
    for j, (day, h0) in enumerate(((5, 2), (8, 5))):
        records, alt = (
            read(data / f"wind-{day}-{key}.json") for key in ("regional", "icon_levels")
        )
        assert [r["utc"] for r in records] == [r["utc"] for r in alt]
        hours = np.arange(h0, h0 + 12)
        for i, (code, site) in enumerate(SITES):
            pa = ax[i, j]
            obs = [r["withheld"][code]["observed"]["speed_m_s"] for r in records]
            baseline, control = (
                [r["withheld"][code]["projected"]["speed_m_s"] for r in t]
                for t in (records, alt)
            )
            raw, history = (
                [
                    np.linalg.norm(panel[r["utc"]][k]["after"]["stations"][i])
                    for r in records
                ]
                for k in ("P", "L")
            )
            np.testing.assert_allclose(raw, control, atol=2.0e-6, rtol=0)
            for k, vector in enumerate([obs, baseline, history]):
                assert min(vector) >= 0 and max(vector) <= 9
                pa.plot(hours, vector, **style[k])
            pa.set_xlim(h0 - 0.35, h0 + 11.35)
            pa.set_ylim(0, 9)
            pa.set_yticks([0, 4, 8])
            pa.tick_params(length=0, pad=3, labelsize=7.8)
            pa.set_xticks(hours[::2])
            pa.set_xticklabels([f"{x:02}" for x in hours[::2]])
            if i < 2:
                pa.tick_params(labelbottom=False)
            pa.grid(which="major", axis="y", color=GRID, linewidth=0.48)
            pa.spines[:].set_visible(False)
            if j == 0:
                pa.text(
                    -0.113,
                    0.54,
                    site,
                    transform=pa.transAxes,
                    ha="right",
                    va="center",
                    fontsize=8.65,
                    fontweight="bold",
                )
                pa.text(
                    -0.113,
                    0.23,
                    r"$\mathrm{m\,s^{-1}}$",
                    transform=pa.transAxes,
                    ha="right",
                    va="center",
                    fontsize=8,
                    color=SEPIA,
                )
            if i == 0:
                pa.set_title(
                    f"{day} " + ("dicembre" if it else "December") + " 2026",
                    fontweight="bold",
                    pad=5,
                    fontsize=9.6,
                )
    fig.text(
        0.576,
        0.015,
        "Inizio dell’intervallo orario (UTC)"
        if it
        else "Start of hourly interval (UTC)",
        fontsize=8.2,
        ha="center",
        color=SEPIA,
    )
    save(fig, out, "wind-hours-" + ("it" if it else "en"))


def axial_slice(field, xx, zz):
    """Sample y=0 per level, then interpolate vertically for illustration only."""
    from matplotlib.tri import LinearTriInterpolator, Triangulation

    x, y, z = field["xyz"].T.astype(float)
    native = np.unique(z)
    planes = native[: np.searchsorted(native, zz[-1]) + 1]
    result = []
    assert len(native) == 78
    for level in planes:
        keep = z == level
        grid = Triangulation(x[keep], y[keep])
        interp = LinearTriInterpolator(grid, field["fraction"][keep].astype(float))
        row = interp(xx, np.zeros_like(xx))
        assert not row.mask.any()
        result.append(row.filled())
    return np.array([np.interp(zz, planes, column) for column in np.array(result).T]).T


def jet(data, out, it):
    from matplotlib.patches import Rectangle

    # The left view is visual. The right view integrates native face fluxes.
    fig, ax = plt.subplots(
        2, 2, figsize=(6.15, 3.8), gridspec_kw={"width_ratios": [3.05, 1]}
    )
    fig.subplots_adjust(
        left=0.095, right=0.985, top=0.925, bottom=0.228, hspace=0.22, wspace=0.115
    )
    cm = LinearSegmentedColormap.from_list(
        "heated",
        ["#dfe3dd", "#80a9bf", "#376b8a", "#163852", "#ac612c", "#f1b645", "#fff1a7"],
        N=256,
    )
    norm = LogNorm(0.01, 100)
    xx = np.arange(-145, 240.25, 0.5)
    zz = np.arange(0.0, 180.25, 0.5)
    heights = []
    for i, w in enumerate((3, 6)):
        name = f"fine-800-{w}-damped"
        field = data / "fields" / f"{name}.npz"
        receipt = read(data / "nearfield" / f"{name}.json")
        final = receipt["records"][-1]
        assert receipt["passed"] and all(final["checks"].values())
        assert hashlib.sha256(field.read_bytes()).hexdigest() == receipt["field_sha256"]
        with np.load(field) as f:
            assert (
                f["iteration"].item() == 3200
                and len(f["xyz"]) == receipt["cells"] == 240464
            )
            values = 100 * axial_slice(f, xx, zz)
        vertical = final["plane"]
        z = np.array(vertical["height_m"])
        r = np.array(vertical["flux_fraction"])
        geometry = receipt["geometry"]
        lip = geometry["height_m"]
        assert np.all(np.diff(z) > 0) and r.min() >= 0 and np.abs(r.sum() - 1) < 1.0e-10
        assert np.sum(r[z > 180]) < 1e-8
        assert lip == 60 and vertical["plane_m"] == 150 and geometry["wind_m_s"] == w
        assert np.isclose(r @ z, vertical["mean_agl_m"], atol=1.0e-5)
        heights.append(z)
        left, right = ax[i]
        for a in ax[i]:
            a.set_ylim(0, 180)
            a.set_yticks([0, 60, 120, 180])
            a.tick_params(length=0, pad=2, labelsize=7.6)
            a.spines[:].set_visible(False)
            if i == 0:
                a.tick_params(labelbottom=False)
            a.axhline(lip, color=SEPIA, lw=0.58, ls=(0, (3, 3)), zorder=2.2)
            a.axhline(0, color=SEPIA, lw=0.85)
        left.set_xlim(-145, 240)
        left.set_xticks([-100, 0, 50, 100, 150, 200])
        left.set_ylabel("Quota (m)" if it else "Height (m)", fontsize=8.2, labelpad=1.5)
        left.text(
            0.014,
            0.854,
            "$" + str(w) + r"\,\mathrm{m\,s^{-1}}$",
            transform=left.transAxes,
            fontsize=9.0,
        )
        left.vlines(
            vertical["plane_m"],
            0,
            180,
            ls=(0, (1.8, 1.8)),
            color=INK,
            lw=0.78,
            zorder=3,
        )
        mask = values < 0.01
        halls = [(u, v, h) for u, v, y1, y2, h in geometry["halls_m"] if y1 <= 0 <= y2]
        rx = geometry["radius_m"]
        solids = halls + [(-rx, rx, lip)]
        for lo, hi, h in solids:
            mask |= (zz[:, None] < h) & (xx >= lo) & (xx <= hi)
            left.add_patch(
                Rectangle(
                    (lo, 0),
                    hi - lo,
                    h,
                    facecolor=SEPIA,
                    edgecolor=INK,
                    lw=0.35,
                    zorder=4,
                )
            )
        image = left.pcolormesh(
            xx,
            zz,
            np.ma.array(values, mask=mask),
            cmap=cm,
            norm=norm,
            shading="nearest",
            rasterized=True,
        )
        right.set_xlim(-4, 104)
        right.tick_params(labelleft=False)
        right.set_xticks([0, 50, 100])
        right.grid(axis="x", lw=0.48, color=GRID)
        right.step(
            np.r_[0, np.cumsum(r) * 100],
            np.r_[0, z],
            where="pre",
            color=BLUE,
            lw=1.25,
            zorder=3,
        )
        share = 100 * r[z < lip].sum()
        right.scatter(share, lip, s=18, color=OCHRE, zorder=4)
        label = f"{share:.1f}" + r"\,\%"
        if it:
            label = label.replace(".", "{,}")
        right.text(share + 5, lip - 18, "$" + label + "$", fontsize=8.7, color=OCHRE)
    np.testing.assert_array_equal(*heights)
    ax[0, 0].set_title(
        "Sezione assiale del getto" if it else "Axial jet section", fontsize=9.5, pad=5
    )
    ax[0, 1].set_title(r"$x=150\,\mathrm{m}$", fontsize=9.5, pad=5)
    ax[1, 0].set_xlabel(
        ("Distanza dal camino" if it else "Downwind distance") + r" $x$ (m)",
        fontsize=8.3,
        labelpad=2,
    )
    ax[1, 1].set_xlabel(
        ("Flusso cumulato" if it else "Cumulative flux") + r" $(\%)$",
        fontsize=8.3,
        labelpad=2,
    )
    cbar = fig.colorbar(
        image, cax=fig.add_axes([0.432, 0.042, 0.517, 0.028]), orientation="horizontal"
    )
    cbar.set_ticks([0.01, 0.1, 1, 10, 100])
    cbar.set_ticklabels(
        (["0,01", "0,1"] if it else ["0.01", "0.1"]) + ["1", "10", "100"]
    )
    cbar.ax.minorticks_off()
    cbar.ax.tick_params(labelsize=7.8, pad=2, length=0)
    cbar.outline.set_visible(False)
    fig.text(
        0.095,
        0.056,
        ("Frazione di gas marcato" if it else "Tagged gas fraction") + r" $(\%)$",
        fontsize=8.2,
        va="center",
    )
    save(fig, out, "jet-flow-" + ("it" if it else "en"))


def survey(data, out, it):
    """Distinguish lack of an eligible MASE cross-check from missing terrain."""
    from matplotlib.colors import ListedColormap, BoundaryNorm
    from matplotlib.patches import Rectangle

    area = data.parents[3] / "Publications/Report_Inputs"
    listing = read(area / "sources.json")["terrain"]
    edges = [-10, -5, -2, -1, -0.25, 0.25, 1, 2, 5, 10]
    colors = ListedColormap(
        [
            "#224865",
            "#406987",
            "#7294ab",
            "#adc6d0",
            PAPER,
            "#e1c7a2",
            "#c6a37b",
            "#a67b57",
            "#805638",
        ]
    )
    colors.set_under("#142e49")
    colors.set_over("#65412a")
    norm = BoundaryNorm(edges, colors.N)
    fig, ax = plt.subplots(
        2, 2, figsize=(6.15, 4.36), gridspec_kw={"height_ratios": [2.45, 1]}
    )
    fig.subplots_adjust(
        left=0.11, right=0.984, bottom=0.235, top=0.928, hspace=0.66, wspace=0.31
    )
    for i, sector in enumerate(("ferrania", "cengio")):
        item = listing[sector]
        path = area / item["file"]
        assert hashlib.sha256(path.read_bytes()).hexdigest() == item["sha256"]
        with Image.open(path) as frame:
            delta = np.array(frame, dtype=float)
            assert frame.size == (400, 400) and tuple(frame.tag_v2[33550])[:2] == (
                5.0,
                5.0,
            )
            delta[delta == float(frame.tag_v2[42113])] = np.nan
        blocks = delta.reshape(80, 5, 80, 5).transpose(0, 2, 1, 3).reshape(80, 80, 25)
        has = np.isfinite(blocks).all(2)
        represent = np.full((80, 80), np.nan)
        represent[has] = np.median(blocks[has], axis=1)
        vals = delta[np.isfinite(delta)]
        ref = item["statistics"]
        assert len(vals) == ref["complete_cells"]
        qs = np.percentile(vals, [5, 50, 95])
        rms = np.sqrt(np.mean(vals**2))
        np.testing.assert_allclose(
            qs, [ref[k] for k in ("p05_m", "median_m", "p95_m")], atol=2e-5
        )
        assert abs(rms - ref["rmse_m"]) < 2e-5
        a = ax[0, i]
        a.add_patch(
            Rectangle(
                (0, 0),
                2,
                2,
                facecolor="#f6efdb",
                edgecolor="#d6c6ae",
                hatch="///",
                linewidth=0,
                zorder=-1,
            )
        )
        pic = a.pcolormesh(
            np.linspace(0, 2, 81),
            np.linspace(0, 2, 81),
            np.flipud(represent),
            cmap=colors,
            norm=norm,
            shading="flat",
            edgecolors="none",
        )
        a.set(
            aspect="equal", xlim=(0, 2), ylim=(0, 2), xticks=[0, 1, 2], yticks=[0, 1, 2]
        )
        if i:
            assert not has[7:31, 18:76].any()
            msg = (
                "Confronto MASE\nnon disponibile"
                if it
                else "No eligible\nMASE comparison"
            )
            a.text(
                1.192,
                1.47,
                msg,
                ha="center",
                va="center",
                fontsize=8,
                color=INK,
                bbox=dict(boxstyle="square,pad=.24", ec="none", fc="#f6efdb"),
            )
        for b in ax[:, i]:
            b.tick_params(length=2, width=0.43, pad=2, labelsize=7.65)
            b.spines[:].set_edgecolor(SEPIA)
        a.set_xlabel("Est (km)" if it else "East (km)", labelpad=1.5, fontsize=8.15)
        if i == 0:
            a.set_ylabel("Nord (km)" if it else "North (km)", fontsize=8.15, labelpad=1)

        def fmt(x, p=2):
            s = f"{x:.{p}f}"
            return s.replace(".", ",") if it else s

        a.set_title(
            ("A" if not i else "B") + r"\enspace " + sector.title(),
            loc="left",
            pad=5,
            fontsize=9.6,
        )
        a.text(
            1,
            1.025,
            fmt(100 * len(vals) / delta.size, 1) + r"\%",
            ha="right",
            va="bottom",
            transform=a.transAxes,
            fontsize=8.3,
            color=SEPIA,
        )
        b = ax[1, i]
        ordered = np.sort(vals)
        y = np.arange(1, len(vals) + 1) / len(vals) * 100
        b.plot(ordered, y, color=BLUE if i else OCHRE, lw=1.3)
        b.axvline(0, color=GRID, lw=0.6)
        b.plot(qs, [5, 50, 95], "o", ms=2.7, color=INK)
        b.set(
            xlim=(-15, 15),
            ylim=(0, 100),
            yticks=[0, 50, 100],
            xticks=[-15, -10, -5, 0, 5, 10, 15],
        )
        b.grid(axis="y", color=GRID, lw=0.5, alpha=0.7)
        b.set_xlabel(
            "Differenza di quota (m)" if it else "Height difference (m)",
            fontsize=8.3,
            labelpad=1.5,
        )
        if i == 0:
            b.set_ylabel(
                r"Cumulata (\%)" if it else r"Cumulative (\%)",
                fontsize=8.15,
                labelpad=1,
            )
        b.set_title(
            ("Mediana " if it else "Median ")
            + fmt(qs[1])
            + r" m \quad RMS "
            + fmt(rms)
            + " m",
            fontsize=8.6,
            pad=4,
        )
    bar = fig.colorbar(
        pic,
        cax=fig.add_axes([0.171, 0.051, 0.723, 0.023]),
        orientation="horizontal",
        ticks=[-10, -5, -2, -1, -0.25, 0.25, 1, 2, 5, 10],
        extend="both",
        spacing="uniform",
    )
    bar.ax.set_xticklabels(
        [
            "$-" + fmt(abs(k), 2 if abs(k) < 1 else 0) + "$"
            if k < 0
            else fmt(k, 2 if k < 1 else 0)
            for k in edges
        ]
    )
    bar.outline.set_visible(False)
    bar.ax.tick_params(labelsize=7.45, pad=2, length=1)
    fig.text(
        0.53,
        0.097,
        (
            "MASE PST meno DTM regionale (m)"
            if it
            else "MASE PST minus regional DTM (m)"
        ),
        ha="center",
        fontsize=8.6,
    )
    save(fig, out, "survey-" + ("it" if it else "en"))


def plume(data, coast, out, it):
    with np.load(data / "columns.npz") as source:
        values = {k: source[k].astype(float) for k in source.files}
    with np.load(coast / "mesh.npz") as m:
        ground = m["ground_m"]
        z = 0.25 * (
            ground[1:, 1:] + ground[1:, :-1] + ground[:-1, 1:] + ground[:-1, :-1]
        )
        x, y = m["x_m"] / 1000, m["y_m"] / 1000
    mask_path = coast / "marine-mask.png"
    receipt = read(coast / "marine-mask.json")
    assert hashlib.sha256(mask_path.read_bytes()).hexdigest() == receipt["sha256"]
    mask = np.asarray(Image.open(mask_path).convert("L"))[::-1] / 255.0
    sea = mask.reshape(650, 5, 605, 5).mean((1, 3))
    saved = read(data / "stations.json")["sites"]
    points = [s for s in saved if "Istituto" in s["name"] or s["name"] == "Mazzucca"]
    assert len(points) == 2
    ramp = LinearSegmentedColormap.from_list(
        "tracer",
        ["#c4d2d7", "#81acc2", "#316586", "#173753", "#c1702f", "#f3ba42", "#fff2a1"],
        N=256,
    )
    norm = LogNorm(0.015, 125)
    fig, ax = plt.subplots(2, 2, figsize=(6.02, 6.20))
    fig.subplots_adjust(
        left=0.103, right=0.913, top=0.935, bottom=0.107, hspace=0.055, wspace=0.047
    )
    for i, (day, h1) in enumerate(((5, 14), (8, 17))):
        for j, site in enumerate(("ferrania", "cengio")):
            pa = ax[i, j]
            key = f"{day}-{site}-tag-60"
            record = read(data / "runs" / (key + ".json"))
            source = np.array(record["source_xy_m"]) / 1000
            values2 = values[key]
            assert values2.max() <= 125
            total = record["hours"][-1]["budget"]["final_s"]
            np.testing.assert_allclose(values2.sum(), total, rtol=1.0e-7)
            pa.set_facecolor(PAPER)
            pa.contour(
                x,
                y,
                z,
                levels=[250, 500, 750, 1000, 1250, 1500],
                colors=[GRID],
                linewidths=0.22,
                zorder=1,
            )
            pa.contourf(
                sea,
                origin="lower",
                extent=MAPPING,
                levels=[0.48, 1.01],
                colors=["#e6e9e2"],
                zorder=2,
            )
            pic = pa.imshow(
                np.ma.masked_less(values2, 0.015),
                extent=MAPPING,
                interpolation="nearest",
                origin="lower",
                norm=norm,
                cmap=ramp,
                zorder=3,
            )
            pa.contour(
                sea,
                origin="lower",
                extent=MAPPING,
                levels=[0.48],
                colors=[INK],
                linewidths=0.48,
                zorder=4,
            )
            for s in points:
                pt = np.array(s["main"]["utm_m"]) / 1000
                pa.plot(*pt, ms=4.4, marker="o", mec=INK, mfc=PAPER, mew=0.85, zorder=6)
            pa.plot(
                *source, ms=7, marker="*", mec=INK, mfc="#ffcd68", mew=0.7, zorder=7
            )
            pa.text(
                0.953,
                0.95,
                ("N"),
                transform=pa.transAxes,
                fontsize=7.5,
                fontweight="bold",
                ha="center",
                va="center",
                zorder=8,
                bbox=dict(fc=PAPER, ec="none", alpha=0.92, pad=1),
            )
            pa.plot(
                [386, 406],
                [4861, 4861],
                lw=1.65,
                color=INK,
                zorder=7,
                solid_capstyle="butt",
            )
            pa.text(
                396,
                4862.5,
                "20 km",
                ha="center",
                fontsize=7.6,
                zorder=8,
                bbox=dict(fc=PAPER, ec="none", alpha=0.9, pad=1),
            )
            if i == 0:
                pa.set_title(site.title(), fontsize=10, fontweight="bold", pad=5)
            if j == 0:
                pa.set_ylabel(
                    f"{day} "
                    + ("dicembre" if it else "December")
                    + f" 2026   ·   {h1}:00 UTC",
                    fontsize=9.3,
                    labelpad=9,
                )
            pa.set_xlim(MAPPING[:2])
            pa.set_ylim(MAPPING[2:])
            pa.set_xticks([])
            pa.set_yticks([])
            pa.spines[:].set_edgecolor("#ae9779")
    bar = fig.colorbar(
        pic,
        orientation="horizontal",
        cax=fig.add_axes([0.13, 0.061, 0.752, 0.019]),
        ticks=[0.02, 0.1, 0.5, 2, 10, 50, 100],
    )
    local = (
        ["0,02", "0,1", "0,5", "2", "10", "50", "100"]
        if it
        else ["0.02", "0.1", "0.5", "2", "10", "50", "100"]
    )
    bar.ax.set_xticklabels(local)
    bar.ax.tick_params(which="minor", length=0)
    bar.ax.tick_params(which="major", width=0.42, length=2.5, pad=2, labelsize=7.8)
    bar.outline.set_linewidth(0.45)
    fig.text(
        0.505,
        0.004,
        (
            "Massa in colonna per una sorgente di "
            if it
            else "Column mass for a release of "
        )
        + r"$1\,\mathrm{g\,s^{-1}}$    $(\mathrm{g\,km^{-2}})$",
        ha="center",
        va="bottom",
        fontsize=8.5,
    )
    save(fig, out, "columns-12h-" + ("it" if it else "en"))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    arg = argparse.ArgumentParser(description=__doc__)
    for key in ("data", "coast", "out"):
        arg.add_argument(key, type=Path)
    a = arg.parse_args()
    apply()
    # The PDF backend must embed Latin Modern Type 1 via the TeX map. Passing
    # an OpenType CFF font through Matplotlib's TrueType route is not portable.
    plt.rcParams.update(
        {
            "text.usetex": True,
            "font.serif": ["Computer Modern Roman"],
            "text.latex.preamble": r"\usepackage[T1]{fontenc}\usepackage{lmodern}",
            "font.size": 9,
            "text.color": INK,
            "axes.facecolor": PAPER,
            "xtick.color": INK,
            "ytick.color": INK,
            "axes.labelcolor": INK,
            "axes.linewidth": 0.45,
        }
    )
    a.out.mkdir(exist_ok=True, parents=True)
    for it in (True, False):
        survey(a.data, a.out, it)
        wind(a.data, a.out, it)
        jet(a.data, a.out, it)
        plume(a.data, a.coast, a.out, it)
