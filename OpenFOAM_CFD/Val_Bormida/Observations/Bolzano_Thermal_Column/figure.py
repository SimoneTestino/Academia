"""Render held-out atmospheric profiles and individual-time forecast errors."""

from pathlib import Path
import argparse
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("runs", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    fontroot = Path(matplotlib.get_data_path()) / "fonts/ttf"
    font_manager.fontManager.addfont(fontroot / "cmr10.ttf")
    plt.rcParams.update(
        {
            "font.family": "cmr10",
            "font.size": 11,
            "mathtext.fontset": "cm",
            "axes.unicode_minus": False,
            "axes.formatter.use_mathtext": True,
            "pdf.fonttype": 42,
            "axes.prop_cycle": matplotlib.cycler(
                color=["#224c41", "#78462e", "#3d405e"]
            ),
        }
    )
    a.out.mkdir(exist_ok=True, parents=True)
    for lang in ("it", "en"):
        it = lang == "it"
        fig, axes = plt.subplots(
            2,
            2,
            figsize=(8.8, 6.8),
            layout="constrained",
            gridspec_kw={"width_ratios": [1.05, 1]},
        )
        for row, (phase, clock) in enumerate(
            (("morning", "08:00"), ("afternoon", "14:10"))
        ):
            data = np.load(a.runs / phase / "held_out.npz")
            h = data["heights_m_ASL"]
            obs = data["observed_C"]
            pred = data["forecast_C"]
            baseline = data["persistence_C"]
            ax, err = axes[row]
            title = (("Mattina", "Pomeriggio") if it else ("Morning", "Afternoon"))[row]
            ax.plot(obs[-1], h, "o-", ms=3, label="MTP")
            ax.plot(pred[-1], h, "-", lw=2, label="OpenFOAM")
            ax.plot(
                baseline[-1],
                h,
                "--",
                lw=1.5,
                label="Persistenza" if it else "Persistence",
            )
            ax.set(
                xlabel=(
                    r"Temperatura ($^\circ$C)" if it else r"Temperature ($^\circ$C)"
                ),
                ylabel=("Quota s.l.m. (m)" if it else "Height a.s.l. (m)"),
                title=title + "  " + clock + " CET",
                xlim=(0, 12),
            )
            for vals, label, style, color in (
                (pred, "OpenFOAM", "-", "#78462e"),
                (baseline, "Persistenza" if it else "Persistence", "--", "#3d405e"),
            ):
                err.plot(
                    data["elapsed_s"] / 60,
                    np.sqrt(np.mean((vals - obs) ** 2, axis=1)),
                    style,
                    color=color,
                    label=label,
                    lw=2,
                )
            err.set(
                xlabel="Minuti dal profilo iniziale"
                if it
                else "Minutes from the initial profile",
                ylabel=r"RMSE ($^\circ$C)",
                title="19 quote interne" if it else "19 interior levels",
                xlim=(0, 95),
                ylim=(0, 1.5),
            )
            for panel in (ax, err):
                panel.grid(alpha=0.22)
                panel.spines[["top", "right"]].set_visible(False)
            if row == 0:
                ax.legend(frameon=False, fontsize=9)
        fig.savefig(a.out / f"thermal-column-{lang}.png", dpi=180, facecolor="white")
        fig.savefig(a.out / f"thermal-column-{lang}.pdf", facecolor="white")
        plt.close(fig)


if __name__ == "__main__":
    main()
