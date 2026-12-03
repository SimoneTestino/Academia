"""Use the same Latin Modern Roman family as the scientific LaTeX documents."""

from functools import lru_cache
from pathlib import Path
import subprocess


@lru_cache(maxsize=4)
def font_file(weight="regular"):
    path = Path(
        subprocess.check_output(
            ["kpsewhich", f"lmroman10-{weight}.otf"], text=True
        ).strip()
    )
    if not path.is_file():
        raise FileNotFoundError(
            f"Install the Latin Modern fonts from TeX Live: lmroman10-{weight}.otf"
        )
    return path


def apply():
    from matplotlib import font_manager, rcParams

    regular = font_file()
    for weight in ("regular", "bold", "italic", "bolditalic"):
        font_manager.fontManager.addfont(font_file(weight))
    family = font_manager.FontProperties(fname=regular).get_name()
    rcParams.update(
        {
            "font.family": "serif",
            "font.serif": [family],
            "mathtext.fontset": "cm",
            "axes.unicode_minus": False,
            "pgf.texsystem": "lualatex",
            "pgf.rcfonts": False,
            "pgf.preamble": r"\usepackage{lmodern}\usepackage{fontspec}\setmainfont{Latin Modern Roman}",
            "text.color": "#332c27",
            "axes.labelcolor": "#332c27",
            "xtick.color": "#332c27",
            "ytick.color": "#332c27",
        }
    )
    return family
