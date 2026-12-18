"""Style of the matplotlib items of supp_clustering (layer-distance-distributions,
ensemble-clustering-commitment, community-profile-timing).

Code from the figure scripts of the paper: the style part of supp/scripts/sm67_common.py (see
NOTICE.txt of this stage). The colors, the figure width and the rcParams are unchanged. The fonts come
from tgrn_paper.figures.fonts (setup_matplotlib), and the style is applied by setup(), at the start of
each figure, not at import.
"""
from __future__ import annotations

from tgrn_paper.figures.fonts import setup_matplotlib

COL_TEXT = "#222222"
COL_MUTED = "#666666"
FIG_W = 7.2                    # full page width (in)

RC = {
    "font.size": 6.5, "axes.titlesize": 6.8, "axes.labelsize": 6.5,
    "xtick.labelsize": 6, "ytick.labelsize": 6, "legend.fontsize": 6,
    "axes.titleweight": "normal",
    "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.minor.width": 0.4, "ytick.minor.width": 0.4,
    "xtick.major.size": 2, "ytick.major.size": 2, "xtick.minor.size": 1.2, "ytick.minor.size": 1.2,
    "xtick.major.pad": 1.5, "ytick.major.pad": 1.5,
    "axes.edgecolor": COL_TEXT, "text.color": COL_TEXT, "axes.labelcolor": COL_TEXT,
    "xtick.color": COL_TEXT, "ytick.color": COL_TEXT,
    "axes.labelpad": 2.0, "axes.titlepad": 3.0,
    "legend.frameon": False, "legend.handlelength": 1.2, "legend.borderaxespad": 0.2,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.facecolor": "white", "axes.facecolor": "white",
}


def setup():
    """The font and the style of these figures. Returns pyplot."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    setup_matplotlib(RC)
    return plt
