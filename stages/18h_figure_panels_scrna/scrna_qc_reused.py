"""The condensed page of figure supp_scrna_qc (one matplotlib figure of 174 x 94.8 mm with the panels A to D).

Origin: the figure scripts of the paper (see src/tgrn_paper/NOTICE):
- mpl() and its constants: planning/methods_supp_2026-10-25/scripts/render_common.py.
- setup() and build_scrna_qc(): planning/methods_supp_2026-10-25/scripts/render_reused.py.
Changes:
- mpl() uses tgrn_paper.figures.fonts.setup_matplotlib in place of setup_matplotlib of
  scripts/fig_fonts.py (the same font settings, see the NOTES of stage 18d).
- build_scrna_qc() takes the tables of the panels (a dict, see fig_scrna_qc.py) and gives them to
  the drawing functions. It returns the figure and the letter positions. It writes no file: the
  original saved the figure as _build/scrna_qc_condensed.pdf (dpi 600) and the letters as
  _build/scrna_qc_condensed.json.
The layout values and the calls are unchanged.
"""
from __future__ import annotations

from tgrn_paper.figures.fonts import setup_matplotlib

import scrna_qc_rerenders as RR

# render_common.py
FS = 6.0        # base text
FS_S = 5.0      # smallest text (ticks of dense panels, notes)
FS_T = 6.5      # panel titles
C_TEXT = "#1a1a1a"
Q = RR.Q


def mpl():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    setup_matplotlib({
        "font.size": FS, "axes.titlesize": FS_T, "axes.labelsize": FS, "xtick.labelsize": 5.5,
        "ytick.labelsize": 5.5, "legend.fontsize": FS, "axes.linewidth": 0.5, "xtick.major.width": 0.5,
        "ytick.major.width": 0.5, "xtick.minor.width": 0.4, "ytick.minor.width": 0.4, "xtick.major.size": 2.0,
        "ytick.major.size": 2.0, "xtick.minor.size": 1.1, "ytick.minor.size": 1.1, "xtick.major.pad": 1.2,
        "ytick.major.pad": 1.2, "axes.labelpad": 1.5, "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#444", "text.color": C_TEXT, "axes.labelcolor": C_TEXT, "xtick.color": "#444",
        "ytick.color": "#444", "legend.frameon": False, "axes.titleweight": "bold", "axes.titlelocation": "left",
        "axes.titlepad": 2.0, "savefig.dpi": 600, "legend.handlelength": 1.3, "legend.borderaxespad": 0.2,
    })
    return plt


# render_reused.py
def setup():
    plt = mpl()
    plt.rcParams.update({
        "font.size": RR.FS, "axes.titlesize": RR.FS, "axes.labelsize": RR.FS, "xtick.labelsize": RR.FS_S,
        "ytick.labelsize": RR.FS_S, "legend.fontsize": RR.FS, "axes.linewidth": 0.45, "xtick.major.width": 0.45,
        "ytick.major.width": 0.45, "xtick.major.size": 1.8, "ytick.major.size": 1.8, "xtick.major.pad": 1.0,
        "ytick.major.pad": 1.0, "axes.labelpad": 1.0, "text.color": Q.C_TEXT, "axes.labelcolor": Q.C_TEXT,
        "axes.titleweight": "bold", "axes.titlelocation": "left", "axes.titlepad": 1.5,
    })
    return plt


def build_scrna_qc(t: dict):
    """t: filter_counts, feature_space_wt, mixture_barcodes, mixture_components, mixture_summary,
    doublet_score_hist, doublet_summary (the tables as the original read them)."""
    plt = setup()
    W = 174.0
    WR = W - 1.2
    yA, yB = 0.0, 29.0
    yKey = yB + 35.2
    yD = yKey + 5.0
    H = yD + 25.6
    P = RR.Page(plt, W, H)
    RR.s4_funnel(P, yA + 1.0, t["filter_counts"])
    xB, aw, ah = 11.0, 23.0, 23.0
    xe = RR.s4_feature_space(P, xB, yB + 5.6, aw, ah, t["feature_space_wt"])
    xC = xe + 15.5
    gapC = 3.0
    awC = (WR - xC - 2 * gapC) / 3
    RR.s4_mixture(P, xC, yB + 5.6, awC, ah, gapC, t["mixture_barcodes"], t["mixture_components"],
                  t["mixture_summary"])
    RR.outcome_key(P, 4.0, yKey)
    RR.s4_doublets(P, 4.0, yD, WR - 4.0, 13.5, t["doublet_score_hist"], t["doublet_summary"])
    letters = {"A": (0.0, yA), "B": (0.0, yB), "C": (xC - 11.0, yB), "D": (0.0, yD)}
    return P.fig, {"width_mm": W, "height_mm": H, "letters": letters}
