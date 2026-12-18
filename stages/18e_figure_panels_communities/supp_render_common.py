"""Shared matplotlib setup of the Supplementary Methods panels of stage 18e (supp_regulator_similarity
and supp_annotator).

Code from the figure scripts of the paper: planning/methods_supp_2026-10-25/scripts/render_common.py
(see src/tgrn_paper/NOTICE), the same copy as stages/18d_figure_panels_methods/render_common.py.
Arial everywhere (text and mathtext, TrueType embedding). The panels are drawn at their final size in
mm, so every font size here is the printed size. The constants, mpl() and Panel are unchanged, except
that Panel has no save(): the panel module writes the files.
"""
from __future__ import annotations

from tgrn_paper.figures.fonts import setup_matplotlib

MM = 1 / 25.4
FS = 6.0        # base text
FS_S = 5.0      # smallest text (ticks of dense panels, notes)
FS_T = 6.5      # panel titles

PHASE_COL = {"G1a": "#4a3aa7", "G1b": "#2a78d6", "S": "#1baf7a", "M": "#eda100", "C": "#e34948"}
PHASE_TXT = {"G1a": "#ffffff", "G1b": "#ffffff", "S": "#ffffff", "M": "#1a1a1a", "C": "#ffffff"}
PHASES5 = [("G1a", 0.0, 1.6), ("G1b", 1.6, 3.7), ("S", 3.7, 4.9), ("M", 4.9, 5.6), ("C", 5.6, 6.0)]
ACT, REP = "#2171b5", "#cb181d"          # KD down / activation; KD up / repression
ACT_T, REP_T = "#c6dbef", "#fcbba1"
PARETO = "#c4501a"
C_TEXT, C_MUTED, C_GRAY, C_LIGHT = "#1a1a1a", "#5f5e5a", "#a3a19b", "#d9d8d4"
C_THR = "#c62828"
KD_LINE = "#2a6fb0"                        # SM3 density figures (KD line), kept for consistency with sm3_1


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


class Panel:
    """Figure of w x h mm with axes placed in mm from the top-left corner."""

    def __init__(self, plt, w, h):
        self.plt, self.w, self.h = plt, w, h
        self.fig = plt.figure(figsize=(w * MM, h * MM))

    def ax(self, x, y, w, h, **kw):
        return self.fig.add_axes([x / self.w, 1 - (y + h) / self.h, w / self.w, h / self.h], **kw)

    def text(self, x, y, s, **kw):
        kw.setdefault("va", "top")
        kw.setdefault("ha", "left")
        return self.fig.text(x / self.w, 1 - y / self.h, s, **kw)


def phase_strip(ax, y0, y1, labels=True, fs=5.0, x_of=lambda t: t):
    from matplotlib.patches import Rectangle
    for ph, a, b in PHASES5:
        xa, xb = x_of(a), x_of(b)
        ax.add_patch(Rectangle((xa, y0), xb - xa, y1 - y0, fc=PHASE_COL[ph], ec="none", clip_on=False, zorder=3))
        if labels:
            ax.text((xa + xb) / 2, (y0 + y1) / 2, ph, ha="center", va="center", fontsize=fs, fontweight="bold",
                    color=PHASE_TXT[ph], clip_on=False, zorder=4)


def fmt(x):
    return f"{int(round(x)):,}"
