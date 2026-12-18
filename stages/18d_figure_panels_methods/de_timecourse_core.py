"""Shared style of the time-course DE panels.

Code from the figure scripts of the paper: supp/scripts/de_timecourse_core.py (see
src/tgrn_paper/NOTICE). Only the parts that stage 18d uses are kept: the constants, the style
(setup_mpl), the panel letter, fmt, and the counts of DEGs per window (window_counts). letter() draws nothing when LETTERS is False. The page layout
adds the panel letters.
"""
from __future__ import annotations

import re

import pandas as pd

from tgrn_paper import de_criteria as DEC
from tgrn_paper.figures.fonts import setup_matplotlib

ANNOT = "nodupsPureCCA"
EX_DATASET = "AP2XII-8_RH.KD.2h"
EX_FACTOR = "AP2XII-8"
LETTERS = True                 # panel letters of the original figure (False for the panels)

# ---- style ------------------------------------------------------------------
UP = "#cb181d"            # up in KD  = repression (scripts/de_palette.py REP)
DOWN = "#2171b5"          # down in KD = activation (scripts/de_palette.py ACT)
COL_KD = "#2a6fb0"        # KD line/marker color of the density figures (Fig2D)
COL_WT = "#3a3a3a"
COL_TEXT = "#1a1a1a"
COL_MUTED = "#555555"
COL_NS = "#c4c4c4"
PHASE_COL = {"G1a": "#4a3aa7", "G1b": "#2a78d6", "S": "#1baf7a", "M": "#eda100", "C": "#e34948"}
PHASE_TXT = {"G1a": "#ffffff", "G1b": "#ffffff", "S": "#ffffff", "M": "#1a1a1a", "C": "#ffffff"}
PHASES5 = [("G1a", 0.0, 1.6), ("G1b", 1.6, 3.7), ("S", 3.7, 4.9), ("M", 4.9, 5.6), ("C", 5.6, 6.0)]
PHASES4 = [("G1a", 0.0, 1.6), ("G1b", 1.6, 3.7), ("S", 3.7, 4.9), ("M/C", 4.9, 6.0)]
REP_COL = ["#E69F00", "#56B4E9", "#009E73", "#CC79A7", "#6b6b6b"]   # five pseudo-replicates
FS = 6.0
FS_LETTER = 8.0
DPI = 300


def setup_mpl():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    setup_matplotlib({
        "font.size": FS, "axes.titlesize": FS, "axes.labelsize": FS, "xtick.labelsize": FS,
        "ytick.labelsize": FS, "legend.fontsize": FS, "axes.linewidth": 0.5,
        "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2.0,
        "ytick.major.size": 2.0, "xtick.minor.width": 0.4, "ytick.minor.width": 0.4,
        "xtick.minor.size": 1.2, "ytick.minor.size": 1.2, "xtick.major.pad": 1.5, "ytick.major.pad": 1.5,
        "axes.labelpad": 2.0, "axes.edgecolor": "#444444", "axes.labelcolor": COL_TEXT,
        "xtick.color": "#444444", "ytick.color": "#444444", "text.color": COL_TEXT,
        "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
        "figure.facecolor": "white", "axes.facecolor": "white",
        "savefig.facecolor": "white", "lines.linewidth": 0.8, "patch.linewidth": 0.5,
    })
    return plt


def letter(fig, ax, s, dx_pt=-14, dy_pt=4, size=None, box=False):
    """Capital panel letter at the top-left corner of ax (offset in points).

    size/box: larger letter on a white box, for figures whose artwork also carries capital letters
    (phase-strip labels G1a/G1b/S/M/C, layer letters)."""
    if not LETTERS:
        return
    from matplotlib.transforms import ScaledTranslation
    tr = ax.transAxes + ScaledTranslation(dx_pt / 72, dy_pt / 72, fig.dpi_scale_trans)
    ax.text(0, 1, s.upper(), transform=tr, fontsize=size or FS_LETTER, fontweight="bold", ha="left", va="bottom",
            bbox=dict(boxstyle="square,pad=0.18", fc="white", ec="none") if box else None)


def fmt(n):
    return f"{int(n):,}"


# ---- delivered tables -------------------------------------------------------
FDR_TC = DEC.FDR_MAX

_WIN = re.compile(r"^(interval_\d):(\d{3})m_to_(\d{3})m\|KD_vs_WT$")


def window_info(contrast):
    m = _WIN.match(contrast)
    s, a, b = m.group(1), int(m.group(2)), int(m.group(3))
    bb = b if b > a else b + 360
    center = ((a + bb) / 2) % 360 / 60
    return dict(window_set=int(s.split("_")[1]), start_min=a, end_min=b, center_h=round(center, 4))


def phase4(t):
    for name, a, b in PHASES4:
        if a <= t < b:
            return name
    raise ValueError(t)


def tc_deg(d):
    return DEC.de_mask(d)


def bulk_deg(d):
    """Same definition as tc_deg (one DE definition, scripts/de_criteria.py)."""
    return DEC.de_mask(d)


def window_counts(t):
    """Per window: tested, FDR < 0.05, DEGs up/down (time-course DEG definition)."""
    t = t.assign(deg=tc_deg(t))
    rows = []
    for c, g in t.groupby("contrast"):
        info = window_info(c)
        rows.append(dict(contrast=c, **info, phase=phase4(info["center_h"]), n_tested=len(g),
                         n_fdr05=int((g.p_adj < FDR_TC).sum()),
                         n_up=int((g.deg & (g.Qbar > 0)).sum()), n_down=int((g.deg & (g.Qbar < 0)).sum()),
                         median_between_share=float(g.V_between_frac.median())))
    return pd.DataFrame(rows).sort_values("center_h").reset_index(drop=True)
