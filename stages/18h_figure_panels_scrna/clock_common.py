"""Shared constants, style and helpers of the cell-cycle clock figures (supp_clock).

Code from the figure scripts of the paper: supp/scripts/sm2clock_common.py (see src/tgrn_paper/NOTICE).
The constants, the style (mpl_setup) and the drawing helpers are unchanged. The changes:

- No paths to other folders. The inputs are in data/ (see INPUTS below).
- mpl_setup() takes the fonts from tgrn_paper.figures.fonts.setup_matplotlib. That function resets
  matplotlib to its defaults first, as the start of a new process of the original build did.
- panel_letter() draws nothing when LETTERS is False. The page layout adds the panel letters.
- Removed: the loaders of the clock rerun, raw2pt(), pt2h() and density(). The rerun and the map from
  pseudotime to hours (sclab) are not in this repository. The placed panels do not need them.
- New: read_csv(), the CSV reader of the inputs (legacy_csv, as pandas 3.0 read the numbers).
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

import legacy_csv
from tgrn_paper.figures.fonts import setup_matplotlib

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
INPUTS = DATA / "supp_figures" / "supp_clock"          # fixed inputs (extract_clock.py)
ANNOT_DIR = DATA / "scrna" / "annotations"
REF_TABLE = INPUTS / "RH_221220.WT.filtered10.metadata.pureCCA.csv.gz"   # stored reference table (6,985 WT cells)
ANNOT = "nodupsPureCCA"                                                  # stored per-cell annotation variant
LETTERS = True                 # panel letters of the original figure (False for the panels)

WT = "RH_221220.WT"
KD = "AP2XII-8_RH.KD.2h"
KD_LABEL = "AP2XII-8"


def annot_path(sample):
    return ANNOT_DIR / f"{sample}.filtered10.annotations.{ANNOT}.csv.gz"


T = 6.0
SNR_MIN = 0.75
TE_MAX = 0.25
PHASES = ["G1a", "G1b", "S", "M", "C"]
CC = pd.CategoricalDtype(PHASES, ordered=True)

# Fig 1 palettes / boundaries (as in build_factor_expr_profile.py and de_timecourse_core.py)
PHASE_COL = {"G1a": "#4a3aa7", "G1b": "#2a78d6", "S": "#1baf7a", "M": "#eda100", "C": "#e34948"}
PHASE_TXT = {"G1a": "#ffffff", "G1b": "#ffffff", "S": "#ffffff", "M": "#1a1a1a", "C": "#ffffff"}
PHASES5 = [("G1a", 0.0, 1.6), ("G1b", 1.6, 3.7), ("S", 3.7, 4.9), ("M", 4.9, 5.6), ("C", 5.6, 6.0)]

C_TEXT = "#1a1a1a"
C_MUTED = "#5f5e5a"
C_KEEP = "#2a78d6"      # retained / kept component (blue of the SM1 figures)
C_DROP = "#a3a19b"      # dropped component / gray
C_LIGHT = "#d9d8d4"     # background cells
C_THR = "#c62828"       # thresholds
C_MED = "#eb6834"       # sliding median / tested bins (orange)
C_FIT = "#1a1a1a"       # fitted curve
C_WT = "#4d4d4d"        # WT library
C_KD = "#e08a1e"        # AP2XII-8 library
CMAP_TIME = "viridis"
LS_THR = (0, (3, 2))

MM = 1 / 25.4


def read_csv(path, index_col=None, **kw) -> pd.DataFrame:
    """read_csv with the float columns parsed as pandas 3.0 parsed them (legacy_csv). index_col: the
    name or position of the index column, set after the read."""
    df = legacy_csv.read_csv(path, **kw)
    if index_col is not None:
        df = df.set_index(df.columns[index_col] if isinstance(index_col, int) else index_col)
    return df


def mpl_setup():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    setup_matplotlib({                 # Arial text + mathtext, TrueType embedding, SVG text as text
        "font.size": 6.5, "axes.titlesize": 7, "axes.labelsize": 6.5, "xtick.labelsize": 6, "ytick.labelsize": 6,
        "legend.fontsize": 6, "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
        "xtick.minor.width": 0.4, "ytick.minor.width": 0.4,
        "xtick.major.size": 2.2, "ytick.major.size": 2.2, "xtick.minor.size": 1.2, "ytick.minor.size": 1.2,
        "xtick.major.pad": 1.5, "ytick.major.pad": 1.5,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#444", "text.color": C_TEXT,
        "axes.labelcolor": C_TEXT, "xtick.color": "#444", "ytick.color": "#444", "legend.frameon": False,
        "savefig.dpi": 600, "axes.titleweight": "bold", "axes.titlelocation": "left",
    })
    return plt


def panel_letter(fig, x, y, s, size=8.5, box=False):
    """Bold capital panel letter at figure coordinates (x, y).

    size/box: larger letter on a white box, for figures whose artwork also carries capital letters
    (phase-strip labels G1a/G1b/S/M/C)."""
    if not LETTERS:
        return
    fig.text(x, y, s.upper(), fontsize=size, fontweight="bold", ha="left", va="top",
             bbox=dict(boxstyle="square,pad=0.18", fc="white", ec="none") if box else None)


def fmt_n(x):
    return f"{int(round(x)):,}"


def cdiff(a, b, period=T):
    """Signed circular difference a - b in (-period/2, period/2]."""
    return (np.asarray(a) - np.asarray(b) + period / 2) % period - period / 2


def phase_strip(ax, y0, y1, labels=True, fs=5.5, phases=PHASES5):
    from matplotlib.patches import Rectangle
    for ph, a, b in phases:
        ax.add_patch(Rectangle((a, y0), b - a, y1 - y0, facecolor=PHASE_COL[ph], edgecolor="none", clip_on=False,
                               zorder=3))
        if labels:
            ax.text((a + b) / 2, (y0 + y1) / 2, ph, ha="center", va="center", fontsize=fs, fontweight="bold",
                    color=PHASE_TXT[ph], clip_on=False, zorder=4)


def ref_table():
    df = read_csv(REF_TABLE, index_col=0)
    df["cc_phase"] = df["cc_phase"].astype(CC)
    return df
