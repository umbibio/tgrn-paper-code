"""matplotlib drawings of panels B and C of the figure supp_density (page-layout build).

Code from the figure scripts of the paper (see src/tgrn_paper/NOTICE):
  planning/methods_supp_2026-10-25/scripts/render_common.py (mpl, Panel, constants),
  planning/methods_supp_2026-10-25/scripts/render_reused.py (setup, build_threshold_grid),
  planning/supp_first_drafts_2026-10-21/scripts/render_rerenders.py (Page, the constants that
  build_threshold_grid uses, _segments),
  planning/methods_supp_2026-10-25/scripts/render_new.py (density_delta, fmt).

Changes to the original:
  * threshold_grid() is build_threshold_grid(W=56) and delta() is density_delta(w=84, h=40). They
    take the tables as arguments instead of reading the CSV files of the item builds, and they
    return the figure. The figure module writes the files (common.emit).
  * The constants of render_rerenders.py and of sm1qc_common.py (C_TEXT) are copied here. The
    original imported those modules.
  * The fonts come from tgrn_paper.figures.fonts.setup_matplotlib (the settings of fig_fonts.py).
"""
from __future__ import annotations

import numpy as np

from tgrn_paper.figures.fonts import setup_matplotlib

MM = 1 / 25.4
# render_common.py
FS = 6.0        # base text
FS_S = 5.0      # smallest text (ticks of dense panels, notes)
FS_T = 6.5      # panel titles
C_TEXT, C_MUTED, C_GRAY, C_LIGHT = "#1a1a1a", "#5f5e5a", "#a3a19b", "#d9d8d4"
KD_LINE = "#2a6fb0"                        # SM3 density figures (KD line), kept for consistency with sm3_1

# render_rerenders.py (RR) and sm1qc_common.py (Q)
RR_FS = 5.5     # base type size (pt) on the condensed page
RR_FS_S = 5.0   # smallest type
QC_CUTS = [0.90, 0.925, 0.95, 0.975]
QC_COLORS = {0.90: "#f2a65a", 0.925: "#de6b1f", 0.95: "#a8470b", 0.975: "#5e2604"}   # as build_qc_threshold_occupancy
COL_ACC = (0, 0.5, 0, 0.30)          # ccdens_core COL_ACC
COL_DEP = (0.5, 0, 0.5, 0.30)        # ccdens_core COL_DEP
CC_COLORS = {"G1a": "#4a3aa7", "G1b": "#2a78d6", "S": "#1baf7a", "M": "#eda100", "C": "#e34948"}
Q_C_TEXT = "#1a1a1a"


def mpl():
    """render_common.mpl()"""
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
    """Figure of w x h mm with axes placed in mm from the top-left corner (render_common.Panel,
    and render_rerenders.Page, which is the same)."""

    def __init__(self, plt, w, h):
        self.plt, self.w, self.h = plt, w, h
        self.fig = plt.figure(figsize=(w * MM, h * MM))

    def ax(self, x, y, w, h, **kw):
        return self.fig.add_axes([x / self.w, 1 - (y + h) / self.h, w / self.w, h / self.h], **kw)

    def text(self, x, y, s, **kw):
        kw.setdefault("va", "top")
        kw.setdefault("ha", "left")
        return self.fig.text(x / self.w, 1 - y / self.h, s, **kw)


def fmt(x):
    return f"{int(round(x)):,}"


def _segments(a, b):
    return [(a, b)] if a <= b else [(a, 6.0), (0.0, b)]


def setup():
    """render_reused.setup()"""
    plt = mpl()
    plt.rcParams.update({
        "font.size": RR_FS, "axes.titlesize": RR_FS, "axes.labelsize": RR_FS, "xtick.labelsize": RR_FS_S,
        "ytick.labelsize": RR_FS_S, "legend.fontsize": RR_FS, "axes.linewidth": 0.45, "xtick.major.width": 0.45,
        "ytick.major.width": 0.45, "xtick.major.size": 1.8, "ytick.major.size": 1.8, "xtick.major.pad": 1.0,
        "ytick.major.pad": 1.0, "axes.labelpad": 1.0, "text.color": Q_C_TEXT, "axes.labelcolor": Q_C_TEXT,
        "axes.titleweight": "bold", "axes.titlelocation": "left", "axes.titlepad": 1.5,
    })
    return plt


def threshold_grid(diff, reg, phases, W=56.0):
    """si1_2 as a 3 x 7 grid (drawing logic of render_rerenders.s4_threshold; narrower, no per-panel counts).
    diff: diff_by_threshold, reg: regions_by_threshold (both all comparisons), phases: phase_bar."""
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch, Rectangle
    plt = setup()
    diff = diff[diff["comparison"] == "matched"]
    reg = reg[reg["comparison"] == "matched"]
    order = list(dict.fromkeys(diff["factor"]))
    ncol, gapx, xl = 3, 1.6, 7.6
    aw = (W - xl - 0.6 - gapx * (ncol - 1)) / ncol
    dh, sh, bh, rowh = 7.4, 3.2, 0.8, 15.3
    ytop = 13.0
    nrow = int(np.ceil(len(order) / ncol))
    H = ytop + nrow * rowh + 6.0
    P = Panel(plt, W, H)
    ylim = 0.15
    for k, fac in enumerate(order):
        r, c = divmod(k, ncol)
        x = xl + c * (aw + gapx)
        y = ytop + r * rowh
        ax = P.ax(x, y, aw, dh)
        for q in QC_CUTS:
            d = diff[(diff["factor"] == fac) & (diff["qc_min"] == q)]
            ax.plot(d["time_h"], d["diff_per_h"], color=QC_COLORS[q], lw=0.55)
        ax.axhline(0, color="#888", lw=0.35, ls=(0, (3, 2)), zorder=0)
        ax.set_xlim(0, 6)
        ax.set_ylim(-ylim, ylim)
        ax.set_yticks([-0.1, 0, 0.1])
        ax.set_yticklabels(["−0.1", "0", "0.1"] if c == 0 else [])
        ax.set_xticks([])
        ax.spines["bottom"].set_visible(False)
        ax.set_title(fac, fontsize=RR_FS_S, pad=0.6)
        sa = P.ax(x, y + dh + 0.3, aw, sh + 0.2 + bh)
        sa.set_xlim(0, 6)
        sa.set_ylim(sh + 0.2 + bh, 0)
        sa.axis("off")
        hh = sh / len(QC_CUTS)
        for i, q in enumerate(QC_CUTS):
            ya = i * hh
            sa.add_patch(Rectangle((0, ya + 0.08 * hh), 6, 0.84 * hh, fc=(0, 0, 0, 0.04), ec="none"))
            rr = reg[(reg["factor"] == fac) & (reg["qc_min"] == q)]
            for _, row in rr.iterrows():
                for a, b in _segments(row["start_h"], row["end_h"]):
                    sa.add_patch(Rectangle((a, ya + 0.08 * hh), b - a, 0.84 * hh, ec="none",
                                           fc=COL_ACC if row["call"] == "accumulation" else COL_DEP))
            if c == 0:
                sa.add_patch(Rectangle((-0.75, ya + 0.08 * hh), 0.5, 0.84 * hh, fc=QC_COLORS[q], ec="none",
                                       clip_on=False))
        for _, ph in phases.iterrows():
            sa.add_patch(Rectangle((ph["start_h"], sh + 0.2), ph["end_h"] - ph["start_h"], bh,
                                   fc=CC_COLORS[ph["phase"]], ec="none"))
        if r == nrow - 1 or k + ncol >= len(order):
            ta = P.ax(x, y + dh + 0.3 + sh + 0.2 + bh, aw, 0.01)
            ta.set_xlim(0, 6)
            ta.set_yticks([])
            ta.spines["left"].set_visible(False)
            ta.set_xticks([0, 3, 6])
            ta.set_xticklabels(["0", "3", "6"])
    P.text(xl + (W - xl) / 2, H - 0.6, "Transferred time (h)", fontsize=RR_FS_S, ha="center", va="bottom")
    P.text(0.4, ytop + 3 * rowh + dh / 2, "KD − WT density (h$^{-1}$)", fontsize=RR_FS, rotation=90,
           va="center", ha="left")
    hs = [Line2D([], [], color=QC_COLORS[q], lw=0.9, label=f"{q:.3f}".rstrip("0") if q != 0.9 else "0.90")
          for q in QC_CUTS]
    P.text(xl, 2.6, "KD and WT cells subset at $q_i >$", fontsize=RR_FS_S)
    P.fig.legend(handles=hs, loc="upper left", bbox_to_anchor=(xl / W, 1 - 5.0 / H), ncol=4, fontsize=RR_FS_S,
                 handlelength=1.2, columnspacing=0.8, borderaxespad=0, handletextpad=0.3)
    P.fig.legend(handles=[Patch(fc=COL_ACC, ec="none", label="accumulation"),
                          Patch(fc=COL_DEP, ec="none", label="depletion")],
                 loc="upper left", bbox_to_anchor=(xl / W, 1 - 8.3 / H), ncol=2, fontsize=RR_FS_S,
                 handlelength=1.2, columnspacing=0.8, borderaxespad=0, handletextpad=0.3)
    return P.fig


def delta(hist, summ, w=84.0, h=40.0):
    """supp_density C: delta_i of HDAC3 cells and of WT cells against the WT trajectory (stored embedding).
    hist: histogram table, summ: summary table indexed by library."""
    plt = mpl()
    P = Panel(plt, w, h)
    ax = P.ax(9.0, 3.0, w - 11.0, h - 12.0)
    edges = np.r_[hist["bin_lo"], hist["bin_hi"].iloc[-1]]
    ax.stairs(hist["density_wt"], edges, fill=True, color="#bdbdbd", lw=0)
    ax.stairs(hist["density_wt"], edges, color="#3a3a3a", lw=0.6)
    ax.stairs(hist["density_kd"], edges, fill=True, color=KD_LINE, alpha=0.30, lw=0)
    ax.stairs(hist["density_kd"], edges, color=KD_LINE, lw=0.7)
    for lib, col in (("WT", "#3a3a3a"), ("HDAC3", KD_LINE)):
        m = summ.loc[lib, "median_delta"]
        ax.axvline(m, color=col, lw=0.6, ls=(0, (3, 2)))
    ax.set_xlim(0, 6.5)
    ax.set_ylim(0, None)
    ax.set_xlabel(r"Deviation from WT at equal time, $\delta_i$ (latent units)")
    ax.set_ylabel("Density of cells")
    ax.text(0.99, 0.97, f"WT, {fmt(summ.loc['WT', 'n_cells'])} cells, median {summ.loc['WT', 'median_delta']:.2f}\n"
            f"HDAC3, {fmt(summ.loc['HDAC3', 'n_cells'])} cells, median {summ.loc['HDAC3', 'median_delta']:.2f}",
            transform=ax.transAxes, ha="right", va="top", fontsize=FS_S, linespacing=1.3)
    ax.plot([0.60], [0.905], transform=ax.transAxes, marker="s", ms=3, color="#bdbdbd", mec="#3a3a3a", mew=0.5,
            clip_on=False)
    ax.plot([0.60], [0.81], transform=ax.transAxes, marker="s", ms=3, color="#b9cbe0", mec=KD_LINE, mew=0.5,
            clip_on=False)
    return P.fig
