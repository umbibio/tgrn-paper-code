"""Panel D of supp_profiles: UMIs per cell of the 21 factors along the cell cycle (7 x 3 grid), with
the total UMIs per cell of all genes.

Code from the figure scripts of the paper: the plotting part of supp/scripts/build_factor_expr_imputed.py
(the grid of the variant "umi", item factor-expr-imputed, file factor-expr-imputed__all__umi) and
phase_bar() and title() of supp/scripts/build_factor_expr_profile.py (see src/tgrn_paper/NOTICE).
The drawing code is unchanged. The changes:

- The tables are the extracts of data/supp_figures/supp_profiles/ (extract_profiles.py), read with
  legacy_csv.read_csv (the numbers of pandas 3.0, as the original read them). load() reads them.
  The other tables of the item (imputed and scaled variants, per-cell values) are not read.
- factors(): the order of the factors by fig1_row_order of factor_summary.csv. The original read
  the member table supp/_members/factors.csv. extract_profiles.py checks that the orders are equal.
- style(): the rc of build_factor_expr_profile.py, through tgrn_paper.figures.fonts.setup_matplotlib
  (MPL_FONT_RC of fig_fonts.py, Arial). The original set it when it imported the module.
- grid() returns the figure. The stage writes the files (the original: save()).
- Removed: the data stage (build_tables(), which needs scanpy, sclab and the raw count matrix),
  ylims() and the single-factor figures (member()), save(), plots(), circ_shift().
  series() and draw() keep their code for the other variants. The stage draws the variant "umi" only.
"""
from __future__ import annotations

import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.ticker import FixedLocator, NullLocator

import common
import legacy_csv

ID = "factor-expr-imputed"
INP = common.SUPP / "supp_profiles"

# build_factor_expr_profile.py (Fig1 palettes / boundaries)
PHASE_COL = {"G1a": "#4a3aa7", "G1b": "#2a78d6", "S": "#1baf7a", "M": "#eda100", "C": "#e34948"}
PHASES5 = [("G1a", 0.0, 1.6), ("G1b", 1.6, 3.7), ("S", 3.7, 4.9), ("M", 4.9, 5.6), ("C", 5.6, 6.0)]
FAMILY_COL = {"AP2": "#3a9a78", "EpiF": "#6a63a8", "Myb": "#d39a5c", "other": "#c2338a"}
COL_TEXT, COL_MUTED = "#222222", "#666666"
COL_CELL = "#8c8c8c"
COL_WM = "#222222"
DPI_RASTER = 600

# build_factor_expr_imputed.py
COL_DET = "#7a7a7a"
UMI_NOTE = ("UMIs per cell = detected molecules; capture efficiency is unknown, so values "
            "are proportional to, not equal to, mRNA copies.")


def style():
    """The rc of build_factor_expr_profile.py (Arial text and mathtext, TrueType embedding)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from tgrn_paper.figures.fonts import setup_matplotlib
    setup_matplotlib({
        "font.size": 6.5, "axes.titlesize": 7, "axes.labelsize": 6.5,
        "xtick.labelsize": 6, "ytick.labelsize": 6, "legend.fontsize": 6,
        "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
        "xtick.major.size": 2, "ytick.major.size": 2, "xtick.major.pad": 1.5, "ytick.major.pad": 1.5,
        "axes.edgecolor": COL_TEXT, "text.color": COL_TEXT, "axes.labelcolor": COL_TEXT,
        "xtick.color": COL_TEXT, "ytick.color": COL_TEXT,
        "axes.spines.top": False, "axes.spines.right": False,
    })
    return plt


def load():
    """The tables of the grid, under the names of the original."""
    names = {"profile_umi_per_cell": "umi_profile.csv", "profile_total_umi": "total_umi_profile.csv",
             "points_window_means": "umi_window_means.csv",
             "points_total_umi_window_means": "total_umi_window_means.csv", "factor_summary": "factor_summary.csv"}
    return {k: legacy_csv.read_csv(INP / v) for k, v in names.items()}


def factors(T):
    return T["factor_summary"].sort_values("fig1_row_order").reset_index(drop=True)


# ============================================================ build_factor_expr_profile.py
def phase_bar(ax, labels=True, h=0.10, pad=0.02):
    """Fig1B phase bar drawn just above the axes (axes-fraction y)."""
    for name, a, b in PHASES5:
        ax.add_patch(Rectangle((a, 1 + pad), b - a, h, transform=ax.get_xaxis_transform(),
                               facecolor=PHASE_COL[name], edgecolor="white", lw=0.4,
                               clip_on=False))
        if labels:
            ax.text((a + b) / 2, 1 + pad + h / 2, name, transform=ax.get_xaxis_transform(),
                    ha="center", va="center", color="white", fontsize=4.8, clip_on=False)


def title(ax, T, f, gene=True, size=7):
    s = T["factor_summary"].set_index("factor").loc[f]
    ax.text(0, 1.15, f, transform=ax.transAxes, ha="left", va="bottom", fontsize=size,
            fontweight="bold", color=FAMILY_COL[s.family])
    if gene:
        ax.text(1, 1.15, s.gene_id, transform=ax.transAxes, ha="right", va="bottom",
                fontsize=size - 1.5, color=COL_MUTED)



# ============================================================ build_factor_expr_imputed.py


# =========================================================================== plotting
YL = {"imputed_level": (-0.12, 4.2), "umi_log": (0.002, 4.0)}


def _sub(T, name, f):
    d = T[name]
    return d[d.factor == f]


def series(T, f, variant):
    """x, fit, lo, hi, window-mean x/y for one factor and variant."""
    w = _sub(T, "points_window_means", f)
    if variant == "imputed_level":
        p = _sub(T, "profile_imputed_level", f)
        return p.time_h, p.expr_imputed_level, p.expr_imputed_lo, p.expr_imputed_hi, \
            w.time_h, w.expr_imputed_level
    if variant == "scaled":
        p = _sub(T, "profile_scaled", f)
        return p.time_h, p.expr_scaled, p.expr_scaled_lo, p.expr_scaled_hi, \
            w.time_h, w.expr_scaled
    p = _sub(T, "profile_umi_per_cell", f)
    return p.time_h, p.umi_per_cell, p.umi_lo, p.umi_hi, w.time_h, w.umi_per_cell


def edge_marks(ax, x, y, ylim, log=False):
    """Window means outside the axis (or 0 on a log axis): open triangles on the edge."""
    y = np.asarray(y)
    x = np.asarray(x)
    low = (y <= 0) | (y < ylim[0]) if log else (y < ylim[0])
    for m, edge, mk in ((y > ylim[1], ylim[1], "^"), (low, ylim[0], "v")):
        if m.any():
            ax.scatter(x[m], np.full(m.sum(), edge), s=5, marker=mk, facecolors="none",
                       edgecolors=COL_WM, linewidths=0.35, zorder=6, clip_on=False)
    return ~((y > ylim[1]) | low)


def draw(ax, T, f, variant, ylim, log=False, cells=True, cell_size=1.2, wm_size=1.6,
         phase_labels=True):
    col = FAMILY_COL[T["factor_summary"].set_index("factor").loc[f, "family"]]
    x, y, lo, hi, wx, wy = series(T, f, variant)
    if variant == "imputed_level" and cells:
        pc = _sub(T, "points_cells_imputed", f)
        ax.scatter(pc.time_h, pc.expr_imputed_level, s=cell_size, c=COL_CELL, alpha=0.12,
                   linewidths=0, rasterized=True, zorder=1)
    if log:
        ax.set_yscale("log")
        lo = np.clip(lo, ylim[0] * 0.5, None)
        y = np.where(np.asarray(y) > 0, y, np.nan)
    ax.fill_between(x, lo, hi, color=col, alpha=0.28, lw=0, zorder=3)
    ok = edge_marks(ax, wx, wy, ylim, log=log)
    ax.scatter(np.asarray(wx)[ok], np.asarray(wy)[ok], s=wm_size, c=COL_WM, linewidths=0,
               zorder=4)
    ax.plot(x, y, color=col, lw=1.0, zorder=5)
    ax.set_xlim(0, 6)
    ax.set_ylim(*ylim)
    ax.set_xticks(range(7))
    for _, a, _b in PHASES5[1:]:
        ax.axvline(a, color="#e6e6e6", lw=0.4, zorder=0)
    phase_bar(ax, labels=phase_labels)


def log_ticks(ax):
    ax.yaxis.set_major_locator(FixedLocator([0.01, 0.1, 1]))
    ax.yaxis.set_minor_locator(FixedLocator([0.003, 0.03, 0.3, 3]))
    ax.set_yticklabels(["0.01", "0.1", "1"])
    ax.tick_params(axis="y", which="minor", length=1.2, width=0.4)


def nice_max(v):
    for s in (1, 2, 3, 5, 10, 15, 20, 25, 30, 40, 50, 60, 80, 100):
        if v <= s:
            return s
    return float(np.ceil(v / 10) * 10)


def det_strip(ax, T, f, tick_size=5):
    """Fitted % of cells with UMI > 0 along the cycle, with the window fractions."""
    p = _sub(T, "profile_umi_per_cell", f)
    w = _sub(T, "points_window_means", f)
    top = nice_max(max(p.pct_expressing.max(), w.pct_detected.quantile(0.98)) * 1.05)
    ax.fill_between(p.time_h, 0, p.pct_expressing, color=COL_DET, alpha=0.22, lw=0)
    wy = w.pct_detected.to_numpy()
    ok = wy <= top
    ax.scatter(w.time_h[ok], wy[ok], s=0.5, c=COL_DET, linewidths=0, zorder=3)
    ax.plot(p.time_h, p.pct_expressing, color=COL_DET, lw=0.7, zorder=4)
    ax.set_xlim(0, 6)
    ax.set_ylim(0, top)
    ax.set_xticks(range(7))
    ax.set_yticks([0, top])
    ax.set_yticklabels(["0", f"{top:g}%"], fontsize=tick_size)
    ax.yaxis.set_minor_locator(NullLocator())
    ax.tick_params(axis="y", length=1.2, pad=1)
    for _, a, _b in PHASES5[1:]:
        ax.axvline(a, color="#e6e6e6", lw=0.4, zorder=0)


def legend_handles(variant, cells=True, single=False):
    h = []
    if variant == "imputed_level" and cells:
        h.append(Line2D([], [], ls="", marker="o", ms=2.2, mec="none", mfc=COL_CELL, alpha=0.6,
                        label="cells (imputed)"))
    h.append(Line2D([], [], ls="", marker="o", ms=1.8, mec="none", mfc=COL_WM,
                    label="window means (spline input)"))
    h.append(Line2D([], [], color="#555555", lw=1.0, label="fit"))
    band = ("95% cell bootstrap" if variant == "umi"
            else "95% cell bootstrap (imputation fixed)")
    h.append(Patch(facecolor="#555555", alpha=0.28, lw=0, label=band))
    if variant != "scaled":
        h.append(Patch(facecolor=COL_DET, alpha=0.4, lw=0, label="% cells with UMI > 0 (strip)"))
    if variant == "umi" and not single:
        h.append(Line2D([], [], ls="", marker="v", ms=2.6, mfc="none", mec=COL_WM, mew=0.4,
                        label="window mean = 0 / off axis"))
    return h


# No heading line on the grids (user decision 2026-10-18: drop the A/B/C headings; the variant
# is described by the caption, the README and the y-axis title).
TOP = 0.33                                                                 # top pad above the first row (in)
GRID_YLAB = {"imputed_level": "Imputed expression, ln(1 + CP10k) (fit × gene SD)",
             "scaled": "Scaled expression, F / max(2σ, m) (as stored)",
             "umi": "UMIs per cell (detected molecules), log axis"}


def grid(T, variant, YL):
    plt = style()
    fac = factors(T).factor.tolist()
    nr, nc = 7, 3
    strip = variant != "scaled"
    total_row = variant == "umi"
    W = 6.5
    cell_h = 1.10 if strip else 1.13
    PB, TR = (0.40 if total_row else 0.50), 1.02                          # bottom pad, total-UMI row block (in)
    H = TOP + nr * cell_h + (TR if total_row else 0) + PB
    fig = plt.figure(figsize=(W, H))
    fy = lambda v: v / H                                                   # noqa: E731
    l, r = 0.075, 0.985
    gw = (r - l) / nc
    axw = gw * 0.86
    y_top = 1 - fy(TOP)
    log = variant == "umi"
    ylim = YL["umi_log"] if log else YL[variant]
    main_h = fy(0.56 if strip else 0.70)
    for k, f in enumerate(fac):
        i, j = divmod(k, nc)
        cy = y_top - i * fy(cell_h)                   # top of this cell (below title/bar)
        x0 = l + j * gw + (gw - axw) * 0.75
        ax = fig.add_axes([x0, cy - fy(0.30) - main_h, axw, main_h])
        draw(ax, T, f, variant, ylim, log=log, cell_size=0.8, wm_size=1.1)
        title(ax, T, f, size=7)
        if log:
            log_ticks(ax)
        if j > 0:
            ax.set_yticklabels([])
        last_row = i == nr - 1
        if strip:
            ax.set_xticklabels([])
            sa = fig.add_axes([x0, cy - fy(0.30) - main_h - fy(0.215), axw, fy(0.14)])
            det_strip(sa, T, f, tick_size=4.6)
            if not last_row:
                sa.set_xticklabels([])
            elif not total_row:
                sa.set_xlabel("Time (h)", labelpad=1)
            xa = sa
        else:
            xa = ax
            if not last_row:
                ax.set_xticklabels([])
            else:
                ax.set_xlabel("Time (h)", labelpad=1)
    if total_row:
        P = T["profile_total_umi"]
        Wm = T["points_total_umi_window_means"]
        x_left = l + (gw - axw) * 0.75
        x_right = l + (nc - 1) * gw + (gw - axw) * 0.75 + axw
        ax = fig.add_axes([x_left, fy(PB + 0.24), x_right - x_left, fy(0.44)])
        ax.fill_between(P.time_h, P.total_umi_lo, P.total_umi_hi, color="#555555", alpha=0.25,
                        lw=0)
        ax.scatter(Wm.time_h, Wm.total_umi_per_cell, s=1.1, c=COL_WM, linewidths=0, zorder=4)
        ax.plot(P.time_h, P.total_umi_per_cell, color="#333333", lw=1.0, zorder=5)
        ax.set_xlim(0, 6)
        ax.set_ylim(0, 3200)
        ax.set_yticks([0, 1000, 2000, 3000])
        ax.set_yticklabels(["0", "1,000", "2,000", "3,000"])
        ax.set_xticks(range(7))
        ax.set_xlabel("Time (h)", labelpad=1)
        for _, a, _b in PHASES5[1:]:
            ax.axvline(a, color="#e6e6e6", lw=0.4, zorder=0)
        phase_bar(ax, h=0.13)
        ax.text(0, 1.22, "Reference: total UMIs per cell (all genes), same fit — transcriptome "
                "growth along the cycle", transform=ax.transAxes, ha="left", va="bottom",
                fontsize=6.5, fontweight="bold", color=COL_TEXT)
        ax.set_ylabel("Total UMIs\nper cell", fontsize=6, labelpad=2)
    y_mid = (y_top + fy(PB + (TR if total_row else 0))) / 2
    fig.text(0.012, y_mid, GRID_YLAB[variant], rotation=90, ha="left", va="center", fontsize=7)
    fig.legend(handles=legend_handles(variant), loc="upper left", ncol=5, frameon=False,
               bbox_to_anchor=(l - 0.008, 1 - fy(0.02)), handlelength=1.4, columnspacing=1.1,
               handletextpad=0.4, fontsize=5.8)
    foot = {"imputed_level": "Strip: % of cells with UMI > 0 (own scale per panel).",
            "scaled": "σ = SD of the fit residuals over cells, m = largest fitted value at the "
                      "cells' times; for all 21 factors max(2σ, m) = m.",
            "umi": UMI_NOTE + "\nStrip: % of cells with UMI > 0 (own scale per panel)."}[variant]
    fig.text(l, fy(0.05), foot, ha="left", va="bottom", fontsize=5.3, color=COL_MUTED,
             linespacing=1.3)
    fig.text(r, fy(0.05), "Ordered as the Fig 1B rows\n(left to right, top to bottom)",
             ha="right", va="bottom", fontsize=5.3, color=COL_MUTED, multialignment="right",
             linespacing=1.3)
    return fig
