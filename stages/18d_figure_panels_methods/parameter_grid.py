"""The parameter grid: the levels of the four thresholds, and target genes against edges of the 630 networks.

Code from the figure scripts of the paper: supp/scripts/build_parameter_grid.py (see src/tgrn_paper/NOTICE). The
drawing code is unchanged. The grid table is grn_s3_grid5.csv of stage 18a. main() is split
into tables() and figure().
"""
from __future__ import annotations


import numpy as np
import pandas as pd

import sm67_common as C
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402


ID = "parameter-grid"
W, H = C.FIG_W, 4.35
UNION = 5373
KEYS = ["q", "lfc", "pct", "crci"]
LEVELS = dict(q=C.Q_LEVELS, lfc=C.L_LEVELS, pct=C.P_LEVELS, crci=C.C_LEVELS)
ROW_LAB = dict(q="peak-call $q$", lfc="effect-size floor $L$", pct="detection floor $P$",
               crci="low-signal trim $c$")


def is_rep(key, v):
    r = C.REP_SET[key]
    return str(v) == str(r) if key == "q" else float(v) == float(r)


def panel_levels(ax):
    ax.set_xlim(0, W)
    ax.set_ylim(0, 1.25)
    ax.axis("off")
    x0, cw, bh = 1.40, 0.42, 0.19
    for r, key in enumerate(KEYS):
        y = 1.02 - r * 0.27
        ax.text(x0 - 0.12, y, ROW_LAB[key], ha="right", va="center", fontsize=6.5)
        for i, v in enumerate(LEVELS[key]):
            rep = is_rep(key, v)
            ax.add_patch(FancyBboxPatch((x0 + i * cw, y - bh / 2), cw - 0.07, bh,
                                        boxstyle="round,pad=0,rounding_size=0.035",
                                        fc="white" if rep else "#f4f5f6", ec=C.COL_RING if rep else "#c3c9ce",
                                        lw=1.1 if rep else 0.5))
            ax.text(x0 + i * cw + (cw - 0.07) / 2, y, C.fmt_level(key, v), ha="center", va="center", fontsize=6.2,
                    fontweight="bold" if rep else "normal")
        ax.text(x0 + 9 * cw + 0.08, y, f"{len(LEVELS[key])} levels", ha="left", va="center", fontsize=6.2,
                color=C.COL_MUTED)
    ax.text(x0 + 9 * cw + 0.80, 0.70, "5 × 7 × 9 × 2\n= 630 networks", ha="left", va="center", fontsize=7,
            fontweight="bold", linespacing=1.25)
    ax.add_patch(FancyBboxPatch((x0 + 9 * cw + 0.82, 0.33), 0.17, 0.10, boxstyle="round,pad=0,rounding_size=0.03",
                                fc="white", ec=C.COL_RING, lw=1.1))
    ax.text(x0 + 9 * cw + 1.05, 0.38, "representative setting", ha="left", va="center", fontsize=6)


def panel_scatter(ax, d):
    cm = plt.get_cmap("viridis", len(C.L_LEVELS))
    for i, l in enumerate(C.L_LEVELS):
        s = d[np.isclose(d.lfc, l)]
        ax.scatter(s.edges / 1000, s.n_targets, s=4, color=cm(i), lw=0, alpha=0.9, label=f"{l:g}")
    r = d[d.rep].iloc[0]
    C.ring(ax, r.edges / 1000, r.n_targets, s=50)
    ax.axhline(UNION, color=C.COL_GRID, ls=(0, (1, 1.5)), lw=0.7)
    ax.text(8, UNION + 25, f"union over all 630 networks: {UNION:,} genes", fontsize=5.6, va="bottom",
            color=C.COL_MUTED)
    ax.set_xlim(0, 470)
    ax.set_ylim(2500, 5600)
    ax.set_xlabel("edges (thousands)")
    ax.set_ylabel("target genes")
    lg = ax.legend(title="$L$", loc="lower right", ncol=2, fontsize=5.6, title_fontsize=6, handletextpad=0.1,
                   columnspacing=0.5, markerscale=1.8, labelspacing=0.25)
    lg._legend_box.align = "left"


def panel_strips(axes, d):
    r = d[d.rep].iloc[0]
    for k, key in enumerate(KEYS):
        ax = axes[k]
        rng = np.random.default_rng(k)
        lv = LEVELS[key]
        for i, v in enumerate(lv):
            s = d[d.q == v] if key == "q" else d[np.isclose(d[key], float(v))]
            ax.scatter(i + rng.uniform(-0.3, 0.3, len(s)), s.edges / 1000, s=1.6, color=C.COL_GRID, alpha=0.5, lw=0)
            ax.plot([i - 0.34, i + 0.34], [s.edges.median() / 1000] * 2, color=C.COL_TEXT, lw=1.1)
        i0 = [str(v) for v in lv].index(str(C.REP_SET[key])) if key == "q" else \
            [float(v) for v in lv].index(float(C.REP_SET[key]))
        C.ring(ax, i0, r.edges / 1000, s=36)
        ax.set_xticks(range(len(lv)))
        ax.set_xticklabels([C.fmt_level(key, v) for v in lv], rotation=90 if key != "crci" else 0)
        ax.set_xlim(-0.6, len(lv) - 0.4)
        ax.set_xlabel(C.LAB[key] if key != "crci" else "low-signal\ntrim $c$")
        if k:
            plt.setp(ax.get_yticklabels(), visible=False)
    axes[0].set_ylim(0, 470)
    axes[0].set_ylabel("edges (thousands)")



def tables(d):
    """grid_networks (panel B) and edges_per_level (the levels of panel A), as in the original."""
    t = C.grid_params_table(d)
    t["edges"] = d.edges.to_numpy()
    t["target_genes"] = d.n_targets.to_numpy()
    t["factors"] = d.n_sources.to_numpy()
    t["representative_setting"] = d.rep.to_numpy()
    rows = []
    for key, col in zip(KEYS, ["peak_call_q", "effect_size_floor_L", "detection_floor_P", "low_signal_trim_c"]):
        for v in LEVELS[key]:
            s = d[d.q == v] if key == "q" else d[np.isclose(d[key], float(v))]
            rows.append(dict(threshold=col, level=C.fmt_level(key, v), representative_level=is_rep(key, v),
                             networks=len(s), edges_median=float(s.edges.median()), edges_min=int(s.edges.min()),
                             edges_max=int(s.edges.max())))
    return dict(grid_networks=t, edges_per_level=pd.DataFrame(rows))


def figure(d):
    C.setup()
    fig = plt.figure(figsize=(W, H))
    ax_a = fig.add_axes([0, 0.70, 1, 0.29])
    panel_levels(ax_a)
    ax_b = fig.add_axes([0.075, 0.115, 0.26, 0.50])
    panel_scatter(ax_b, d)
    widths = [5, 7, 9, 3.2]
    x0, x1, gap = 0.43, 0.995, 0.012
    unit = (x1 - x0 - gap * 3) / sum(widths)
    axes, xl = [], x0
    for wk in widths:
        axes.append(fig.add_axes([xl, 0.155, wk * unit, 0.46], sharey=axes[0] if axes else None))
        xl += wk * unit + gap
    panel_strips(axes, d)
    C.letter(fig, 0.02, H - 0.03, "A", H)
    C.letter(fig, 0.02, 0.665 * H, "B", H)
    C.letter(fig, 2.62, 0.665 * H, "C", H)
    return fig
