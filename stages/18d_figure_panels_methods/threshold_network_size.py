"""Thresholds and network size: edges when one threshold moves, and the edges of all 630 settings.

Code from the figure scripts of the paper: supp/scripts/build_threshold_network_size.py (see src/tgrn_paper/NOTICE). The
drawing code is unchanged. The sweep and the grid table are grn_oat_sweep.csv and
grn_s3_grid5.csv of stage 18a. main() is split into tables() and figure().
"""
from __future__ import annotations


import numpy as np
import pandas as pd

import sm67_common as C
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


ID = "threshold-network-size"
W, H = C.FIG_W, 2.0
AXES = ["lfc", "pct", "q", "crci"]
LINE = "#4d5a63"


def load():
    o = pd.read_csv(f"{C.CACHE}/grn_oat_sweep.csv", dtype={"level": str})
    g = C.load_grid()
    # cross-check every one-at-a-time network against the grid table
    for r in o.itertuples():
        p = dict(C.REP_SET)
        p[r.axis] = r.level if r.axis == "q" else (int(r.level) if r.axis == "crci" else float(r.level))
        m = g[(g.q == p["q"]) & np.isclose(g.lfc, p["lfc"]) & np.isclose(g.pct, p["pct"]) & (g.crci == p["crci"])]
        assert len(m) == 1 and int(m.edges.iloc[0]) == r.edges_all and int(m.n_targets.iloc[0]) == r.genes_all, r
    return o, g



def tables(o, g):
    """one_at_a_time and all_settings, as in the original."""
    t = o.rename(columns={"axis": "threshold", "edges_all": "edges", "genes_all": "target_genes"})
    t["threshold"] = t.threshold.map({"q": "peak_call_q", "lfc": "effect_size_floor_L",
                                      "pct": "detection_floor_P", "crci": "low_signal_trim_c"})
    t = t[["threshold", "level", "is_rep", "edges", "target_genes", "factors"]].rename(
        columns={"is_rep": "representative_setting"})
    a = C.grid_params_table(g)
    a["edges"] = g.edges.to_numpy()
    a["target_genes"] = g.n_targets.to_numpy()
    a["representative_setting"] = g.rep.to_numpy()
    return dict(one_at_a_time=t, all_settings=a)


def figure(o, g):
    C.setup()
    rep_edges = int(g[g.rep].edges.iloc[0])
    fig = plt.figure(figsize=(W, H))
    widths = [7, 9, 5, 3.0, 3.6]
    gap = 0.22
    x0, x1 = 0.55, W - 0.50
    unit = (x1 - x0 - gap * 4) / sum(widths)
    yb, yh = 0.60, 1.08
    axes = []
    xl = x0
    for k, wk in enumerate(widths):
        ax = fig.add_axes([xl / W, yb / H, wk * unit / W, yh / H], sharey=axes[0] if axes else None)
        axes.append(ax)
        xl += wk * unit + gap
    ymax = 460
    for k, key in enumerate(AXES):
        ax = axes[k]
        s = o[o.axis == key].copy()
        xs = np.arange(len(s))
        y = s.edges_all.to_numpy() / 1000
        ax.plot(xs, y, color=LINE, lw=0.9, zorder=2)
        ax.scatter(xs, y, s=7, color=LINE, zorder=3, lw=0)
        i0 = int(np.flatnonzero(s.is_rep.to_numpy())[0])
        C.ring(ax, xs[i0], y[i0], s=46)
        lv = s.level.tolist()
        if key == "crci":
            ax.set_xticks(xs)
            ax.set_xticklabels(["95\non", "100\noff"])
            ax.set_xlim(-0.6, 1.6)
        else:
            ax.set_xticks(xs)
            ax.set_xticklabels([C.fmt_level(key, v) if (key != "q" or True) else v for v in lv],
                               rotation=90)
            ax.set_xlim(-0.5, len(s) - 0.5)
        ax.set_xlabel(C.LAB[key] + ("\n(trim on / off)" if key == "crci" else ""))
        if k:
            plt.setp(ax.get_yticklabels(), visible=False)
    axes[0].set_ylim(0, ymax)
    axes[0].set_yticks([0, 100, 200, 300, 400])
    axes[0].set_ylabel("edges (thousands)")
    # all 630
    ax = axes[-1]
    rng = np.random.default_rng(0)
    xj = rng.uniform(-0.32, 0.32, len(g))
    ax.scatter(xj, g.edges / 1000, s=2.2, color=C.COL_GRID, alpha=0.55, lw=0)
    C.ring(ax, 0, rep_edges / 1000, s=46)
    ax.set_xlim(-0.6, 0.6)
    ax.set_xticks([])
    plt.setp(ax.get_yticklabels(), visible=False)
    ax.set_xlabel("all 630\nsettings")
    ax.text(0.62, g.edges.max() / 1000, f"{g.edges.max():,}", fontsize=5.6, va="center", ha="left",
            color=C.COL_MUTED, clip_on=False)
    ax.text(0.62, g.edges.min() / 1000, f"{g.edges.min():,}", fontsize=5.6, va="center", ha="left",
            color=C.COL_MUTED, clip_on=False)
    for a_ in axes:
        a_.yaxis.grid(True, color="#e6e8ea", lw=0.4)
        a_.set_axisbelow(True)
    fig.text(x0 / W, (yb + yh + 0.18) / H,
             f"One threshold moves, the other three stay at the representative setting "
             f"($q$ = {C.REP_SET['q']}, $L$ = {C.REP_SET['lfc']:g}, $P$ = {C.REP_SET['pct']:g}, "
             f"$c$ = {C.REP_SET['crci']}; ring, {rep_edges:,} edges)",
             fontsize=6.5, ha="left", va="bottom")
    return fig
