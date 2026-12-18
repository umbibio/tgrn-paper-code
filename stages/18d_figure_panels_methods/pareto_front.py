"""The Pareto front: the three pairwise views of the objectives of the 630 networks.

Code from the figure scripts of the paper: supp/scripts/build_pareto_front.py (see src/tgrn_paper/NOTICE). The
drawing code is unchanged. The front flags are those of stage 11 (sm67_common.load_front). The
front is found again here from the three objectives (n_dominating) and checked. main() is split into
compute(), tables() and figure().
"""
from __future__ import annotations


import numpy as np
import pandas as pd

import sm67_common as C
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402


ID = "pareto-front"
W, H = C.FIG_W, 2.35
OBJ = ["cl_reach", "nb_stability", "mlr_rnative_pooled"]
PAIRS = [(0, 1), (0, 2), (1, 2)]

# illustrative two-objective points (NOT data); the front is computed from them below
TOY = np.array([
    [0.08, 0.86], [0.21, 0.78], [0.34, 0.70], [0.47, 0.59], [0.60, 0.50], [0.74, 0.33], [0.86, 0.20],   # front
    [0.42, 0.47],                                                                                    # b
    [0.12, 0.55], [0.30, 0.62], [0.25, 0.40], [0.50, 0.36], [0.40, 0.24], [0.17, 0.28], [0.58, 0.15],
    [0.70, 0.24], [0.82, 0.08],
])
TOY_B = 7


def pareto_mask(X):
    ge = (X[:, None, :] >= X[None, :, :]).all(axis=2)
    gt = (X[:, None, :] > X[None, :, :]).any(axis=2)
    return ~(ge & gt).any(axis=0)


def n_dominating(X):
    """For each row, the number of rows that dominate it (all columns maximized, exact)."""
    ge = (X[:, None, :] >= X[None, :, :]).all(axis=2)
    gt = (X[:, None, :] > X[None, :, :]).any(axis=2)
    return (ge & gt).sum(axis=0)


def panel_toy(ax):
    front = pareto_mask(TOY)
    assert front.sum() == 7 and not front[TOY_B]
    bx, by = TOY[TOY_B]
    ax.add_patch(Rectangle((bx, by), 1.0 - bx, 1.0 - by, fc="none", ec=C.COL_GRID, lw=0.5, hatch="//////",
                           ls=(0, (2, 1.5)), zorder=0))
    ax.text(0.985, 0.985, "networks that dominate b:\n≥ on both objectives,\n> on at least one", ha="right",
            va="top", fontsize=5.2, color=C.COL_TEXT, linespacing=1.15,
            bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none"), zorder=2)
    f = TOY[front][np.argsort(TOY[front][:, 0])]
    sx, sy = [f[0, 0]], [f[0, 1]]
    for (x0, y0), (x1, y1) in zip(f[:-1], f[1:]):
        sx += [x1, x1]
        sy += [y0, y1]
    ax.plot(sx, sy, color=C.COL_FRONT, lw=0.7, ls=(0, (2.5, 1.5)), zorder=2)
    ax.scatter(TOY[~front, 0], TOY[~front, 1], s=14, color=C.COL_DOMINATED, lw=0, zorder=3)
    ax.scatter(TOY[front, 0], TOY[front, 1], s=18, color=C.COL_FRONT, lw=0, zorder=4)
    ax.scatter([bx], [by], s=16, facecolor=C.COL_DOMINATED, edgecolor=C.COL_TEXT, lw=0.7, zorder=5)
    ax.text(bx - 0.03, by - 0.03, "b", ha="right", va="top", fontsize=6.3, style="italic", fontweight="bold")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel("objective 1 (higher is better) →", fontsize=6)
    ax.set_ylabel("objective 2 (higher is better) →", fontsize=6)
    ax.scatter([0.05], [0.11], s=14, color=C.COL_DOMINATED, lw=0)
    ax.text(0.09, 0.11, "dominated", fontsize=5.6, va="center")
    ax.scatter([0.05], [0.04], s=18, color=C.COL_FRONT, lw=0)
    ax.text(0.09, 0.04, "nondominated (front)", fontsize=5.6, va="center")
    ax.set_title("two objectives (illustrative)", fontsize=6.3, loc="left", pad=3)
    return pd.DataFrame(dict(point=np.arange(1, len(TOY) + 1), objective_1=TOY[:, 0], objective_2=TOY[:, 1],
                             on_front=front, is_network_b=np.arange(len(TOY)) == TOY_B))



def compute():
    d = C.load_front()
    r = d[d.rep].iloc[0]
    assert r.on_front
    X = d[OBJ].to_numpy(float)
    nd = n_dominating(X)
    assert ((nd == 0) == d.on_front.to_numpy()).all()
    return d, nd


def tables(d, nd):
    """front_membership and front_summary, as in the original."""
    r = d[d.rep].iloc[0]
    fr = d[d.on_front]
    t = C.grid_params_table(d)
    t["reach"] = d.cl_reach.to_numpy()
    t["one_step_stability"] = d.nb_stability.to_numpy()
    t["go_recall"] = d.mlr_rnative_pooled.to_numpy()
    t["on_front"] = d.on_front.to_numpy()
    t["n_dominating_networks"] = nd
    t["edges"] = d.edges.to_numpy()
    t["target_genes"] = d.n_targets.to_numpy()
    t["representative_setting"] = d.rep.to_numpy()
    summ = []
    for col, lab in (("cl_reach", "reach"), ("nb_stability", "one_step_stability"),
                     ("mlr_rnative_pooled", "go_recall"), ("edges", "edges"), ("n_targets", "target_genes")):
        summ.append(dict(quantity=lab, front_min=fr[col].min(), front_max=fr[col].max(),
                         grid_min=d[col].min(), grid_max=d[col].max(), representative=r[col]))
    return dict(front_membership=t, front_summary=pd.DataFrame(summ))


def figure(d):
    C.setup()
    r = d[d.rep].iloc[0]
    fr, dom = d[d.on_front], d[~d.on_front]
    fig = plt.figure(figsize=(W, H))
    y0, h = 0.36 / H, 1.58 / H
    ax = fig.add_axes([0.30 / W, y0, 1.45 / W, h])
    toy = panel_toy(ax)
    xs = [2.27, 4.06, 5.85]
    for k, (i, j) in enumerate(PAIRS):
        ax = fig.add_axes([xs[k] / W, y0, 1.30 / W, h])
        ax.scatter(dom[OBJ[i]], dom[OBJ[j]], s=3.2, color=C.COL_DOMINATED, lw=0, zorder=2,
                   label=f"{len(dom)} dominated")
        ax.scatter(fr[OBJ[i]], fr[OBJ[j]], s=6.5, color=C.COL_FRONT, lw=0, zorder=3,
                   label=f"{len(fr)} front members")
        C.ring(ax, r[OBJ[i]], r[OBJ[j]], s=46)
        ax.set_xlabel(C.OBJ_LAB[OBJ[i]])
        ax.set_ylabel(C.OBJ_LAB[OBJ[j]])
        if k == 0:
            h1, l1 = ax.get_legend_handles_labels()
            h1 = [plt.Line2D([], [], ls="none", marker="o", ms=ms, mfc=c, mec="none")
                  for c, ms in ((C.COL_DOMINATED, 2.6), (C.COL_FRONT, 3.4))]
            h2 = plt.Line2D([], [], ls="none", marker="o", ms=4.2, mfc="none", mec=C.COL_RING, mew=0.9)
            fig.legend(h1[::-1] + [h2], l1[::-1] + ["representative setting"], loc="center left", ncol=3,
                       bbox_to_anchor=(xs[0] / W - 0.008, (H - 0.30) / H), fontsize=5.8, handletextpad=0.2,
                       columnspacing=1.4, borderaxespad=0)
        if k > 0:
            ax.set_ylim(top=0.345)
        if k == 2:
            ax.text(0.03, 0.98, "a front member can sit\ninside the cloud of one\nview: beaten on these two\n"
                    "objectives, not on all three", transform=ax.transAxes, fontsize=5.2, va="top",
                    ha="left", color=C.COL_MUTED, linespacing=1.15)
    fig.text(xs[0] / W, (H - 0.06) / H, f"all 630 networks, pairwise views of the three objectives "
             f"({len(fr)} on the front)", fontsize=6.5, va="top")
    C.letter(fig, 0.02, H - 0.02, "A", H)
    C.letter(fig, xs[0] - 0.42, H - 0.02, "B", H)
    return fig
