"""The front in parameter space: front members at each level of each threshold.

Code from the figure scripts of the paper: supp/scripts/build_front_parameter_space.py (see src/tgrn_paper/NOTICE). The
drawing code is unchanged. The front flags are those of stage 11 (sm67_common.load_front).
The check of the counts against another figure (front-param-frequency) is not done. main() is split
into tables() and figure().
"""
from __future__ import annotations


import numpy as np
import pandas as pd

import sm67_common as C
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402


ID = "front-parameter-space"
W, H = C.FIG_W, 3.55
N = C.N_FRONT
KEYS = ["q", "lfc", "pct", "crci"]
LEVELS = dict(q=C.Q_LEVELS, lfc=C.L_LEVELS, pct=C.P_LEVELS, crci=C.C_LEVELS)
L_SHOWN = [0.0, 0.25, 0.5]
# single-hue ramp ending in a dark front orange (as the Fig3 / front-param-frequency heatmaps)
RAMP = LinearSegmentedColormap.from_list("front", ["#f7dccb", "#e0875a", C.COL_FRONT, "#7f2e0c"])
COL_ZERO = "#eef0f1"


def match(d, key, v):
    return (d[key] == v) if key == "q" else np.isclose(d[key].astype(float), float(v))


def is_rep(key, v):
    rv = C.REP_SET[key]
    return v == rv if key == "q" else np.isclose(float(v), float(rv))


def per_level(d):
    f = d[d.on_front]
    rows = []
    for key in KEYS:
        for v in LEVELS[key]:
            rows.append(dict(threshold=key, level=C.fmt_level(key, v), front_members=int(match(f, key, v).sum()),
                             expected=N / len(LEVELS[key]), grid_networks=int(match(d, key, v).sum()),
                             representative_level=bool(is_rep(key, v))))
    t = pd.DataFrame(rows)
    assert (t.groupby("threshold").front_members.sum() == N).all()
    return t


def panel_levels(fig, t, y0, h):
    widths = [len(LEVELS[k]) for k in KEYS]
    x0, x1, gap = 0.55, 6.92, 0.42
    unit = (x1 - x0 - gap * 3) / sum(widths)
    x = x0
    for k_i, key in enumerate(KEYS):
        s = t[t.threshold == key].reset_index(drop=True)
        ax = fig.add_axes([x / W, y0, unit * widths[k_i] / W, h])
        idx = np.arange(len(s))
        ax.bar(idx, s.front_members, width=0.68, color=C.COL_FRONT, lw=0, zorder=2)
        for i, r in s.iterrows():
            ax.plot([i - 0.38, i + 0.38], [r.expected] * 2, color=C.COL_TEXT, lw=1.0, zorder=3,
                    solid_capstyle="butt")
            ax.text(i, max(r.front_members, r.expected) + 1.0, f"{r.front_members}", ha="center", va="bottom", fontsize=5.6)
        ax.set_xticks(idx)
        ax.set_xticklabels(s.level, fontsize=5.6)
        for tl, rep in zip(ax.get_xticklabels(), s.representative_level):
            if rep:
                tl.set_fontweight("bold")
                tl.set_bbox(dict(boxstyle="square,pad=0.18", fc="white", ec=C.COL_RING, lw=0.7))
        ax.tick_params(axis="x", length=0, pad=3)
        ax.set_xlim(-0.6, len(s) - 0.4)
        ax.set_ylim(0, 40)
        ax.set_yticks([0, 10, 20, 30, 40])
        if k_i == 0:
            ax.set_ylabel("front members")
        else:
            ax.set_yticklabels([])
        ax.set_xlabel(C.LAB[key], labelpad=3)
        if key == "lfc":
            ax.plot([3.3, 3.9], [36.2, 36.2], color=C.COL_TEXT, lw=1.0, solid_capstyle="butt")
            ax.text(4.1, 36.2, "expected if membership\nignored the threshold\n(61 / number of levels)",
                    fontsize=5.3, va="top", linespacing=1.15)
        x += unit * widths[k_i] + gap


def combos(d):
    f = d[d.on_front]
    rows = []
    for c in C.C_LEVELS:
        for q in C.Q_LEVELS:
            m = (d.q == q) & (d.crci == c)
            rows.append(dict(panel="q_x_c", x_threshold="peak_call_q", x_level=q, y_threshold="low_signal_trim_c",
                             y_level=str(c), front_members=int((m & d.on_front).sum()), grid_networks=int(m.sum()),
                             shown=True))
    for lf in C.L_LEVELS:
        for p in C.P_LEVELS:
            m = np.isclose(d.lfc, lf) & np.isclose(d.pct, p)
            rows.append(dict(panel="P_x_L", x_threshold="detection_floor_P", x_level=f"{p:.2f}",
                             y_threshold="effect_size_floor_L", y_level=f"{lf:g}",
                             front_members=int((m & d.on_front).sum()), grid_networks=int(m.sum()),
                             shown=lf in L_SHOWN))
    t = pd.DataFrame(rows)
    assert t[t.panel == "q_x_c"].front_members.sum() == N == t[t.panel == "P_x_L"].front_members.sum()
    assert t[~t.shown].front_members.sum() == 0
    return t


def heat(ax, M, xlab, ylab, rep_xy, vmax, xtitle, ytitle):
    ny, nx = M.shape
    for i in range(ny):
        for j in range(nx):
            v = int(M[i, j])
            fc = COL_ZERO if v == 0 else RAMP((v - 1) / (vmax - 1))
            ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fc=fc, ec="white", lw=0.8))
            col = "#a9b0b4" if v == 0 else ("white" if (v - 1) / (vmax - 1) > 0.5 else C.COL_TEXT)
            ax.text(j, i, str(v), ha="center", va="center", fontsize=5.8, color=col)
    j, i = rep_xy
    ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec=C.COL_RING, lw=1.1, zorder=5))
    ax.set_xlim(-0.5, nx - 0.5)
    ax.set_ylim(ny - 0.5, -0.5)
    ax.set_xticks(range(nx))
    ax.set_xticklabels(xlab, fontsize=5.6)
    ax.set_yticks(range(ny))
    ax.set_yticklabels(ylab, fontsize=5.6)
    ax.tick_params(length=0, pad=2)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xlabel(xtitle, labelpad=2)
    ax.set_ylabel(ytitle, labelpad=2)
    ax.set_aspect("equal")



def tables(d):
    """front_members_per_level (panel A) and front_members_per_combination, as in the original."""
    t_lv = per_level(d)
    t_cb = combos(d)
    t_lv = t_lv.assign(threshold=t_lv.threshold.map(dict(q="peak_call_q", lfc="effect_size_floor_L",
                                                         pct="detection_floor_P", crci="low_signal_trim_c")))
    return dict(front_members_per_level=t_lv, front_members_per_combination=t_cb)


def figure(d):
    C.setup()
    t_lv = per_level(d)
    t_cb = combos(d)
    fig = plt.figure(figsize=(W, H))
    panel_levels(fig, t_lv, 2.02 / H, 1.32 / H)

    qc = t_cb[t_cb.panel == "q_x_c"]
    M1 = qc.front_members.to_numpy().reshape(len(C.C_LEVELS), len(C.Q_LEVELS))
    pl = t_cb[(t_cb.panel == "P_x_L") & t_cb.shown]
    M2 = pl.front_members.to_numpy().reshape(len(L_SHOWN), len(C.P_LEVELS))
    vmax = max(M1.max(), M2.max())
    cell = 0.235                                     # inches per cell
    ax1 = fig.add_axes([0.95 / W, 0.42 / H, 5 * cell / W, 2 * cell / H])
    heat(ax1, M1, C.Q_LEVELS, [str(c) for c in C.C_LEVELS],
         (C.Q_LEVELS.index(C.REP_SET["q"]), C.C_LEVELS.index(C.REP_SET["crci"])), vmax,
         C.LAB["q"], "low-signal\ntrim $c$")
    ax2 = fig.add_axes([3.35 / W, 0.42 / H, 9 * cell / W, 3 * cell / H])
    heat(ax2, M2, [f"{p:.2f}" for p in C.P_LEVELS], [f"{v:g}" for v in L_SHOWN],
         (C.P_LEVELS.index(C.REP_SET["pct"]), L_SHOWN.index(C.REP_SET["lfc"])), vmax,
         C.LAB["pct"], "effect-size\nfloor $L$")
    ax2.text(9 * 1.0 - 0.4, 2.0, "$L$ ≥ 0.75:\nno member", fontsize=5.3, color=C.COL_MUTED, va="center",
             ha="left", linespacing=1.15)
    # keys: ramp and representative box
    kx, ky = 6.05, 1.10
    fig.text(kx / W, (ky + 0.18) / H, "front members", fontsize=5.8, va="bottom")
    for i, v in enumerate(range(1, vmax + 1)):
        fig.patches.append(Rectangle(((kx + i * 0.075) / W, ky / H), 0.075 / W, 0.12 / H, transform=fig.transFigure,
                                     fc=RAMP((v - 1) / (vmax - 1)), ec="none"))
    fig.text(kx / W, (ky - 0.03) / H, "1", fontsize=5.4, va="top", ha="left")
    fig.text((kx + vmax * 0.075) / W, (ky - 0.03) / H, f"{vmax}", fontsize=5.4, va="top", ha="right")
    fig.patches.append(Rectangle((kx / W, (ky - 0.42) / H), 0.12 / W, 0.12 / H, transform=fig.transFigure,
                                 fc=COL_ZERO, ec="none"))
    fig.text((kx + 0.18) / W, (ky - 0.36) / H, "no member", fontsize=5.6, va="center")
    fig.patches.append(Rectangle((kx / W, (ky - 0.64) / H), 0.12 / W, 0.12 / H, transform=fig.transFigure,
                                 fill=False, ec=C.COL_RING, lw=1.1))
    fig.text((kx + 0.18) / W, (ky - 0.58) / H, "representative setting", fontsize=5.6, va="center")
    C.letter(fig, 0.02, H - 0.02, "A", H)
    C.letter(fig, 0.02, 1.42, "B", H)
    return fig
