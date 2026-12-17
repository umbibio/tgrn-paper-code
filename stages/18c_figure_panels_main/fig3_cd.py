"""Fig 3C (the 630 networks of the parameter grid in the three objective planes) and Fig 3D (edges
per window of the consensus network).

Code from the figure scripts of the paper: fig3/scripts/build_selection_panels.py (3C, function
pareto_row_figure), fig3/scripts/selection_front.py (the objectives) and
fig3/scripts/build_links_per_window.py (3D). See src/tgrn_paper/NOTICE.

3C reads the points of stage 11 (outputs/11_pareto_front/fig3c_pareto_points.csv). Stage 11 finds
the Pareto front again from the score tables and checks it against the front list.

3D reads the consensus network (data/consensus/front_rea__cons50/network_wide.csv.gz): one row per
time window and factor, one column per target gene, and the signed weight where the edge is
present. An edge is one non-empty (window, factor, gene) cell. n_pos and n_neg count the weights
> 0 (activation) and < 0 (repression).
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go

from tgrn_paper.figures import kaleido_compat  # noqa: F401
from tgrn_paper.figures.fonts import PLOTLY_FONT as FONT
from tgrn_paper.figures.fonts import ttf_path
from tgrn_paper.figures.palette import PHASE_COL, PHASES5

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
POINTS = ROOT / "outputs" / "11_pareto_front" / "fig3c_pareto_points.csv"
CONS = DATA / "consensus" / "front_rea__cons50"
NETWORK = CONS / "network_wide.csv.gz"
CONS_META = CONS / "consensus" / "meta.json"

# ===========================================================================
# 3C -- the three objective planes
# ===========================================================================
FS_PT = 6.0            # ticks, body text
COL_TEXT = "#1a1a1a"
COL_MUTED = "#5d676b"
COL_GREY = "#b9c0c3"   # all grid networks
COL_ACC = "#c4501a"    # front, consensus
COL_AXIS = "#888888"
COL_RING = "#000000"
OBJECTIVES = ["cl_reach", "nb_stability", "mlr_rnative_pooled"]
OBJ_TITLE = {
    "cl_reach": "reach",
    "nb_stability": "one-step stability",
    "mlr_rnative_pooled": "GO recall",
}
OBJ_SCALE = {"cl_reach": 1.0, "nb_stability": 1.0, "mlr_rnative_pooled": 1.0}
TICKS = {"cl_reach": [0.5, 0.6, 0.7],
         "nb_stability": [0.70, 0.75, 0.80],
         "mlr_rnative_pooled": [0.15, 0.20, 0.25, 0.30]}
TICKFMT = {"cl_reach": ".1f", "nb_stability": ".2f", "mlr_rnative_pooled": ".2f"}
M_GRID, M_FRONT = 2.6, 3.2        # marker diameters, px
# The representative setting. It must be the front member with reach 0.708, one-step stability
# 0.816 and GO recall 0.267 (rounded to 3 decimals).
REP_SET = dict(q=0.075, lfc=0.25, pct=0.05, trim="crci095")
REP_OBJECTIVES = [0.708, 0.816, 0.267]
N_GRID, N_FRONT = 630, 61


def pt_px(pt):
    return round(pt * 4 / 3, 2)


def base_layout(w, h, margin):
    return dict(width=w, height=h, margin=dict(**margin, autoexpand=False),
                paper_bgcolor="white", plot_bgcolor="white", showlegend=False,
                font=dict(family=FONT, color=COL_TEXT, size=pt_px(FS_PT)))


def load_points() -> pd.DataFrame:
    """The 630 networks of stage 11, with a flag for the representative setting."""
    t = pd.read_csv(POINTS)
    assert len(t) == N_GRID and int(t.on_front.sum()) == N_FRONT, (len(t), int(t.on_front.sum()))
    rep = (np.isclose(t.q, REP_SET["q"]) & np.isclose(t.lfc, REP_SET["lfc"])
           & np.isclose(t.pct, REP_SET["pct"]) & (t.trim == REP_SET["trim"]))
    assert rep.sum() == 1 and bool(t.loc[rep, "on_front"].iloc[0]), \
        "representative setting not a front member"
    got = [round(float(t.loc[rep, o].iloc[0]), 3) for o in OBJECTIVES]
    assert got == REP_OBJECTIVES, f"representative objectives {got}, expected {REP_OBJECTIVES}"
    t["representative"] = rep
    return t


PARETO_ROW_W_PX = 417
PARETO_ROW_H_PX = 160         # 140 until the 2026-10-22 rework (row 2 of the new layout is taller)
M_REP = 6.5                   # representative-setting ring diameter, px (black open ring)
ROW_PLANES = [("cl_reach", "nb_stability"),             # (x, y) per column
              ("cl_reach", "mlr_rnative_pooled"),
              ("nb_stability", "mlr_rnative_pooled")]
ROW_OBJ_TITLE_X = dict(OBJ_TITLE)   # one line fits
ROW_PLOT_TOP = 16             # px: legend line above the plots
ROW_PLOT_BOT = PARETO_ROW_H_PX - 23   # px: tick labels + one-line x title below
ROW_COL_L, ROW_COL_R = 41, 4  # px per column: y title + tick labels | spacing


def pareto_row_figure(t):
    W, H = PARETO_ROW_W_PX, PARETO_ROW_H_PX
    col_w = W / len(ROW_PLANES)
    ph = ROW_PLOT_BOT - ROW_PLOT_TOP

    t = t.copy()
    for o in OBJECTIVES:
        t[o] = t[o] * OBJ_SCALE[o]
    rng = {o: (t[o].min(), t[o].max()) for o in OBJECTIVES}
    pad = {o: 0.05 * (rng[o][1] - rng[o][0]) for o in OBJECTIVES}
    fs = pt_px(FS_PT)

    fig = go.Figure()
    grid, front = t[~t.on_front], t[t.on_front]
    rep = t[np.isclose(t.q, REP_SET["q"]) & np.isclose(t.lfc, REP_SET["lfc"])
            & np.isclose(t.pct, REP_SET["pct"]) & (t.trim == REP_SET["trim"])]
    assert len(rep) == 1 and bool(rep.on_front.iloc[0])
    lay = {}
    axis = dict(showline=True, linewidth=0.5, linecolor=COL_AXIS, mirror=False,
                ticks="outside", ticklen=2, tickwidth=0.5, tickcolor=COL_AXIS,
                showgrid=False, zeroline=False, fixedrange=True, tickfont=dict(size=fs))
    ydom = [1 - ROW_PLOT_BOT / H, 1 - ROW_PLOT_TOP / H]
    tfont = dict(size=fs, color=COL_TEXT, family=FONT)
    for k, (xo, yo) in enumerate(ROW_PLANES, start=1):
        xa, ya = ("x", "y") if k == 1 else (f"x{k}", f"y{k}")
        x0 = (k - 1) * col_w + ROW_COL_L
        x1 = k * col_w - ROW_COL_R
        for sub, col, size, name in [(grid, COL_GREY, M_GRID, "grid"),
                                     (front, COL_ACC, M_FRONT, "Pareto front")]:
            fig.add_trace(go.Scatter(
                x=sub[xo], y=sub[yo], xaxis=xa, yaxis=ya, mode="markers", name=name,
                marker=dict(size=size, color=col, line=dict(width=0)),
                customdata=sub[["q", "lfc", "pct", "trim"]].to_numpy(),
                hovertemplate=(f"{OBJ_TITLE[xo]} %{{x:.3f}}<br>{OBJ_TITLE[yo]} %{{y:.3f}}<br>q %{{customdata[0]}}, "
                               "lfc %{customdata[1]}, pct %{customdata[2]}, %{customdata[3]}"
                               "<extra></extra>")))
        # representative setting: black open ring over a white halo (house rule, 2026-10-18)
        for col, lw in (("white", 2.4), (COL_RING, 1.0)):
            fig.add_trace(go.Scatter(
                x=rep[xo], y=rep[yo], xaxis=xa, yaxis=ya, mode="markers", name="representative setting",
                marker=dict(size=M_REP, symbol="circle-open", color=col, line=dict(width=lw, color=col)),
                hoverinfo="skip" if col == "white" else None,
                hovertemplate=None if col == "white" else "representative setting<extra></extra>"))
        lay[xa.replace("x", "xaxis")] = dict(
            axis, domain=[x0 / W, x1 / W], anchor=ya,
            range=[rng[xo][0] - pad[xo], rng[xo][1] + pad[xo]],
            tickmode="array", tickvals=TICKS[xo], tickformat=TICKFMT[xo])
        lay[ya.replace("y", "yaxis")] = dict(
            axis, domain=ydom, anchor=xa, range=[rng[yo][0] - pad[yo], rng[yo][1] + pad[yo]],
            tickmode="array", tickvals=TICKS[yo], tickformat=TICKFMT[yo])
        # axis titles as annotations (paper coords = px / W, px / H)
        fig.add_annotation(xref="paper", yref="paper", x=(x0 + x1) / 2 / W,
                           y=1 - (ROW_PLOT_BOT + 11) / H, text=ROW_OBJ_TITLE_X[xo],
                           showarrow=False, xanchor="center", yanchor="top", font=tfont)
        fig.add_annotation(xref="paper", yref="paper", x=(x0 - 30) / W,
                           y=1 - (ROW_PLOT_TOP + ph / 2) / H, text=OBJ_TITLE[yo],
                           showarrow=False, textangle=-90, xanchor="center", yanchor="middle",
                           font=tfont)
    fig.update_layout(**base_layout(W, H, dict(l=0, r=0, t=0, b=0)), **lay)

    # key on one line above the plots (starts right of the panel-letter box)
    yy = 1 - 7 / H
    x = 27.0
    for col, size, txt in [(COL_GREY, M_GRID, f"all {len(t)} networks"),
                           (COL_ACC, M_FRONT, f"Pareto front ({len(front)})")]:
        fig.add_shape(type="circle", xref="paper", yref="paper", line=dict(width=0),
                      fillcolor=col, x0=(x - size / 2) / W, x1=(x + size / 2) / W,
                      y0=yy - size / 2 / H, y1=yy + size / 2 / H)
        fig.add_annotation(xref="paper", yref="paper", x=(x + 4) / W, y=yy, text=txt,
                           showarrow=False, xanchor="left", yanchor="middle", font=tfont)
        x += 85
    # representative-setting ring (white halo omitted in the key: white background)
    fig.add_shape(type="circle", xref="paper", yref="paper", fillcolor="rgba(0,0,0,0)",
                  line=dict(width=1.0, color=COL_RING),
                  x0=(x - M_REP / 2 + 0.5) / W, x1=(x + M_REP / 2 - 0.5) / W,
                  y0=yy - (M_REP / 2 - 0.5) / H, y1=yy + (M_REP / 2 - 0.5) / H)
    fig.add_annotation(xref="paper", yref="paper", x=(x + 5) / W, y=yy, text="representative setting",
                       showarrow=False, xanchor="left", yanchor="middle", font=tfont)
    x += 96
    fig.add_annotation(xref="paper", yref="paper", x=(x + 5) / W, y=yy,
                       text="objectives maximized", showarrow=False, xanchor="left",
                       yanchor="middle", font=dict(tfont, color=COL_MUTED))
    return fig



# ===========================================================================
# 3D -- edges per window of the consensus network
# ===========================================================================
# Print geometry: 1 layout px = 1/96 in = 0.75 pt. 417 x 92 px. The top-left 20 x 20 px stay free
# for the panel letter. All text is 8 px (6 pt) Arial, headings bold. The summary box of the
# original (SHOW_SUMMARY) was off in the published panel and is not kept.
W, H = 417, 92
LETTER_PX = 20
FS = 8.0                           # px = 6 pt
AX_X0 = 40.0                       # y axis
AX_X1 = 412.0                      # right end of the bar area
AX_YT = 18.0                       # y of the top tick (16k)
AX_YB = H - 18.0                   # baseline (0)
Y_MAX = 16_000
STRIP_H = 3.0                      # phase strip under the baseline
BAR_FRAC = 0.78                    # bar width / window pitch
# Consensus network of the paper (the original checked these against its consensus summary)
CONS_EDGES, CONS_FACTORS, CONS_GENES, CONS_MEMBERS, CONS_KMIN = 308_098, 21, 4_713, 61, 31


def phase_of(t):
    for name, a, b in PHASES5:
        if a <= t < b:
            return name
    raise ValueError(t)


def fmt(n):
    return f"{int(n):,}"


def links_table():
    w = pd.read_csv(NETWORK)
    vals = w.drop(columns=["time", "source_ids"])
    present = vals.notna().to_numpy()
    num = vals.to_numpy(dtype=float)
    assert not (num[present] == 0).any(), "zero-weight edges in network_wide"
    w_time = w["time"].str.extract(r"^time_([0-9.]+)h$", expand=False).astype(float)
    assert w_time.notna().all()
    rows = []
    for t in sorted(w_time.unique()):
        m = (w_time == t).to_numpy()
        p, v = present[m], num[m]
        rows.append(dict(time_h=t, phase=phase_of(t), n_edges=int(p.sum()),
                         n_pos=int((v > 0).sum()), n_neg=int((v < 0).sum()),
                         n_factors=int(p.any(axis=1).sum()), n_genes=int(p.any(axis=0).sum())))
    tab = pd.DataFrame(rows)
    totals = dict(n_edges=int(present.sum()), n_factors=int(w["source_ids"].nunique()),
                  n_genes=int(present.any(axis=0).sum()), n_windows=len(tab))
    assert (tab.n_pos + tab.n_neg == tab.n_edges).all()
    assert tab.n_edges.sum() == totals["n_edges"]
    return tab, totals


def cross_check(tab, totals):
    """The totals against the fixed values and the record of the consensus run."""
    meta = json.loads(CONS_META.read_text())
    assert (totals["n_edges"], totals["n_factors"], totals["n_genes"]) == \
        (CONS_EDGES, CONS_FACTORS, CONS_GENES), totals
    assert meta["accepted_edges"] == totals["n_edges"]
    assert meta["kept"]["genes"] == totals["n_genes"] and meta["kept"]["factors"] == totals["n_factors"]
    assert (meta["n_members"], meta["min_support"]) == (CONS_MEMBERS, CONS_KMIN)
    per = {float(k[len("time_"):-1]): v for k, v in meta["edges_per_time"].items()}
    assert [per[t] for t in tab.time_h] == list(tab.n_edges), "edges per window differ from meta.json"
    return meta["n_members"], meta["min_support"]


# ---------------------------------------------------------------------------
# text widths for the build-time overlap checks (Arial, = FONT)
# ---------------------------------------------------------------------------
_FONTS = {}


def text_w(s, bold=False):
    if bold not in _FONTS:
        path = ttf_path(bold=bold)
        if path is None:
            _FONTS[bold] = None
        else:
            from PIL import ImageFont
            _FONTS[bold] = ImageFont.truetype(path, 100)
    f = _FONTS[bold]
    if f is None:
        return len(s) * FS * (0.58 if bold else 0.54)
    return f.getlength(s) * FS / 100.0


class Canvas:
    def __init__(self):
        self.fig = go.Figure()
        self.texts = []            # (label, x0, y0, x1, y1) text boxes for the checks
        self.solids = []           # (label, x0, y0, x1, y1) ink that text must not touch

    def rect(self, x0, y0, x1, y1, fill="rgba(0,0,0,0)", line=None, lw=0.8, layer="above"):
        self.fig.add_shape(type="rect", x0=x0, y0=y0, x1=x1, y1=y1, layer=layer, fillcolor=fill,
                           line=dict(color=line or "rgba(0,0,0,0)", width=lw if line else 0))

    def bar(self, x0, y0, x1, y1, fill, label="bar"):
        self.rect(x0, y0, x1, y1, fill=fill)
        self.solids.append((label, x0, y0, x1, y1))

    def line(self, x0, y0, x1, y1, color, lw=0.8, dash=None):
        self.fig.add_shape(type="line", x0=x0, y0=y0, x1=x1, y1=y1, layer="above",
                           line=dict(color=color, width=lw, dash=dash or "solid"))

    def text(self, x, y, s, anchor="left", bold=False, color=COL_TEXT):
        body = f"<b>{s}</b>" if bold else s
        self.fig.add_annotation(x=x, y=y, xref="x", yref="y", text=body, showarrow=False,
                                xanchor=anchor, yanchor="middle", align=anchor, borderpad=0,
                                font=dict(size=FS, color=color, family=FONT))
        w = text_w(s, bold)
        x0 = {"left": x, "center": x - w / 2, "right": x - w}[anchor]
        self.texts.append((s, x0, y - FS / 2, x0 + w, y + FS / 2))
        return x0, x0 + w

    def check(self, pad=0.5):
        """No text box may touch another text box, a bar, or the letter square, and all
        text must stay inside the panel."""
        errs = []
        T = self.texts
        for i, a in enumerate(T):
            _, ax0, ay0, ax1, ay1 = a
            if ax0 < 0 or ay0 < 0 or ax1 > W or ay1 > H:
                errs.append(f"clipped: {a[0]!r} {a[1:]}")
            if ax0 < LETTER_PX and ay0 < LETTER_PX:
                errs.append(f"in letter square: {a[0]!r}")
            for b in T[i + 1:]:
                if ax0 < b[3] + pad and b[1] < ax1 + pad and ay0 < b[4] + pad and b[2] < ay1 + pad:
                    errs.append(f"text overlap: {a[0]!r} / {b[0]!r}")
            for s in self.solids:
                if ax0 < s[3] + pad and s[1] < ax1 + pad and ay0 < s[4] + pad and s[2] < ay1 + pad:
                    errs.append(f"text on ink: {a[0]!r} / {s[0]}")
        assert not errs, "\n".join(errs)

    def finish(self):
        self.check()
        self.fig.update_layout(
            width=W, height=H, margin=dict(l=0, r=0, t=0, b=0, autoexpand=False),
            paper_bgcolor="white", plot_bgcolor="white", showlegend=False,
            font=dict(family=FONT, color=COL_TEXT, size=FS))
        self.fig.update_xaxes(range=[0, W], visible=False, fixedrange=True)
        self.fig.update_yaxes(range=[H, 0], visible=False, fixedrange=True)
        return self.fig


def bars(cv, tab):
    n = len(tab)
    pitch = (AX_X1 - AX_X0) / n
    bw = pitch * BAR_FRAC
    Y = lambda v: AX_YB - (AX_YB - AX_YT) * v / Y_MAX          # noqa: E731
    xs = []
    for i, r in tab.iterrows():
        xl = AX_X0 + i * pitch + (pitch - bw) / 2
        cv.bar(xl, Y(r.n_edges), xl + bw, AX_YB, PHASE_COL[r.phase], label=f"bar {r.time_h:g} h")
        xs.append(xl + bw / 2)
    # phase strip: one rect per run of windows in the same phase (no seams)
    run = (tab.phase != tab.phase.shift()).cumsum()
    for _, g in tab.groupby(run, sort=False):
        i0, i1 = g.index[0], g.index[-1] + 1
        cv.bar(AX_X0 + i0 * pitch, AX_YB + 0.6, AX_X0 + i1 * pitch, AX_YB + 0.6 + STRIP_H,
               PHASE_COL[g.phase.iloc[0]], label=f"strip {g.phase.iloc[0]}")
    # hover: one invisible marker per bar
    cv.fig.add_trace(go.Scatter(
        x=xs, y=[Y(v) for v in tab.n_edges], mode="markers", marker=dict(size=6, opacity=0),
        customdata=tab[["time_h", "phase", "n_pos", "n_neg"]].to_numpy(),
        text=[fmt(v) for v in tab.n_edges],
        hovertemplate=("%{customdata[0]:.2f} h (%{customdata[1]}): %{text} edges<br>"
                       "%{customdata[2]} activation, %{customdata[3]} repression<extra></extra>")))
    # axes
    cv.line(AX_X0, AX_YB, AX_X1, AX_YB, COL_MUTED, 0.8)
    cv.line(AX_X0, AX_YB, AX_X0, AX_YT, COL_MUTED, 0.8)
    for v, lab in ((0, "0"), (8_000, "8k"), (16_000, "16k")):
        cv.line(AX_X0 - 2, Y(v), AX_X0, Y(v), COL_MUTED, 0.8)
        cv.text(AX_X0 - 3.5, Y(v), lab, anchor="right", color=COL_MUTED)
    # hour ticks at the windows that start each hour (bar centre = window time)
    ys = AX_YB + 0.6 + STRIP_H
    for hr in range(int(np.ceil(tab.time_h.max()))):
        i = int(np.flatnonzero(np.isclose(tab.time_h, hr))[0])
        x = xs[i]
        cv.line(x, ys, x, ys + 2.0, COL_MUTED, 0.8)
        cv.text(x, ys + 7.0, f"{hr} h", anchor="center", color=COL_MUTED)
    return pitch


def figure(tab, totals, n_members, k_min):
    cv = Canvas()
    cv.text(22, 5.5, "Edges per window network", bold=True)
    lo, hi = tab.n_edges.min(), tab.n_edges.max()
    cv.text(AX_X1, 5.5, f"{fmt(lo)}–{fmt(hi)} per window", anchor="right", color=COL_MUTED)
    bars(cv, tab)
    return cv.finish()


