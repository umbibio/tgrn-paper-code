"""Cell-cycle density of two KD libraries against WT (figure supp_density, panel A).

Code from the figure scripts of the paper: supp/scripts/build_cc_density_vs_wt_examples.py
(item cc-density-vs-wt-examples, see src/tgrn_paper/NOTICE).

Cell-cycle density of two KD libraries against WT, stacked on one shared density axis: (a) HDAC3
(accumulation in G1), (b) AAF1 (no interval). Method: the Fig 2B band (density_ccdens.kde_nominal,
density_ccdens.compare): periodic von Mises KDE of transferred time, bandwidth 0.5 h, 513 grid
points. Band half-width s = z sqrt(var / 2000), z = 1.4395 (85 %). Accumulation where
KD - WT > s_KD + s_WT, depletion where KD - WT < -(s_KD + s_WT).

Changes to the original:
  * compute(), tables() and figure() are those of the original. tables() returns the five tables
    (with the rounding of the original) instead of writing CSV files. main() is removed: the
    figure module writes the files.
  * verify() is removed. It compared the values with the tables of another item build
    (supp/cc-density-bands, method fig2d_nominal). verify.py of this stage compares them with the
    tables of this item build.
  * The panel letters of the item figure (A, B) are drawn only when LETTERS is True (--items).
    The page layout adds its own letter.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

import density_ccdens as C

ID = "cc-density-vs-wt-examples"
EXAMPLES = [("A", "HDAC3_RH.KD.2h"), ("B", "AAF1_RH.KD.2h")]
LETTERS = False

FS = 6.0                      # pt
FS_LETTER = 8.0
FS_LETTER_BOXED = 9.5          # panel letter, boxed (the phase strips carry capitals S, M, C)
W_PX = 468                    # 4.875 in
PANEL_PX = 150                # plot height per panel
GAP_PX = 50                   # between the panels (tick labels + axis title)
M = dict(l=40, r=8, t=44, b=30)
COL_UNIFORM = "#888888"


# ===========================================================================
def compute():
    cells = {d: C.load_cells(d) for d in [C.WT_DATASET] + [d for _, d in EXAMPLES]}
    dens = {}
    for d, df in cells.items():
        grid, mu, s = C.kde_nominal(df["time"].to_numpy(float), C.PANEL_CI)
        dens[d] = dict(mu=mu, s=s, lo=mu - s, hi=mu + s, n=len(df))
    w = dens[C.WT_DATASET]
    res = {d: C.compare(grid, dens[d]["mu"], dens[d]["lo"], dens[d]["hi"], w["mu"], w["lo"], w["hi"])
           for _, d in EXAMPLES}
    bounds = C.phase_bounds(cells[C.WT_DATASET])
    return grid, dens, res, bounds


# ===========================================================================
def tables(grid, dens, res, bounds):
    """density, difference, intervals, peaks, phase_bar: the tables of the original build."""
    rows = []
    for d, v in dens.items():
        rows.append(pd.DataFrame(dict(
            dataset=d, factor=C.factor_of(d), condition="WT" if d == C.WT_DATASET else "KD",
            time_h=np.round(grid, 6), density_per_h=np.round(v["mu"], 7),
            band_lo_per_h=np.round(v["lo"], 7), band_hi_per_h=np.round(v["hi"], 7),
            band_halfwidth_per_h=np.round(v["s"], 7), n_cells=v["n"])))
    dtab = pd.concat(rows, ignore_index=True)
    # per-grid-time difference and summed band for the two KDs (replot of the call rule)
    w = dens[C.WT_DATASET]
    diff_rows = []
    for _, d in EXAMPLES:
        r = res[d]
        diff_rows.append(pd.DataFrame(dict(
            dataset=d, factor=C.factor_of(d), time_h=np.round(grid, 6),
            diff_per_h=np.round(r["diff"], 7), summed_band_per_h=np.round(dens[d]["s"] + w["s"], 7),
            call=np.where(r["above"], "accumulation", np.where(r["below"], "depletion", "none")))))
    seg = []
    for _, d in EXAMPLES:
        for call, mask in (("accumulation", res[d]["above"]), ("depletion", res[d]["below"])):
            for a, b in C.segments(mask, grid):
                seg.append(dict(dataset=d, factor=C.factor_of(d), call=call, start_h=round(a, 4), end_h=round(b, 4),
                                duration_h=round((b - a) % C.PERIOD or C.PERIOD, 4), wraps=bool(a > b)))
    intervals = pd.DataFrame(seg, columns=["dataset", "factor", "call", "start_h", "end_h", "duration_h", "wraps"])
    pk = []
    for _, d in EXAMPLES:
        r = res[d]
        i_pk, i_tr = int(np.argmax(r["diff"])), int(np.argmin(r["diff"]))
        pk.append(dict(dataset=d, factor=C.factor_of(d), n_cells=dens[d]["n"], n_cells_wt=w["n"],
                       has_peak=r["has_peak"], peak_time_h=round(r["peak_time"], 3),
                       has_trough=r["has_trough"], trough_time_h=round(r["trough_time"], 3),
                       max_diff_per_h=round(float(r["diff"][i_pk]), 4),
                       summed_band_at_max_per_h=round(float(dens[d]["s"][i_pk] + w["s"][i_pk]), 4),
                       max_abs_diff_per_h=round(float(np.abs(r["diff"]).max()), 4),
                       summed_band_at_max_abs_per_h=round(float((dens[d]["s"] + w["s"])[np.argmax(np.abs(r["diff"]))]), 4),
                       min_diff_per_h=round(float(r["diff"][i_tr]), 4),
                       accumulation_h=round(r["acc_h"], 3), depletion_h=round(r["dep_h"], 3),
                       kd_density_max_per_h=round(float(dens[d]["mu"].max()), 4),
                       kd_density_max_time_h=round(float(grid[np.argmax(dens[d]["mu"])]), 3),
                       kd_density_min_per_h=round(float(dens[d]["mu"].min()), 4),
                       kd_density_min_time_h=round(float(grid[np.argmin(dens[d]["mu"])]), 3),
                       wt_density_min_per_h=round(float(w["mu"].min()), 4),
                       wt_density_max_per_h=round(float(w["mu"].max()), 4),
                       wt_halfwidth_median_per_h=round(float(np.median(w["s"])), 4)))
    pk = pd.DataFrame(pk)
    phases = pd.DataFrame(bounds, columns=["phase", "start_h", "end_h"])
    return dtab, pd.concat(diff_rows, ignore_index=True), intervals, pk, phases


# ===========================================================================
def figure(grid, dens, res, bounds):
    fs = C.pt_px(FS)
    H_PX = M["t"] + M["b"] + 2 * PANEL_PX + GAP_PX
    plot_w, plot_h = W_PX - M["l"] - M["r"], H_PX - M["t"] - M["b"]
    vs = GAP_PX / plot_h
    fig = make_subplots(rows=2, cols=1, vertical_spacing=vs)
    lo_ = min(v["lo"].min() for v in dens.values())
    hi_ = max(v["hi"].max() for v in dens.values())
    y0, y1 = np.floor(lo_ / 0.02) * 0.02, np.ceil(hi_ / 0.02) * 0.02
    bar_h = 0.07 * (y1 - y0)
    y_bot = y0 - 1.6 * bar_h
    w = dens[C.WT_DATASET]
    shapes, annos = [], []
    for i, (letter, d) in enumerate(EXAMPLES, start=1):
        ax = "" if i == 1 else str(i)
        r, kd = res[d], dens[d]
        shapes += C.call_shapes(r, f"x{ax}", f"y{ax}", y0=y0 - 0.4 * bar_h, y1=y1)
        shapes += C.tick_shapes(r, f"x{ax}", f"y{ax}", y0=y0 - 0.4 * bar_h, y1=y1, width=0.9)
        shapes.append(dict(type="line", x0=0, x1=C.PERIOD, y0=1 / 6, y1=1 / 6, xref=f"x{ax}", yref=f"y{ax}",
                           line=dict(color=COL_UNIFORM, width=0.6, dash="dot"), layer="below"))
        fig.add_trace(C.band_trace(grid, w["lo"], w["hi"], C.COL_WT_BAND), row=i, col=1)
        fig.add_trace(C.band_trace(grid, kd["lo"], kd["hi"], C.COL_KD_BAND), row=i, col=1)
        fig.add_trace(go.Scatter(x=grid, y=w["mu"], mode="lines", showlegend=False, hoverinfo="skip",
                                 line=dict(color=C.COL_WT, width=1.0, simplify=False)), row=i, col=1)
        fig.add_trace(go.Scatter(x=grid, y=kd["mu"], mode="lines", showlegend=False, hoverinfo="skip",
                                 line=dict(color=C.COL_KD, width=1.3, simplify=False)), row=i, col=1)
        shapes += C.phase_bar_shapes(bounds, f"x{ax}", f"y{ax}", y_bot, y0 - 0.6 * bar_h)
        annos += C.phase_bar_labels(bounds, f"x{ax}", f"y{ax}", y0 - 1.1 * bar_h, plot_w / C.PERIOD)
        fig.update_xaxes(range=[0, C.PERIOD], tickvals=list(range(7)), ticks="outside", ticklen=2.5,
                         tickwidth=0.5, tickcolor="#888", showgrid=False, zeroline=False, showline=False,
                         tickfont=dict(size=fs), row=i, col=1,
                         title=dict(text="transferred time (h)", standoff=3, font=dict(size=fs)))
        fig.update_yaxes(range=[y_bot, y1], tickvals=[v for v in np.arange(0.05, 0.401, 0.05) if y0 - 1e-9 <= v <= y1 + 1e-9],
                         tickformat=".2f", ticks="outside", ticklen=2.5, tickwidth=0.5, tickcolor="#888",
                         showgrid=False, zeroline=False, showline=True, linewidth=0.5, linecolor="#888",
                         tickfont=dict(size=fs), row=i, col=1,
                         title=dict(text="density (h<sup>−1</sup>)", standoff=4, font=dict(size=fs)))
        dom = fig.layout[f"yaxis{ax}"].domain
        # panel letter
        if LETTERS:
            annos.append(dict(xref="paper", yref="paper", x=-M["l"] / plot_w, y=dom[1] + 4 / plot_h, xanchor="left",
                              yanchor="bottom", showarrow=False, text=f"<b>{letter.upper()}</b>",
                              bgcolor="white", borderpad=1,   # set off from the phase-strip capitals (S, M, C)
                              font=dict(size=C.pt_px(FS_LETTER_BOXED), color=C.COL_TEXT, family=C.FONT)))
        # direct labels: KD and WT with cell numbers, above the plot (right-aligned)
        annos.append(dict(xref="paper", yref="paper", x=1.0, y=dom[1] + 4 / plot_h, xanchor="right", yanchor="bottom",
                          showarrow=False,
                          text=(f"<span style='color:{C.COL_KD}'><b>{C.factor_of(d)}</b> ({kd['n']:,} cells)</span>"
                                f"   <span style='color:{C.COL_WT}'><b>WT</b> ({w['n']:,} cells)</span>"),
                          font=dict(size=fs, family=C.FONT)))
        if r["has_peak"]:
            annos.append(dict(xref=f"x{ax}", yref=f"y{ax} domain", x=r["peak_time"], y=1.0, xanchor="left",
                              yanchor="top", xshift=2, showarrow=False, text=f"peak {r['peak_time']:.2f} h",
                              font=dict(size=fs, color=C.COL_ACC_TICK, family=C.FONT)))
        if r["has_trough"]:
            annos.append(dict(xref=f"x{ax}", yref=f"y{ax} domain", x=r["trough_time"], y=1.0, xanchor="right",
                              yanchor="top", xshift=-2, showarrow=False, text=f"trough {r['trough_time']:.2f} h",
                              font=dict(size=fs, color=C.COL_DEP_TICK, family=C.FONT)))
        if not (r["above"].any() or r["below"].any()):
            annos.append(dict(xref=f"x{ax} domain", yref=f"y{ax} domain", x=0.01, y=1.0, xanchor="left",
                              yanchor="top", showarrow=False, text="no accumulation or depletion interval",
                              font=dict(size=fs, color=C.COL_MUTED, family=C.FONT)))
    # key in the top margin
    lines = [[("line", C.COL_KD, "KD"), ("line", C.COL_WT, "WT"),
              ("fill", C.COL_KD_BAND, "85% band at nominal n = 2,000"),
              ("dot", COL_UNIFORM, "uniform density, 1/6 h<sup>−1</sup>")],
             [("fill", C.COL_ACC, "accumulation"), ("fill", C.COL_DEP, "depletion"),
              ("tick", C.COL_ACC_TICK, "peak"), ("tick", C.COL_DEP_TICK, "trough")]]
    xmax = 0.0
    for li, entries in enumerate(lines):
        x, yk = 0.0, 1.0 + (M["t"] - 7 - 11 * li) / plot_h
        for kind, col, txt in entries:
            if kind in ("line", "dot"):
                shapes.append(dict(type="line", xref="paper", yref="paper", x0=x, x1=x + 10 / plot_w, y0=yk, y1=yk,
                                   line=dict(color=col, width=1.2 if kind == "line" else 0.8,
                                             dash="solid" if kind == "line" else "dot")))
                x += 12 / plot_w
            elif kind == "fill":
                shapes.append(dict(type="rect", xref="paper", yref="paper", x0=x, x1=x + 7 / plot_w,
                                   y0=yk - 3.2 / plot_h, y1=yk + 3.2 / plot_h, fillcolor=col, line_width=0))
                x += 9 / plot_w
            elif kind == "tick":
                shapes.append(dict(type="line", xref="paper", yref="paper", x0=x + 3 / plot_w, x1=x + 3 / plot_w,
                                   y0=yk - 3.5 / plot_h, y1=yk + 3.5 / plot_h,
                                   line=dict(color=col, width=0.9, dash="2px,1.5px")))
                x += 8 / plot_w
            annos.append(dict(xref="paper", yref="paper", x=x - 2 / plot_w, y=yk, xanchor="left", yanchor="middle",
                              showarrow=False, text=txt, font=dict(size=fs, color=C.COL_TEXT, family=C.FONT)))
            plain = txt.replace("<sup>", "").replace("</sup>", "")
            x += (0.50 * fs * len(plain) + 7) / plot_w
        xmax = max(xmax, x)
    x = xmax
    assert x < 1.0 + M["r"] / plot_w, f"key too wide ({x:.3f})"
    fig.update_layout(width=W_PX, height=H_PX, margin=dict(**M, autoexpand=False),
                      paper_bgcolor="white", plot_bgcolor="white", showlegend=False,
                      font=dict(family=C.FONT, color=C.COL_TEXT, size=fs), shapes=shapes, annotations=annos)
    return fig
