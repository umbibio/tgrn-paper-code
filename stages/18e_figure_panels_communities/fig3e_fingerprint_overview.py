"""Fig 3E, upper part: how a factor's regulatory fingerprint R is read from the consensus network and
how two fingerprints give one edge of the regulator-similarity network.

Port of the "--fp3e-pairs --kz-cube --kz-steps34" build (v3) of fig3/scripts/build_fingerprint_overview.py
(see NOTICE.txt of this stage). Only the code of that build is kept.

  1  Factor slice      the consensus map (factor x window x gene, R layer) as the cube of Fig 5A
                       (shared_cube.py), sliced by factor: the two factors of the worked pair.
  2  R fingerprints    worked pair AAF1 and AP2XI-5 in one window (WINDOW, 3.25 h): each edge
                       enters as sqrt(|w|) in its sign channel, activation up (blue), repression down
                       (red). The product row is sqrt|w_a| x sqrt|w_b| for the genes that the two
                       factors regulate in the same direction (genes with opposite signs or one
                       factor only give 0). Genes: the union of the two factors' targets in that
                       window, in groups (same sign, opposite sign, AAF1 only, AP2XI-5 only), sorted
                       by size in each group.
  3  Compare by angle  cos(theta) = sum(product) / (|f_a| |f_b|), closeness = 1 - theta / (pi/2).
  4  Calibrate, call   the null number line (null range, null mean, null 99th percentile, the 0.30
                       floor, observed c) and the four gates of the call (method.json "active_snapshot").
  rows                 the per-window calls of the three highlighted pairs, four cells under each of
                       the six 1 h blocks of the circles below (fig3e_coreg_networks.py).

The script derives dot and both squared norms of every window from the network again (assert, 1e-9).
Every number in the panel is the stored pair_frames.csv.gz value.

Data:
  data/consensus/front_rea__cons50/network_wide.csv.gz       consensus edges (308,098)
  data/consensus/front_rea__cons50/clusters/ml_rea_dtc_eunone_lkaverage_cons/labels.csv.gz   4,619 genes
  data/coregulation/support_adjusted_regulator_similarity_v1/{pair_frames.csv.gz, method.json, params.json}
  data/coregulation/integrated_regulator_network_v2_1/pairs.csv.gz   (similarity_family check)

Geometry: px data coordinates (1 unit = 1 px, zero margins). The drawing functions measure y down
from the top edge. The cells of the call rows sit under the block chips of the circles (cell
c * 104 + 2 to + 100 px).
"""
from __future__ import annotations

import json
import math

import numpy as np
import pandas as pd
import plotly.graph_objects as go

import shared_cube
from common import DATA
from fig_fonts import PLOTLY_FONT
from legacy_csv import legacy_float, read_csv
from tgrn_paper.figures.palette import ACT, REP

RUN = DATA / "consensus" / "front_rea__cons50"
SIM = DATA / "coregulation" / "support_adjusted_regulator_similarity_v1"
PAIRS = DATA / "coregulation" / "integrated_regulator_network_v2_1" / "pairs.csv.gz"

FA, FB = "AAF1", "AP2XI-5"
PAIR_ID = "AAF1__AP2XI-5"
WINDOW = 3.25                 # time (h) of the window of the worked angle

W_PX = 624                    # = the width of the circles (fig4_layout.I_W)
H_PX_V2 = 138
STRIP_CELL_W = W_PX / 6.0     # block columns of the circles (chip x0 = c * cell_w + 2, width cell_w - 4)


def pt_px(points):
    return round(points * 4.0 / 3.0, 2)


FS_HEAD = pt_px(7.0)
FS_BODY = pt_px(6.0)
COL_TEXT = "#0b0b0b"
COL_TEXT_SEC = "#52514e"
COL_RULE = "#9a9a9a"
COL_GRID = "#d9d9d9"
COL_ARROW = "#6b6b6b"
ACCENT = "#c2185b"            # highlighted pair (fig3e_coreg_networks.ACCENT)

PAIR_ROWS = [                 # (pair_id, label, color)
    ("AAF1__AP2XI-5", "AAF1–AP2XI-5", "#c2185b"),
    ("Cdc5__SNIP1", "Cdc5–SNIP1", "#7a4800"),
    ("DMAP1__EPL1", "DMAP1–EPL1", "#827fed"),
]


# ===========================================================================
# data
# ===========================================================================
def read_network():
    """(edge count of the whole network, wide table of the rows of FA and FB). The edge weights of the
    two rows are parsed as pandas 3.0 parsed them (legacy_csv)."""
    path = RUN / "network_wide.csv.gz"
    net = pd.read_csv(path)
    n_edges = int(net.iloc[:, 2:].notna().to_numpy().sum())
    keep = net.source_ids.isin([FA, FB]).to_numpy()
    del net
    s = pd.read_csv(path, dtype=str, keep_default_na=False)[keep].reset_index(drop=True)
    wide = s[["time", "source_ids"]].copy()
    vals = {c: [legacy_float(v) for v in s[c].to_numpy()] for c in s.columns[2:]}
    wide = pd.concat([wide, pd.DataFrame(vals)], axis=1)
    return n_edges, wide


def load():
    method = json.load(open(SIM / "method.json"))
    params = json.load(open(SIM / "params.json"))
    assert params["r_layer_transform"] == "sqrt" and params["network"] == "rea_cons50"
    assert method["closeness"] == "1-(2/pi)acos(nonnegative signed-channel cosine)"

    n_edges, net = read_network()
    genes = pd.read_csv(RUN / "clusters" / "ml_rea_dtc_eunone_lkaverage_cons" / "labels.csv.gz").target_ids.tolist()
    assert len(genes) == 4619
    assert n_edges == 308098
    net = net.assign(t=net["time"].str.slice(5, -1).astype(float))

    def slice_(f):
        return net[net.source_ids == f].set_index("t")[genes].sort_index()

    a, b = slice_(FA), slice_(FB)
    assert len(a) == len(b) == 24

    pf = read_csv(SIM / "pair_frames.csv.gz")
    fr = pf[(pf.pair_id == PAIR_ID) & (pf.frame_id != "all")].sort_values("time").reset_index(drop=True)
    assert len(fr) == 24 and fr.scoreable.all()

    # ---- stored dot / squared norms == the sqrt-weight two-channel products, every window
    sa, sb = np.sign(a.to_numpy()) * np.sqrt(np.abs(a.to_numpy())), np.sign(b.to_numpy()) * np.sqrt(np.abs(b.to_numpy()))

    def P(x):
        return np.nan_to_num(np.fmax(x, 0.0))

    def N(x):
        return np.nan_to_num(np.fmax(-x, 0.0))

    dot = (P(sa) * P(sb) + N(sa) * N(sb)).sum(axis=1)
    na, nb = (P(sa) ** 2 + N(sa) ** 2).sum(axis=1), (P(sb) ** 2 + N(sb) ** 2).sum(axis=1)
    assert np.allclose(dot, fr["dot"], atol=1e-9) and np.allclose(na, fr.norm_a, atol=1e-9) \
        and np.allclose(nb, fr.norm_b, atol=1e-9), "stored dot/norms are not the sqrt R-layer products"
    cos = np.clip(fr["dot"] / np.sqrt(fr.norm_a * fr.norm_b), 0, 1)
    assert np.allclose((2 / np.pi) * np.arcsin(cos), fr.closeness_observed, atol=1e-12)

    # ---- the worked window: union of the two factors' targets, grouped and ordered
    ti = int(np.flatnonzero(np.isclose(a.index.to_numpy(), WINDOW))[0])
    wa, wb = a.iloc[ti].to_numpy(dtype=float), b.iloc[ti].to_numpy(dtype=float)
    has_a, has_b = np.isfinite(wa), np.isfinite(wb)
    keep = has_a | has_b
    g = pd.DataFrame(dict(gene_id=np.array(genes)[keep], w_a=wa[keep], w_b=wb[keep]))
    g["f_a"] = np.sign(g.w_a) * np.sqrt(np.abs(g.w_a))
    g["f_b"] = np.sign(g.w_b) * np.sqrt(np.abs(g.w_b))
    same = np.isfinite(g.w_a) & np.isfinite(g.w_b) & (np.sign(g.w_a) == np.sign(g.w_b))
    opp = np.isfinite(g.w_a) & np.isfinite(g.w_b) & (np.sign(g.w_a) != np.sign(g.w_b))
    g["group"] = np.select([same & (g.w_a > 0), same & (g.w_a < 0), opp, np.isfinite(g.w_a)],
                           ["shared_activation", "shared_repression", "shared_opposite", f"{FA}_only"],
                           default=f"{FB}_only")
    g["product"] = np.where(same, np.abs(g.f_a.fillna(0)) * np.abs(g.f_b.fillna(0)), 0.0)
    g["product_signed"] = np.where(same, np.sign(g.w_a.fillna(0)) * g["product"], 0.0)
    g["size_key"] = np.where(same, g["product"], np.fmax(np.abs(g.f_a.fillna(0)), np.abs(g.f_b.fillna(0))))
    order = ["shared_activation", "shared_repression", "shared_opposite", f"{FA}_only", f"{FB}_only"]
    g["group_rank"] = g.group.map({k: i for i, k in enumerate(order)})
    g = g.sort_values(["group_rank", "size_key"], ascending=[True, False]).reset_index(drop=True)
    g.insert(0, "window_h", WINDOW)
    row = fr.iloc[ti]
    assert abs(g["product"].sum() - row["dot"]) < 1e-9
    assert abs((g.f_a.fillna(0) ** 2).sum() - row.norm_a) < 1e-9 and abs((g.f_b.fillna(0) ** 2).sum() - row.norm_b) < 1e-9
    assert int((same | opp).sum()) == int(row.shared_accepted_n)

    # ---- calls per window and per block (the rule of the circles)
    calls = fr[["time", "dot", "norm_a", "norm_b", "closeness_observed", "null_q99", "excess_closeness",
                "support_residual_excess", "active"]].copy()
    calls.insert(0, "pair_id", PAIR_ID)
    calls["block"] = (calls.time // 1).astype(int)
    blk = calls.groupby("block").active.agg(["sum", "count"])
    calls["block_called"] = calls.block.map(blk["sum"])
    calls["block_edge_solid"] = calls.block_called >= 2
    pairs = pd.read_csv(PAIRS)
    assert bool(pairs.set_index("pair_id").similarity_family[PAIR_ID])

    cos_w = float(row["dot"] / math.sqrt(row.norm_a * row.norm_b))
    summary = dict(
        pair=PAIR_ID, window_h=WINDOW, consensus_edges=n_edges, genes_roster=len(genes),
        targets_a=int(has_a.sum()), targets_b=int(has_b.sum()), union=int(keep.sum()),
        shared=int((same | opp).sum()), shared_same_sign=int(same.sum()), shared_opposite=int(opp.sum()),
        only_a=int((g.group == f"{FA}_only").sum()), only_b=int((g.group == f"{FB}_only").sum()),
        dot=float(row["dot"]), norm2_a=float(row.norm_a), norm2_b=float(row.norm_b), cos=cos_w,
        theta_deg=math.degrees(math.acos(cos_w)), closeness=float(row.closeness_observed),
        active=bool(row.active), windows_called=int(calls.active.sum()),
        blocks_called=";".join(f"{b}-{b + 1}h:{int(blk.loc[b, 'sum'])}/4" for b in blk.index),
        r_layer_transform=params["r_layer_transform"], closeness_rule=method["closeness"],
        call_rule=method["active_snapshot"],
    )
    # per-window calls of the three highlighted pairs (stored flags)
    rows_ = []
    for pid, lab, col in PAIR_ROWS:
        fp = pf[(pf.pair_id == pid) & (pf.frame_id != "all")].sort_values("time")
        assert len(fp) == 24 and fp.scoreable.all(), pid
        assert bool(pairs.set_index("pair_id").similarity_family[pid]), pid
        c_ = fp[["pair_id", "time", "closeness_observed", "null_q99", "active"]].copy()
        c_["block"] = (c_.time // 1).astype(int)
        c_["block_called"] = c_.block.map(c_.groupby("block").active.sum())
        c_["block_edge_solid"] = c_.block_called >= 2
        c_["label"], c_["color"] = lab, col
        rows_.append(c_)
    pair_calls = pd.concat(rows_, ignore_index=True)
    n_called = pair_calls.groupby("pair_id").active.sum().to_dict()
    assert n_called == {"AAF1__AP2XI-5": 18, "Cdc5__SNIP1": 3, "DMAP1__EPL1": 24}, n_called
    cdc = pair_calls[(pair_calls.pair_id == "Cdc5__SNIP1") & pair_calls.active].time.tolist()
    assert np.allclose(cdc, [0.25, 5.25, 5.50]), cdc
    assert (pair_calls[pair_calls.pair_id == PAIR_ID].active.to_numpy() == calls.active.to_numpy()).all()
    summary["pair_windows_called"] = ";".join(f"{k}:{v}/24" for k, v in n_called.items())
    summary["cdc5_snip1_windows_h"] = ";".join(f"{t:.2f}" for t in cdc)
    # steps 3 and 4: the null and the four gates of the worked window (stored values)
    gates = dict(closeness=0.30, excess=0.10, residual=0.02)
    assert method["active_snapshot"] == ("scoreable; observed closeness >= pair/time null q99; closeness>=0.30; "
                                         "excess closeness>=0.10; support-trend residual>=0.02")
    assert method["null"].startswith("per-time Curveball accepted-mask randomization with exact row/column margins")
    assert params["B"] == 1000
    c_, nm, q99 = float(row.closeness_observed), float(row.null_mean), float(row.null_q99)
    ex_, res_ = float(row.excess_closeness), float(row.support_residual_excess)
    assert abs(ex_ - (c_ - nm)) < 1e-5
    assert bool(row.scoreable) and bool(row.active) and c_ >= q99 and c_ >= gates["closeness"] \
        and ex_ >= gates["excess"] and res_ >= gates["residual"]
    assert abs(math.degrees(math.acos(cos_w)) - 90 * (1 - c_)) < 1e-6
    summary.update(null_B=int(params["B"]), null_mean=nm, null_q99=q99, null_max=float(row.null_max),
                   excess_closeness=ex_, support_residual=res_, gate_closeness=gates["closeness"],
                   gate_excess=gates["excess"], gate_residual=gates["residual"],
                   unit_length_a=math.sqrt(float(row.norm_a)), unit_length_b=math.sqrt(float(row.norm_b)))
    return dict(genes=g, calls=calls, s=summary, pair_calls=pair_calls)


# ===========================================================================
# drawing (px, y measured DOWN from the top edge)
# ===========================================================================
class Canvas:
    def __init__(self, w, h):
        self.w, self.h = w, h
        self.fig = go.Figure()
        self.shapes = []
        self.fig.update_xaxes(range=[0, w], visible=False, showgrid=False, zeroline=False, constrain="domain")
        self.fig.update_yaxes(range=[0, h], visible=False, showgrid=False, zeroline=False,
                              scaleanchor="x", scaleratio=1, constrain="domain")
        self.fig.update_layout(width=w, height=h, margin=dict(l=0, r=0, t=0, b=0), plot_bgcolor="white",
                               paper_bgcolor="white", showlegend=False, font=dict(family=PLOTLY_FONT))

    def Y(self, y):
        return self.h - y

    def text(self, x, y, s, size=FS_BODY, color=COL_TEXT, xanchor="left", yanchor="top", angle=0):
        self.fig.add_annotation(x=x, y=self.Y(y), text=s, showarrow=False, xanchor=xanchor, yanchor=yanchor,
                                textangle=angle, font=dict(size=size, color=color), borderpad=0, borderwidth=0)

    def rect(self, x0, y0, x1, y1, fill=None, line=None, lw=0.6, opacity=1.0):
        self.shapes.append(dict(type="rect", xref="x", yref="y", x0=x0, x1=x1, y0=self.Y(y1), y1=self.Y(y0),
                                fillcolor=fill or "rgba(0,0,0,0)", opacity=opacity, layer="above",
                                line=dict(width=lw if line else 0, color=line or "rgba(0,0,0,0)")))

    def line(self, x0, y0, x1, y1, color=COL_RULE, lw=0.6, dash="solid"):
        self.shapes.append(dict(type="line", xref="x", yref="y", x0=x0, x1=x1, y0=self.Y(y0), y1=self.Y(y1),
                                layer="above", line=dict(width=lw, color=color, dash=dash)))

    def poly(self, pts, fill=None, line=None, lw=0.6, opacity=1.0, closed=True):
        d = "M " + " L ".join(f"{x:.2f},{self.Y(y):.2f}" for x, y in pts) + (" Z" if closed else "")
        self.shapes.append(dict(type="path", xref="x", yref="y", path=d, fillcolor=fill or "rgba(0,0,0,0)",
                                opacity=opacity, layer="above",
                                line=dict(width=lw if line else 0, color=line or "rgba(0,0,0,0)")))

    def arrow(self, x0, y0, x1, y1, color=COL_ARROW, lw=0.9, head=4.0):
        ang = math.atan2(y1 - y0, x1 - x0)
        bx, by = x1 - head * math.cos(ang), y1 - head * math.sin(ang)
        self.line(x0, y0, bx, by, color=color, lw=lw)
        px, py = -math.sin(ang) * head * 0.5, math.cos(ang) * head * 0.5
        self.poly([(x1, y1), (bx + px, by + py), (bx - px, by - py)], fill=color)

    def finish(self):
        self.fig.update_layout(shapes=self.shapes)
        return self.fig


def head(cv, x, y, num, title):
    cv.text(x, y, f"<b>{num}</b>  <b>{title}</b>", size=FS_HEAD)


def signed_area(cv, xs, vals, y0, half, vmax):
    """Step-area profile of one fingerprint row: value > 0 up (ACT), < 0 down (REP);
    xs = len(vals) + 1 bin edges."""
    for sign, col in ((1, ACT), (-1, REP)):
        v = np.where(np.sign(vals) == sign, np.abs(vals), 0.0) / vmax * half
        if not v.any():
            continue
        pts = [(xs[0], y0)]
        for k in range(len(v)):
            yk = y0 - sign * v[k]
            pts += [(xs[k], yk), (xs[k + 1], yk)]
        pts += [(xs[-1], y0)]
        cv.poly(pts, fill=col, line=None)
    cv.line(xs[0], y0, xs[-1], y0, color=COL_RULE, lw=0.4)


def draw(d):
    cv = Canvas(W_PX, H_PX_V2)
    s, g = d["s"], d["genes"]

    # ---------------- 1  factor slice (the cube shared with Fig 5A step 1) ----------------
    head(cv, 22, 3, "1", "Factor slice")
    cv.text(22, 13, "consensus map, R layer", color=COL_TEXT_SEC)
    fx0, fy0 = 22.0, 38.0
    row_y = {FA: 33.0, FB: 52.0}        # the slabs' back ends sit level with the fingerprint rows of step 2
    geo = shared_cube.draw_cube(cv, fx0, fy0, factor_rows=(4, 13), color=ACCENT, fs=FS_BODY,
                                labels=dict(factors="21 factors", windows="24 windows",
                                            genes=f"{4713:,} genes"))
    assert abs(fy0 + 4 * shared_cube.CELL + shared_cube.CELL / 2 + geo["dy"] - row_y[FA]) < 1.01
    assert abs(fy0 + 13 * shared_cube.CELL + shared_cube.CELL / 2 + geo["dy"] - row_y[FB]) < 1.01
    fw, dvx = geo["w"], geo["dx"]

    # ---------------- 2  R fingerprints in one window ----------------
    c2 = 116.0
    gx0, gx1 = 156.0, 352.0
    head(cv, c2, 3, "2", f"R fingerprints, window {WINDOW:.2f} h")
    cv.text(c2, 13, "edge weight w enters as √|w|; <span style='color:%s'>activation</span> up, "
            "<span style='color:%s'>repression</span> down" % (ACT, REP), color=COL_TEXT_SEC)
    n = len(g)
    xs = np.linspace(gx0, gx1, n + 1)
    vmax = float(np.nanmax(np.abs(np.r_[g.f_a.dropna(), g.f_b.dropna()])))
    half = 7.5
    for f, vals in ((FA, g.f_a.fillna(0).to_numpy()), (FB, g.f_b.fillna(0).to_numpy())):
        ry = row_y[f]
        signed_area(cv, xs, vals, ry, half, vmax)
        cv.text(gx0 - 3, ry, f"<b>{f}</b>", color=ACCENT, xanchor="right", yanchor="middle")
        cv.arrow(fx0 + fw + dvx + 3, ry, gx0 - 3 - (27 if f == FA else 36), ry, lw=0.7, head=3.0)
    py = 71.0
    pmax = float(g["product"].max())
    signed_area(cv, xs, g.product_signed.to_numpy(), py, 6.5, pmax)
    cv.text(gx0 - 3, py - 3.5, "product", color=COL_TEXT, xanchor="right", yanchor="middle")
    cv.text(gx0 - 3, py + 4.5, "same sign", color=COL_TEXT_SEC, xanchor="right", yanchor="middle")
    # group brackets under the product row
    by = 80.0
    grp = [("shared_activation", "shared_repression", "same sign"), ("shared_opposite",), (f"{FA}_only",),
           (f"{FB}_only",)]
    labels = {f"{FA}_only": f"{FA} only", f"{FB}_only": f"{FB} only ({s['only_b']})", "shared_opposite": None}
    for k, gg in enumerate(grp):
        idx = np.flatnonzero(g.group.isin(gg[:2] if len(gg) == 3 else gg).to_numpy())
        if not len(idx):
            continue
        xa, xb = xs[idx[0]] + 0.4, xs[idx[-1] + 1] - 0.4
        cv.line(xa, by, xb, by, color=COL_TEXT_SEC, lw=0.6)
        for xx in (xa, xb):
            cv.line(xx, by - 1.8, xx, by, color=COL_TEXT_SEC, lw=0.6)
        lab = gg[2] if len(gg) == 3 else labels[gg[0]]
        if lab:
            cv.text((xa + xb) / 2, by + 1.0, lab, color=COL_TEXT_SEC, xanchor="center")
    for gx in (gx0, gx1):
        cv.line(gx, 24, gx, by - 3, color=COL_GRID, lw=0.4)

    draw_kz_steps34(cv, s, gx1)
    return draw_pair_rows(cv, d["pair_calls"])


def circle(cv, x, y, r, fill, n=24):
    cv.poly([(x + r * math.cos(2 * math.pi * k / n), y + r * math.sin(2 * math.pi * k / n)) for k in range(n)],
            fill=fill, line="white", lw=0.3)


def draw_kz_steps34(cv, s, gx1):
    """Steps 3 and 4. All numbers are the stored values of the worked window (load(): pair_frames.csv.gz,
    params.json, method.json); theta from the stored dot and norms, = 90 (1 - closeness)."""
    lp = 8.5
    fs4 = pt_px(5.5)                        # step 4 body: 5.5 pt
    ua, ub = s["unit_length_a"], s["unit_length_b"]

    # ---------------- 3  compare by angle ----------------
    c3 = 364.0
    cv.arrow(gx1 + 2, 52, c3 - 2, 52, lw=0.8, head=3.5)
    head(cv, c3, 3, "3", "Compare by angle")
    cv.text(c3, 13, "unit-length fingerprints", color=COL_TEXT_SEC)
    th = math.radians(s["theta_deg"])
    ox, oy, ln = c3 + 2, 55.0, 28.0
    a_b = math.radians(6.0)
    for a, lab in ((a_b + th, FA), (a_b, FB)):
        tx, ty = ox + ln * math.cos(a), oy - ln * math.sin(a)
        cv.arrow(ox, oy, tx, ty, color=ACCENT, lw=1.0, head=3.5)
        cv.text(tx + 2, ty, f"<b>{lab}</b>", color=ACCENT, yanchor="middle")
    arc = [(ox + 10 * math.cos(a_b + th * i / 16), oy - 10 * math.sin(a_b + th * i / 16)) for i in range(17)]
    cv.poly(arc, line=COL_TEXT, lw=0.5, closed=False)
    am = a_b + th / 2
    cv.text(ox + 12 * math.cos(am), oy - 12 * math.sin(am) + 1, f"θ = {s['theta_deg']:.0f}°", color=COL_TEXT,
            yanchor="bottom")
    rx = c3 + 77
    for k, t_ in enumerate(["unit length:", "|f| = √Σ|w|", f"{FA}  {ua:.1f}", f"{FB}  {ub:.1f}"]):
        cv.text(rx, 21.5 + k * 9.5, t_, color=COL_TEXT_SEC)
    y3 = 61.0
    cv.text(c3, y3, f"Σ same-sign product = {s['dot']:.1f}", color=COL_TEXT)
    cv.text(c3, y3 + lp, f"cos θ = {s['dot']:.1f} / ({ua:.1f} × {ub:.1f}) = {s['cos']:.2f}", color=COL_TEXT)
    cv.text(c3, y3 + 2 * lp, f"closeness <i>c</i> = 1 − θ/(π/2) = "
            f"<b><span style='color:{ACCENT}'>{s['closeness']:.2f}</span></b>", color=COL_TEXT)
    cv.text(c3, y3 + 3 * lp, "<i>c</i> = 0, none shared; <i>c</i> = 1, identical", color=COL_TEXT_SEC)

    # ---------------- 4  calibrate and call ----------------
    c4, x1 = 497.0, 622.0
    cv.line(c4 - 4, 4, c4 - 4, 100, color=COL_GRID, lw=0.6)
    head(cv, c4, 3, "4", "Calibrate and call")
    cv.text(c4, 13, "per window, against the null", color=COL_TEXT_SEC)
    # number line: labels above (null mean, observed c) and below (null 99th percentile, floor); 0 and 0.5
    # at the ends of the axis
    ax0, ax1, ay = c4 + 8, x1 - 13, 34.0
    ax_max = 0.5
    sc = (ax1 - ax0) / ax_max

    def X(v):
        return ax0 + v * sc

    q99_dy = 0.0
    cv.rect(X(0), ay - 2.5, X(s["null_max"]), ay + 2.5, fill="#e6e6e6")          # null range (0 .. null max)
    cv.line(ax0, ay, ax1, ay, color=COL_TEXT_SEC, lw=0.6)
    for v in (0, ax_max):
        cv.line(X(v), ay - 1.5, X(v), ay + 1.5, color=COL_TEXT_SEC, lw=0.5)
    cv.text(ax0 - 2, ay, "0", size=fs4, color=COL_TEXT_SEC, xanchor="right", yanchor="middle")
    cv.text(ax1 + 2, ay, f"{ax_max:g}", size=fs4, color=COL_TEXT_SEC, yanchor="middle")
    cv.line(X(s["null_mean"]), 29.0, X(s["null_mean"]), ay + 1.5, color=COL_TEXT, lw=0.8)
    cv.line(X(s["null_q99"]), ay - 1.5, X(s["null_q99"]), ay + 4.5 + q99_dy, color=COL_TEXT, lw=0.8)
    cv.line(X(s["gate_closeness"]), ay - 3.5, X(s["gate_closeness"]), ay + 4.5, color=COL_TEXT, lw=0.7, dash="dot")
    cv.line(X(s["closeness"]), ay - 2.0, X(s["closeness"]), 29.0, color=ACCENT, lw=0.6)
    circle(cv, X(s["closeness"]), ay, 2.0, ACCENT)
    cv.text(X(s["null_mean"]) - 2, 21.0, f"null mean {s['null_mean']:.2f}", size=fs4, color=COL_TEXT_SEC,
            xanchor="center")
    cv.text(X(s["closeness"]) + 2, 21.0, f"<b><i>c</i> = {s['closeness']:.2f}</b>", size=fs4, color=ACCENT,
            xanchor="center")
    cv.text(X(s["null_q99"]), ay + 5.0 + q99_dy, f"99th pct {s['null_q99']:.2f}", size=fs4, color=COL_TEXT_SEC,
            xanchor="center")
    cv.text(X(s["gate_closeness"]) + 1, ay + 5.0, f"floor {s['gate_closeness']:.2f}", size=fs4,
            color=COL_TEXT_SEC, xanchor="left")
    rows4 = [(f"null: {s['null_B']:,} randomized networks", COL_TEXT_SEC),
             ("keeping each factor's target count", COL_TEXT_SEC),
             ("and each gene's regulator count", COL_TEXT_SEC),
             ("called when all hold:", COL_TEXT),
             (f"<i>c</i> ≥ null 99th pct;  <i>c</i> ≥ {s['gate_closeness']:.2f};", COL_TEXT),
             (f"<i>c</i> − null mean ≥ {s['gate_excess']:.2f} (here {s['excess_closeness']:.2f});", COL_TEXT),
             (f"support residual ≥ {s['gate_residual']:.2f} (here {s['support_residual']:.2f})", COL_TEXT)]
    for k, (t_, col) in enumerate(rows4):
        cv.text(c4, 46.5 + (q99_dy + 1.0 if q99_dy else 0.0) + 8.2 * k, t_, size=fs4, color=col)


def draw_pair_rows(cv, pc):
    """One row of 24 called / not-called cells per highlighted pair, in the pair's color, four cells
    under each of the six 1 h blocks of the circles; a label line above each row."""
    y0, pitch, lab_h, cell_h = 98.0, 13.4, 7.8, 5.0
    fs = pt_px(5.0)
    for k, (pid, lab, col) in enumerate(PAIR_ROWS):
        sub = pc[pc.pair_id == pid].sort_values("time")
        yl = y0 + k * pitch
        cv.text(2, yl, f"<b>{lab}</b>  {int(sub.active.sum())}/24", size=fs, color=col)
        legend = {0: "per-window calls (1 h windows, starting every 15 min)",
                  1: "filled, called;  open, not called;  black outline, the 3.25 h window of steps 2–3"}
        if k in legend:
            cv.text(STRIP_CELL_W + 2, yl, legend[k], size=fs, color=COL_TEXT_SEC)
        yc = yl + lab_h
        for _, r in sub.iterrows():
            blk = int(r.block)
            j = int(round((r.time - blk) / 0.25))
            x0 = blk * STRIP_CELL_W + 2 + j * (STRIP_CELL_W - 4) / 4 + 0.8
            x1 = x0 + (STRIP_CELL_W - 4) / 4 - 1.6
            if r.active:
                cv.rect(x0, yc, x1, yc + cell_h, fill=col, line=col, lw=0.5, opacity=0.85)
            else:
                cv.rect(x0, yc, x1, yc + cell_h, fill="white", line=col, lw=0.6)
            if pid == PAIR_ID and abs(r.time - WINDOW) < 1e-9:
                cv.rect(x0 - 1.0, yc - 1.0, x1 + 1.0, yc + cell_h + 1.0, line=COL_TEXT, lw=0.9)
    return cv.finish()
