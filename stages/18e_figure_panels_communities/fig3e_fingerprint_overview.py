"""Fig 3E: how a factor's regulatory fingerprint R is read from the consensus network, how two
fingerprints give one edge of the regulator-similarity network, and the network of one 1 h block.

Port of the "--rearr2" build of fig3/scripts/build_fingerprint_overview.py (2026-12-10, see NOTICE.txt
of this stage). The v8 manuscript places this build as the upper part of Fig 3E. Only the code of that
build is kept. The flag sets the worked pair (HDAC3 and MORC), the cube of step 1, steps 3 and 4 of the
v3 build and the circle of step 4.

  1  Factor slice      the consensus map (factor x window x gene, R layer) as the cube of Fig 3F
                       (shared_cube.py), sliced by factor: the two factors of the worked pair.
  2  R fingerprints    worked pair HDAC3 and MORC in one window (WINDOW, picked by WINDOW_RULE): each
                       edge enters as sqrt(|w|) in its sign channel, activation up (blue), repression
                       down (red). The product row is sqrt|w_a| x sqrt|w_b| for the genes that the two
                       factors regulate in the same direction (genes with opposite signs or one factor
                       only give 0). Genes: the union of the two factors' targets in that window, in
                       groups (same sign, opposite sign, HDAC3 only, MORC only), sorted by size in each
                       group.
  3  Compare by angle  cos(theta) = sum(product) / (|f_a| |f_b|), closeness = 1 - theta / (pi/2).
  4  Similarity circle the regulator-similarity network of the 1 h block that holds the worked window.
                       The construction is that of the six-block circles of Fig 5A (coreg_networks.py,
                       one more module instance): similarity-family pairs, an edge when the pair is
                       called in at least 2 of the 4 windows of the block, opacity by the fraction
                       called, node order by CUT&RUN peaks. The worked pair is the only colored edge.

The worked window is not fixed: WINDOW_RULE picks the called window with the largest excess closeness.
The rule must give 3.25 h for AAF1 and AP2XI-5 (the fixed window of the v3 build). The script derives
dot and both squared norms of every window from the network again (assert, 1e-9). Every number in the
panel is the stored pair_frames.csv.gz value.

Changes to the copy:
  * The original checked the drawn edges of the circle against the edge table of the six-block strip
    (fig4/out). verify.py makes this check against the reference of that table.
  * The second instance of the circle code is coreg_networks.py of this stage, not the original script.

Data:
  data/consensus/front_rea__cons50/network_wide.csv.gz       consensus edges (308,098)
  data/consensus/front_rea__cons50/clusters/ml_rea_dtc_eunone_lkaverage_cons/labels.csv.gz   4,619 genes
  data/coregulation/support_adjusted_regulator_similarity_v1/{pair_frames.csv.gz, method.json, params.json}
  data/coregulation/integrated_regulator_network_v2_1/pairs.csv.gz   (similarity_family check)
  data/cnr/ (CUT&RUN peak counts, for the node order of the circle)

Geometry: px data coordinates (1 unit = 1 px, zero margins). The drawing functions measure y down
from the top edge. The circle of step 4 uses the y-up px of the circle code.
"""
from __future__ import annotations

import importlib.util
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go

import shared_cube
from common import DATA
from fig_fonts import PLOTLY_FONT, RL_BOLD, RL_FONT, register_reportlab, rl_width
from legacy_csv import legacy_float, read_csv
from tgrn_paper.figures.palette import ACT, REP

RUN = DATA / "consensus" / "front_rea__cons50"
SIM = DATA / "coregulation" / "support_adjusted_regulator_similarity_v1"
PAIRS = DATA / "coregulation" / "integrated_regulator_network_v2_1" / "pairs.csv.gz"

FA, FB = "HDAC3", "MORC"      # REARR_PAIR of the original
PAIR_ID = "HDAC3__MORC"
WINDOW = None                 # time (h) of the window of the worked angle, set by load() (WINDOW_RULE)
WINDOW_RULE = "called window with the largest excess closeness (c - null mean)"
OLD_PAIR, OLD_WINDOW = "AAF1__AP2XI-5", 3.25   # the rule must give the fixed window of the v3 build

W_PX = 624                    # = the width of the six-block circles (fig4_layout.I_W)
H_PX = 128                    # H_PX_REARR2 of the original


def pt_px(points):
    return round(points * 4.0 / 3.0, 2)


FS_HEAD = pt_px(7.0)
FS_BODY = pt_px(6.0)
COL_TEXT = "#0b0b0b"
COL_TEXT_SEC = "#52514e"
COL_RULE = "#9a9a9a"
COL_GRID = "#d9d9d9"
COL_ARROW = "#6b6b6b"
ACCENT = "#c2185b"            # the worked pair (coreg_networks.ACCENT)
EDGE_GRAY = "#6b6b6b"         # REARR2_EDGE_GRAY: the other drawn edges of the circle
C4 = 496.0                    # step 4 column: x from here to W_PX - 1 (the step divider stays at 493)
CIRCLE_TOP = 40.0             # circle region: y from here to the canvas bottom (below header + 3 key lines)

PAIR_ROWS = [(PAIR_ID, f"{FA}–{FB}", ACCENT)]   # (pair_id, label, color)
_CN = None


def coreg():
    """The circle code (coreg_networks.py) as a second module instance, with the worked pair as the only
    highlighted pair. The instance of Fig 5A keeps its three pairs."""
    global _CN
    if _CN is None:
        spec = importlib.util.spec_from_file_location("_coreg_networks_fig3e",
                                                      Path(__file__).with_name("coreg_networks.py"))
        _CN = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(_CN)
        _CN.HIGHLIGHT_EDGES = [(FA, FB)]
        _CN.HIGHLIGHT_NODES = {FA, FB}
        _CN.HIGHLIGHT_PIDS = {PAIR_ID}
        _CN.NODE_COLORS = {FA: ACCENT, FB: ACCENT}
        assert _CN.ACCENT == ACCENT and _CN._pid(FA, FB) == PAIR_ID
    return _CN


def load_circle():
    """The block of the six-block circles that holds the worked window, and its edges (the rule of the
    circles, computed again)."""
    cn = coreg()
    centre = WINDOW + 0.125                 # load_pair_frames: windows are 0.25 h apart, centre = start + 0.125
    hits = [b for b in cn.BLOCKS_6EQUAL if b[1] <= centre < b[2]]
    assert len(hits) == 1, hits             # the window lies in exactly one block (no tie to resolve)
    name, lo, hi = hits[0]
    assert cn.assign_block(centre, cn.BLOCKS_6EQUAL) == name
    pairs = cn.load_pairs()
    fam = set(pairs.pair_id[pairs.similarity_family])
    assert PAIR_ID in fam
    pf = cn.load_pair_frames()
    pf = pf[pf.pair_id.isin(fam)].copy()
    pf["block"] = pf["centre_h"].apply(lambda c: cn.assign_block(c, cn.BLOCKS_6EQUAL))
    sub = pf[pf.block == name]
    wins = sorted(sub.time.unique())
    assert len(wins) == 4 and WINDOW in wins, wins
    agg = sub.groupby(["pair_id", "regulator_a", "regulator_b"])["active"].agg(["sum", "count"]).reset_index()
    assert (agg["count"] == 4).all()
    agg["fraction"] = agg["sum"] / agg["count"]
    agg["highlighted"] = agg.pair_id == PAIR_ID
    agg["drawn"] = (agg.fraction >= 0.5) | agg.highlighted
    hrow = agg[agg.highlighted].iloc[0]
    assert hrow.fraction >= 0.5, "worked pair not called in >= 2 of the block's windows"
    agg["color"] = np.where(agg.highlighted, ACCENT, np.where(agg.drawn, EDGE_GRAY, ""))
    agg["opacity"] = [1.0 if h else (float(np.interp(f, [0.5, 1.0], [0.35, 1.0])) if d else 0.0)
                      for h, d, f in zip(agg.highlighted, agg.drawn, agg.fraction)]
    # no non-family pair reaches the rule in this block either (the key says "other pairs")
    pa = cn.load_pair_frames()
    pa = pa[(pa.centre_h >= lo) & (pa.centre_h < hi)]
    fa = pa.groupby("pair_id").active.mean()
    assert set(fa[fa >= 0.5].index) == set(agg.pair_id[agg.drawn])
    nodes = {FA, FB}
    for r in agg[agg.drawn].itertuples():
        nodes.update((r.regulator_a, r.regulator_b))
    agg.insert(0, "block", name)
    return dict(block=name, windows=wins, edges=agg, nodes=nodes)


def pick_window(fr):
    """WINDOW_RULE on the 24 window rows of one pair (pair_frames.csv.gz)."""
    called = fr[fr.active.astype(bool)]
    assert len(called), "no called window"
    best = called.excess_closeness.max()
    assert (np.abs(called.excess_closeness - best) < 1e-12).sum() == 1, "tie in excess closeness"
    return float(called.loc[called.excess_closeness.idxmax(), "time"])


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
    global WINDOW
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
    old = pf[(pf.pair_id == OLD_PAIR) & (pf.frame_id != "all")].sort_values("time")
    assert pick_window(old) == OLD_WINDOW, "WINDOW_RULE does not give the window of the v3 build"
    WINDOW = pick_window(fr)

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
    # per-window calls of the worked pair (stored flags)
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
    ip = pairs.set_index("pair_id")
    assert n_called == {PAIR_ID: int(ip.active_windows[PAIR_ID])}, n_called
    assert (pair_calls[pair_calls.pair_id == PAIR_ID].active.to_numpy() == calls.active.to_numpy()).all()
    summary["pair_windows_called"] = ";".join(f"{k}:{v}/24" for k, v in n_called.items())
    summary["window_rule"] = WINDOW_RULE
    summary["windows_called_h"] = ";".join(f"{t:.2f}" for t in calls[calls.active].time)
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
    # step 4: the circle of the block of the worked window
    circ = load_circle()
    e_ = circ["edges"]
    summary.update(circle_block=circ["block"], circle_block_windows_h=";".join(f"{t:.2f}" for t in circ["windows"]),
                   circle_pair_called_in_block=f"{int(e_[e_.highlighted]['sum'].iloc[0])}/4",
                   circle_edges_drawn=int(e_.drawn.sum()), circle_edges_gray=int((e_.drawn & ~e_.highlighted).sum()),
                   circle_nodes_labeled=len(circ["nodes"]))
    return dict(genes=g, calls=calls, s=summary, pair_calls=pair_calls, circle=circ)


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


def text_w(s_, bold=False, size_px=FS_BODY):
    """Width (px) of a plain-text label in Arial at size_px (reportlab metrics)."""
    register_reportlab()
    return rl_width(s_, RL_BOLD if bold else RL_FONT, size_px)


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
    cv = Canvas(W_PX, H_PX)
    s, g = d["s"], d["genes"]

    # ---------------- 1  factor slice (the cube shared with Fig 3F step 1) ----------------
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
        # the arrow stops 6 px short of the label
        cv.arrow(fx0 + fw + dvx + 3, ry, gx0 - 3 - (text_w(f, bold=True) + 6), ry, lw=0.7, head=3.0)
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
    placed_lab = []                         # (x0, x1, tier) of the labels drawn so far
    for k, gg in enumerate(grp):
        idx = np.flatnonzero(g.group.isin(gg[:2] if len(gg) == 3 else gg).to_numpy())
        if not len(idx):
            continue
        xa, xb = xs[idx[0]] + 0.4, xs[idx[-1] + 1] - 0.4
        cv.line(xa, by, xb, by, color=COL_TEXT_SEC, lw=0.6)
        for xx in (xa, xb):
            cv.line(xx, by - 1.8, xx, by, color=COL_TEXT_SEC, lw=0.6)
        lab = gg[2] if len(gg) == 3 else labels[gg[0]]
        if lab:                             # centred, kept inside the strip; a second line if it would collide
            wl = text_w(lab)
            lx0 = min(max((xa + xb) / 2 - wl / 2, gx0), gx1 - wl)
            tier = 0
            while any(t == tier and lx0 < q1 + 3 and lx0 + wl > q0 - 3 for q0, q1, t in placed_lab):
                tier += 1
            placed_lab.append((lx0, lx0 + wl, tier))
            cv.text(lx0, by + 1.0 + 8.5 * tier, lab, color=COL_TEXT_SEC, xanchor="left")
    for gx in (gx0, gx1):
        cv.line(gx, 24, gx, by - 3, color=COL_GRID, lw=0.4)

    draw_step3(cv, s, gx1)
    draw_circle(cv, d["circle"])
    return cv.finish()


def draw_step3(cv, s, gx1):
    """Step 3 (draw_kz_steps34 of the original, which returns before its step 4 in this build). All numbers
    are the stored values of the worked window (load(): pair_frames.csv.gz); theta from the stored dot and
    norms, = 90 (1 - closeness)."""
    lp = 8.5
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
    if s["theta_deg"] < 45:                 # the wedge is too narrow for the label at the arc: past the tips
        cv.text(ox + ln + 1.5, oy - 11.5, f"θ = {s['theta_deg']:.0f}°", color=COL_TEXT, yanchor="middle")
    else:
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


def draw_circle(cv, circ):
    """Step 4: the regulator-similarity circle of the 1 h block of the worked window (draw_rearr2_circle of
    the original)."""
    cn = coreg()
    c4, x_r = C4, W_PX - 1.0
    cv.line(493.0, 4, 493.0, cv.h - 4, color=COL_GRID, lw=0.6)     # the step divider, run to the bottom
    title = f"Regulator similarity, {circ['block']}"
    assert c4 + text_w(f"4  {title}", bold=True, size_px=FS_HEAD) <= x_r + 0.5
    head(cv, c4, 3, "4", title)
    gray = EDGE_GRAY
    key = [(f"<span style='color:{ACCENT}'>magenta</span>, {FA}–{FB};", f"magenta, {FA}–{FB};"),
           (f"<span style='color:{gray}'>gray</span>, other pairs called in ≥ 2", "gray, other pairs called in ≥ 2"),
           ("of the block's 4 windows", "of the block's 4 windows")]
    for k, (t_, plain) in enumerate(key):
        assert c4 + text_w(plain) <= x_r, plain
        cv.text(c4, 13 + 8.5 * k, t_, color=COL_TEXT_SEC)
    assert 13 + 8.5 * 2 + FS_BODY + 1.0 <= CIRCLE_TOP

    # circle geometry in plotly's y-up px (the frame of the circle code); region = [CIRCLE_TOP, H] measured down
    order = cn.load_factor_order()
    fs_label = cn.pt_px(cn.FS_LABEL_PT)
    gap = 3.0
    reg_h = cv.h - CIRCLE_TOP
    y_lo, y_hi = 4.5, reg_h - 4.5                                   # label centres
    cy = reg_h / 2.0
    labs = [f for f in order if f in circ["nodes"]]
    avail = x_r - c4
    fit = None

    def place(pos_, cx_, r_):
        """relaxed_labels of the circle code, then (this column is short, so the stacked labels run along the
        rim) each label pushed outward until its box clears every other node marker; a pushed label gets a
        leader line"""
        pl_ = cn.relaxed_labels(labs, pos_, cx_, cy, r_, gap, fs_label, y_lo, y_hi)
        for p in pl_:
            sg = 1.0 if p["side"] == "right" else -1.0
            need = max([sg * (nx - cx_) + 2.4 + 1.0 for f, (nx, ny) in pos_.items()
                        if f != p["f"] and abs(ny - p["y"]) <= 4.0 + 2.4] + [sg * (p["x"] - cx_)])
            if need > sg * (p["x"] - cx_) + 1e-9:
                p["x"], p["moved"] = cx_ + sg * need, True
        return pl_

    def leader_clear(pl_, pos_):
        """no leader line passes over another node marker"""
        for p in pl_:
            if not p["moved"]:
                continue
            (ax, ay), bx = p["node"], p["x"] - (1.0 if p["side"] == "right" else -1.0)
            for f, (nx, ny) in pos_.items():
                if f == p["f"]:
                    continue
                vx, vy = bx - ax, p["y"] - ay
                t = max(0.0, min(1.0, ((nx - ax) * vx + (ny - ay) * vy) / (vx * vx + vy * vy or 1.0)))
                if math.hypot(ax + t * vx - nx, ay + t * vy - ny) < 2.4 + 0.6:
                    return False
        return True

    for r_try in np.arange(math.floor(cy - 2.4 - 1.0), 8.0, -0.25):
        pos0 = cn.node_positions(order, 0.0, cy, r_try)
        pl = place(pos0, 0.0, r_try)
        lo_x = min([-r_try - 2.4] + [p["x"] - p["width"] - 2.0 for p in pl if p["side"] == "left"])
        hi_x = max([r_try + 2.4] + [p["x"] + p["width"] + 2.0 for p in pl if p["side"] == "right"])
        if hi_x - lo_x <= avail and leader_clear(pl, pos0) and all(y_lo - 1e-6 <= p["y"] <= y_hi + 1e-6 for p in pl):
            fit = (float(r_try), lo_x, hi_x)
            break
    assert fit is not None, "no radius fits the step 4 column"
    radius, lo_x, hi_x = fit
    cx = c4 + (avail - (hi_x - lo_x)) / 2.0 - lo_x
    pos = cn.node_positions(order, cx, cy, radius)

    e_ = circ["edges"]
    for r in e_[e_.drawn & ~e_.highlighted].itertuples():          # other pairs: gray, opacity by the fraction
        xs, ys = cn.curved_edge_xy([(r.regulator_a, r.regulator_b)], pos, cx, cy)
        cv.fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", showlegend=False, hoverinfo="skip",
                                    line=dict(width=1.3, color=EDGE_GRAY), opacity=r.opacity))
    for r in e_[e_.highlighted].itertuples():                       # the worked pair (>= 2 of 4, asserted)
        xs, ys = cn.curved_edge_xy([(r.regulator_a, r.regulator_b)], pos, cx, cy)
        cv.fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", showlegend=False, hoverinfo="skip",
                                    line=dict(width=2.4, color=ACCENT), opacity=1.0))
    cn.add_nodes(cv.fig, order, pos)
    cn.add_relaxed_labels(cv.fig, place(pos, cx, radius), fs_label)
    circ["radius"] = radius
