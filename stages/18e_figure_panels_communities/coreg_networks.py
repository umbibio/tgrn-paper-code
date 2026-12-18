"""Fig 5A: the regulator-similarity networks of the six 1 h blocks (one circle per block). Fig 3E step 4
uses the same code for the circle of one block (fig3e_fingerprint_overview.py).

Port of the "--fp3e-pairs" build of fig4/scripts/build_coreg_networks.py (see NOTICE.txt of this stage).
Only the code of that build is kept: build_panel_f with six 1 h blocks in one row (624 x 142 px),
labels of every factor with a drawn edge, stacked with leader lines ("relaxed" labels), and the three
highlighted pairs in their own colors. This strip was the lower part of Fig 3E before the v8
manuscript. The v8 manuscript places the same circles in Fig 5A, in a later layout of the original
script (--standalone-circles-rows-180mm: a title, a key and the call rows, 180 mm wide). That layout
uses the same edges, colors and highlighted pairs. This stage makes the strip.

Data (data/coregulation/, Functional Annotator Suite, variant "final"):
  integrated_regulator_network_v2_1/pairs.csv.gz
      one row per regulator pair (210 pairs of 21 factors). The flag similarity_family selects the
      pairs that the circles can show.
  support_adjusted_regulator_similarity_v1/pair_frames.csv.gz
      one row per pair and window (24 windows of 0.25 h steps, frame_id t_0.00 to t_5.75, and the
      integrated frame "all", which is not used). "active" is the call of the window (method.json,
      "active_snapshot"). An edge is drawn in a block when the pair is called in at least 2 of the 4
      windows of the block.

Node order (the same in every circle): the 21 factors by descending CUT&RUN peak count. The original
build read the order from fig3/out/fig3_cnr_counts.csv (column n_peaks). Here the order comes from the
bundled CUT&RUN files: the MACS2 QC table (Called_Peaks of the narrowPeak rows, q 0.075) and the
peak-gene table of the network (peaks_file to factor_name). No peak of these 21 files is on a scaffold,
so Called_Peaks is n_peaks. The order is checked against the order of the original table.

Geometry: px data coordinates (1 unit = 1 px, zero margins, y up). 1 plotly px = 1/96 in = 0.75 pt.
"""
from __future__ import annotations

import math

import numpy as np
import pandas as pd
import plotly.graph_objects as go

import fig4_layout as L1
from common import DATA
from fig_fonts import PLOTLY_FONT, ttf_path
from legacy_csv import read_csv

COREG = DATA / "coregulation"
CNR_NET = DATA / "cnr" / "network_CnR_2026-08-11_nodups_q0.075_fe1.0.csv.gz"
CNR_QC = DATA / "cnr" / "qc" / "macs2_peaks_2026-08-11_nodups_q0.075_fe1.0_all_peak_calling_qc.csv"

# the order of fig3/out/fig3_cnr_counts.csv (descending n_peaks) of the original build
CNR_ORDER = ["MORC", "HDAC3", "Cdc5", "AP2X-7", "AP2III-2", "AP2VIII-7", "AP2XI-5", "AP2XII-8", "DMAP1", "EPL1",
             "SNIP1", "AP2IX-7", "AAF1", "AP2XI-4", "AP2IX-5", "ASF1", "MYB3", "AP2XII-9", "AP2XII-2", "HDAC5",
             "AP2VIIa-6"]


def pt_px(points):
    return round(points * 4.0 / 3.0, 2)


# ---- type scale (printed points) ----
FS_HEADER_PT = 7.0     # block header chip
FS_LABEL_PT = 6.0      # node labels
FS_LEGEND_PT = 6.0     # legend

# ---- palette ----
COL_TEXT_SEC = "#52514e"
COL_NODE = "#3a3a3a"
ACCENT = "#c2185b"
COL_SIM_THICK = "#12805c"   # similarity-family edge

# the three highlighted pairs, each in the color of its row of per-window calls in the original layouts
FP3E_PAIRS = [("AAF1", "AP2XI-5", "#c2185b"), ("Cdc5", "SNIP1", "#7a4800"), ("DMAP1", "EPL1", "#827fed")]


def _pid(a, b):
    return f"{a}__{b}" if a < b else f"{b}__{a}"


HIGHLIGHT_EDGES = [(a, b) for a, b, _ in FP3E_PAIRS]
HIGHLIGHT_NODES = {f for a, b, _ in FP3E_PAIRS for f in (a, b)}
HIGHLIGHT_PIDS = {_pid(a, b) for a, b in HIGHLIGHT_EDGES}
PAIR_COLORS = {_pid(a, b): c for a, b, c in FP3E_PAIRS}
NODE_COLORS = {f: c for a, b, c in FP3E_PAIRS for f in (a, b)}

BLOCKS_6EQUAL = [(f"{h}–{h + 1} h", float(h), float(h + 1)) for h in range(6)]


def hi_color(f):
    return NODE_COLORS.get(f, ACCENT)


def short_label(factor):
    """Drop the 'AP2' prefix (keeps the 21 labels unique)."""
    return factor[3:] if factor.startswith("AP2") else factor


def load_factor_order():
    net = pd.read_csv(CNR_NET, usecols=["peaks_file", "factor_name"]).drop_duplicates()
    assert not net.peaks_file.duplicated().any() and not net.factor_name.duplicated().any()
    qc = pd.read_csv(CNR_QC)
    qc = qc[qc.Peak_Call_Type == "narrowPeak"].set_index("Peak_File")
    cnr = net.assign(n_peaks=net.peaks_file.map(qc.Called_Peaks))
    assert len(cnr) == 21 and cnr.n_peaks.notna().all() and not cnr.n_peaks.duplicated().any()
    order = cnr.sort_values("n_peaks", ascending=False)["factor_name"].tolist()
    assert order == CNR_ORDER, order
    labels = [short_label(f) for f in order]
    assert len(set(labels)) == len(labels), "short labels collide"
    return order


def load_pairs():
    df = pd.read_csv(COREG / "integrated_regulator_network_v2_1" / "pairs.csv.gz")
    assert bool(df.loc[df.pair_id == "AAF1__AP2XI-5",
                       ["cooccupancy_primary", "cooccupancy_architecture_robust",
                        "similarity_family", "core_member"]].all(axis=None))
    row = df.loc[df.pair_id == "Cdc5__SNIP1"].iloc[0]
    assert row.cooccupancy_primary and row.cooccupancy_architecture_robust and row.similarity_family
    assert not row.core_member
    return df


def load_pair_frames():
    pf = read_csv(COREG / "support_adjusted_regulator_similarity_v1" / "pair_frames.csv.gz")
    pf = pf[pf.frame_id != "all"].copy()
    pf["time"] = pf["time"].astype(float)
    pf["centre_h"] = pf["time"] + 0.125   # windows are 0.25 h apart
    return pf


# ===========================================================================
# geometry (px data coordinates)
# ===========================================================================
def node_positions(order, cx, cy, radius):
    n = len(order)
    pos = {}
    for i, f in enumerate(order):
        theta = math.radians(90.0 - i * 360.0 / n)   # top, clockwise
        pos[f] = (cx + radius * math.cos(theta), cy + radius * math.sin(theta))
    return pos


EDGE_CURVE_K = 0.9     # max fraction of the way from the chord midpoint to the centre
EDGE_CURVE_N = 24      # points per curved edge


def curved_edge_xy(edges, pos, cx, cy, k=EDGE_CURVE_K, n_pts=EDGE_CURVE_N):
    """Each edge as a quadratic Bezier path bowed toward the circle centre (cx, cy). The control point is
    the chord midpoint pulled toward the centre by k sin(dtheta / 2). Flat x / y lists, None after each
    edge."""
    xs, ys = [], []
    for a, b in edges:
        xa, ya = pos[a]
        xb, yb = pos[b]
        ang_a = math.atan2(ya - cy, xa - cx)
        ang_b = math.atan2(yb - cy, xb - cx)
        dtheta = abs(ang_a - ang_b) % (2 * math.pi)
        if dtheta > math.pi:
            dtheta = 2 * math.pi - dtheta
        bow = k * math.sin(dtheta / 2.0)
        mx, my = (xa + xb) / 2.0, (ya + yb) / 2.0
        ctrl_x = mx + (cx - mx) * bow
        ctrl_y = my + (cy - my) * bow
        t = np.linspace(0.0, 1.0, n_pts)
        xs_e = (1 - t) ** 2 * xa + 2 * (1 - t) * t * ctrl_x + t ** 2 * xb
        ys_e = (1 - t) ** 2 * ya + 2 * (1 - t) * t * ctrl_y + t ** 2 * yb
        xs += list(xs_e) + [None]
        ys += list(ys_e) + [None]
    return xs, ys


def add_nodes(fig, order, pos):
    """The node markers (add_nodes_and_labels of the original with label_nodes=[], as the relaxed
    layout calls it: the labels come from add_relaxed_labels)."""
    plain = [f for f in order if f not in HIGHLIGHT_NODES]
    hi = [f for f in order if f in HIGHLIGHT_NODES]
    for group, color, size in [(plain, COL_NODE, 3.2), (hi, [hi_color(f) for f in hi], 4.6)]:
        if not group:
            continue
        fig.add_trace(go.Scatter(
            x=[pos[f][0] for f in group], y=[pos[f][1] for f in group],
            mode="markers", showlegend=False, hoverinfo="text", hovertext=group,
            marker=dict(size=size, color=color, line=dict(width=0.5, color="white")),
        ))


# ---- stacked labels with leader lines ----
LABEL_STACK_PX = 8.6         # 6 pt labels
LEADER_COLOR = "#9a9a9a"
LEADER_W = 0.5
_FONTS = {}


def label_text_width(text, size, bold=False):
    """Width (px) of a node label in Arial (the plotly font)."""
    from PIL import ImageFont
    key = (bold, size)
    if key not in _FONTS:
        _FONTS[key] = ImageFont.truetype(ttf_path(bold=bold), size=int(round(size * 4)))
    return _FONTS[key].getlength(text) / 4.0


def relaxed_labels(nodes, pos, cx, cy, radius, gap, fs, y_lo, y_hi):
    """Label places (px) for nodes: list of dict(f, x, y, side, width, moved, node=(x, y)). Each side's
    labels are at least LABEL_STACK_PX apart vertically, groups centred on their nodes, kept in
    [y_lo, y_hi]. Right-side labels are left-aligned at x, left-side labels right-aligned at x."""
    sides = {"right": [], "left": []}
    for f in nodes:
        x, y = pos[f]
        dx, dy = x - cx, y - cy
        n = math.hypot(dx, dy) or 1.0
        sides["right" if dx >= -1e-6 else "left"].append(
            dict(f=f, node=(x, y), ideal=y + dy / n * gap, ux=dx / n,
                 width=label_text_width(short_label(f), fs, bold=f in HIGHLIGHT_NODES)))
    placed = []
    for side, items in sides.items():
        items.sort(key=lambda d: -d["ideal"])                    # top to bottom
        groups = [[d] for d in items]                            # merge overlapping groups
        while True:
            for g in groups:
                mid = sum(d["ideal"] for d in g) / len(g)
                top = mid + (len(g) - 1) * LABEL_STACK_PX / 2.0
                top = min(top, y_hi)
                top = max(top, y_lo + (len(g) - 1) * LABEL_STACK_PX)
                for k, d in enumerate(g):
                    d["y"] = top - k * LABEL_STACK_PX
            for k in range(len(groups) - 1):
                if groups[k][-1]["y"] - groups[k + 1][0]["y"] < LABEL_STACK_PX - 1e-6:
                    groups[k] += groups.pop(k + 1)
                    break
            else:
                break
        for d in items:
            nx, ny = d["node"]
            sgn = 1.0 if side == "right" else -1.0
            rim = math.sqrt(max(radius ** 2 - (d["y"] - cy) ** 2, 0.0))   # circle half-width at the label height
            x = cx + sgn * max(abs(nx - cx) + gap * abs(d["ux"]), rim + gap)
            if abs(d["y"] - d["ideal"]) < 1.0:
                x = nx + d["ux"] * gap
            placed.append(dict(f=d["f"], x=x, y=d["y"], side=side, width=d["width"], node=(nx, ny),
                               moved=abs(d["y"] - d["ideal"]) > 1.5))
    return placed


def add_relaxed_labels(fig, placed, fs_label, node_r=2.4):
    for p in placed:
        if not p["moved"]:
            continue
        nx, ny = p["node"]
        ex = p["x"] - (1.0 if p["side"] == "right" else -1.0)
        dx, dy = ex - nx, p["y"] - ny
        d = math.hypot(dx, dy) or 1.0
        fig.add_trace(go.Scatter(x=[nx + dx / d * node_r, ex], y=[ny + dy / d * node_r, p["y"]], mode="lines",
                                 showlegend=False, hoverinfo="skip",
                                 line=dict(width=LEADER_W, color=LEADER_COLOR)))
    for side, tp in (("right", "middle right"), ("left", "middle left")):
        grp = [p for p in placed if p["side"] == side]
        if not grp:
            continue
        fig.add_trace(go.Scatter(
            x=[p["x"] for p in grp], y=[p["y"] for p in grp], mode="text", textposition=tp,
            text=[f"<b>{short_label(p['f'])}</b>" if p["f"] in HIGHLIGHT_NODES else short_label(p["f"]) for p in grp],
            showlegend=False, hoverinfo="skip",
            textfont=dict(size=fs_label, color=[hi_color(p["f"]) if p["f"] in HIGHLIGHT_NODES else COL_TEXT_SEC for p in grp]),
        ))


def new_canvas(width, height):
    fig = go.Figure()
    fig.update_xaxes(range=[0, width], visible=False, showgrid=False, zeroline=False,
                     constrain="domain")
    fig.update_yaxes(range=[0, height], visible=False, showgrid=False, zeroline=False,
                     scaleanchor="x", scaleratio=1, constrain="domain")
    fig.update_layout(width=width, height=height, margin=dict(l=0, r=0, t=0, b=0),
                      plot_bgcolor="white", paper_bgcolor="white",
                      font=dict(family=PLOTLY_FONT))
    return fig


def assign_block(centre, blocks):
    for name, lo, hi in blocks:
        if lo <= centre < hi or (hi == 6.0 and centre == 6.0):
            return name
    return None


def block_header_color(name):
    return [("#6b6b6b", 1.0)], "#ffffff"   # hourly blocks: neutral grey chip


def build_strip(blocks=BLOCKS_6EQUAL, width=L1.I_W, height=L1.BOTTOM_H, side_pad=1.0, legend_h=20.0):
    """build_panel_f of the original with grid (1, 6), no_shrink=True, label_mode="active" and
    label_layout="relaxed". Returns (figure, edge table, radius)."""
    order = load_factor_order()
    pairs = load_pairs()
    pf = load_pair_frames()

    fam_pairs = pairs[pairs.similarity_family]
    fam_pids = set(fam_pairs.pair_id)
    pf = pf[pf.pair_id.isin(fam_pids)].copy()
    pf["block"] = pf["centre_h"].apply(lambda c: assign_block(c, blocks))
    assert pf["block"].notna().all()

    agg = pf.groupby(["pair_id", "regulator_a", "regulator_b", "block"])["active"].agg(["sum", "count"]).reset_index()
    agg["fraction"] = agg["sum"] / agg["count"]

    nrows, ncols = 1, len(blocks)
    fs_header = pt_px(FS_HEADER_PT)
    fs_label = pt_px(FS_LABEL_PT)
    fs_legend = pt_px(FS_LEGEND_PT)

    chip_h = 13.0
    pad = 3.0
    gap = 3.0
    label_room = fs_label + 2.0

    cell_w = width / ncols
    cell_h = (height - legend_h) / nrows

    def block_label_nodes(name):
        nodes = set(HIGHLIGHT_NODES)
        for rr in agg[agg.block == name].itertuples():
            if rr.fraction >= 0.5 or rr.pair_id in HIGHLIGHT_PIDS:
                nodes.update((rr.regulator_a, rr.regulator_b))
        return nodes

    radius_v = (cell_h - chip_h - 2 * pad) / 2.0 - (gap + label_room)
    # relaxed labels: the largest radius whose placed labels, in every block, fit the cell width
    y_hi = cell_h - chip_h - 5.0            # label centres: below the chip ...
    y_lo = 4.5                              # ... and above the canvas bottom
    cy_rel = (cell_h - chip_h - pad) / 2.0
    avail = cell_w - 2 * side_pad
    label_sets = [[f for f in order if f in block_label_nodes(name)] for name, _, _ in blocks]
    radius = None
    r_start = math.floor(min(radius_v + label_room, cell_w / 2.0))
    for r_try in np.arange(r_start, 8.0, -0.25):
        lo_x, hi_x = -r_try - 2.4, r_try + 2.4
        pos0 = node_positions(order, 0.0, cy_rel, r_try)
        for nodes in label_sets:
            for pl in relaxed_labels(nodes, pos0, 0.0, cy_rel, r_try, gap, fs_label, y_lo, y_hi):
                if pl["side"] == "right":
                    hi_x = max(hi_x, pl["x"] + pl["width"] + 2.0)   # + plotly's text offset
                else:
                    lo_x = min(lo_x, pl["x"] - pl["width"] - 2.0)
        if hi_x - lo_x <= avail:
            radius = float(r_try)
            cx_off = side_pad + (avail - (hi_x - lo_x)) / 2.0 - lo_x
            break
    assert radius is not None, "no radius fits the relaxed labels"

    row_h = chip_h + 2 * pad + 2 * (radius + gap + label_room)
    final_height = height                   # no_shrink=True

    fig = new_canvas(width, final_height)
    shapes = []
    edge_rows = []

    for i, (name, lo, hi) in enumerate(blocks):
        r, c = divmod(i, ncols)
        cx = c * cell_w + cx_off
        cell_top = (final_height - legend_h) - r * row_h
        chip_y1 = cell_top
        chip_y0 = cell_top - chip_h
        cy = cell_top - cell_h + cy_rel

        segs, text_color = block_header_color(name)
        x0, wchip = c * cell_w + 2, cell_w - 4
        acc = 0.0
        for color, frac in segs:
            shapes.append(dict(type="rect", xref="x", yref="y",
                               x0=x0 + acc * wchip, x1=x0 + (acc + frac) * wchip,
                               y0=chip_y0, y1=chip_y1, fillcolor=color, line=dict(width=0)))
            acc += frac
        fig.add_annotation(x=x0 + wchip / 2, y=(chip_y0 + chip_y1) / 2, text=f"<b>{name}</b>",
                           showarrow=False, font=dict(size=fs_header, color=text_color),
                           xanchor="center", yanchor="middle")

        pos = node_positions(order, cx, cy, radius)
        sub = agg[agg.block == name]

        drawn_normal, drawn_hi = [], []
        for _, rr in sub.iterrows():
            pid = rr.pair_id
            edge = (rr.regulator_a, rr.regulator_b)
            is_hi = pid in HIGHLIGHT_PIDS
            edge_rows.append(dict(block=name, pair_id=pid, regulator_a=rr.regulator_a, regulator_b=rr.regulator_b,
                                  n_active=int(rr["sum"]), n_windows=int(rr["count"]),
                                  fraction_active=rr.fraction, drawn=bool(rr.fraction >= 0.5 or is_hi),
                                  highlighted=is_hi))
            if is_hi:
                drawn_hi.append((edge, rr.fraction))
            elif rr.fraction >= 0.5:
                drawn_normal.append((edge, rr.fraction))

        for edge, frac in drawn_normal:
            xs, ys = curved_edge_xy([edge], pos, cx, cy)
            op = float(np.interp(frac, [0.5, 1.0], [0.35, 1.0]))
            fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", showlegend=False, hoverinfo="skip",
                                     line=dict(width=1.3, color=COL_SIM_THICK), opacity=op))
        for edge, frac in drawn_hi:
            xs, ys = curved_edge_xy([edge], pos, cx, cy)
            ecol = PAIR_COLORS.get(_pid(*edge), ACCENT)
            if frac >= 0.5:
                fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", showlegend=False, hoverinfo="skip",
                                         line=dict(width=2.4, color=ecol), opacity=1.0))
            else:
                op = 0.25 if frac == 0.0 else float(np.interp(frac, [0.0, 0.5], [0.25, 0.55]))
                fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", showlegend=False, hoverinfo="skip",
                                         line=dict(width=1.4, color=ecol, dash="dot"), opacity=op))

        label_nodes = HIGHLIGHT_NODES.copy()
        for edge, _ in drawn_normal + drawn_hi:
            label_nodes.update(edge)
        assert set(label_nodes) == block_label_nodes(name)
        add_nodes(fig, order, pos)
        y_base = cell_top - cell_h
        add_relaxed_labels(fig, relaxed_labels([f for f in order if f in label_nodes], pos, cx, cy, radius,
                                               gap, fs_label, y_base + y_lo, y_base + y_hi), fs_label)

    for nm, ln in (("family edge, called in ≥ 2 of 4 windows", dict(width=1.6, color=COL_SIM_THICK)),
                   ("highlighted pair (colors as in the rows above), ≥ 2 of 4", dict(width=2.4, color=COL_TEXT_SEC)),
                   ("highlighted pair, < 2 of 4", dict(width=1.4, color=COL_TEXT_SEC, dash="dot"))):
        fig.add_trace(go.Scatter(x=[None], y=[None], mode="lines", name=nm, line=ln))
    fig.update_layout(
        shapes=shapes,
        legend=dict(orientation="h", yanchor="top", y=1.0, xanchor="center", x=0.5,
                    font=dict(size=fs_legend, color=COL_TEXT_SEC), bgcolor="rgba(0,0,0,0)"),
    )
    assert final_height == L1.BOTTOM_H
    return fig, pd.DataFrame(edge_rows), radius
