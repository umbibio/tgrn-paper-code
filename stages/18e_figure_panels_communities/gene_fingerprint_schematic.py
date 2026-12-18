"""supp_clustering A and B: the gene-fingerprint schematic (item gene-fingerprint-schematic, plotly).

Code from the figure scripts of the paper: supp/scripts/build_gene_fingerprint_schematic.py (see
NOTICE.txt of this stage). The data function and the drawing code are unchanged. The changes:

- The inputs are files in data/ (fingerprint_inputs.py). r_fingerprints() and temporal_embedding() are
  those of fingerprint_schematic.py (the original copied them from the Fig 5A script).
- The original checked its tables against the tables of the Fig 5A build (fig4/out). Here verify.py
  compares the tables with the tables of the original build of this item.
- The tables are returned (the panel module writes them as TSV files), not written to supp/.
"""
from __future__ import annotations

import math

import numpy as np
import pandas as pd
import plotly.graph_objects as go

import fingerprint_inputs as I
from fig_fonts import PLOTLY_FONT
from fingerprint_schematic import r_fingerprints, temporal_embedding
from tgrn_paper.figures.palette import ACT, REP

ID = "gene-fingerprint-schematic"
PX_PER_IN = 96.0
W_PX, H_PX = 691, 200            # 7.2 x 2.08 in
IMG_SCALE = 600 / PX_PER_IN      # PNG at 600 dpi

GENE, GENE_NAME = "TGME49_305270", "ROP65"
PARTNER, PARTNER_NAME = "TGME49_218270", "ROP48"
COMMUNITY = "ml002"              # community of ROP65 (rea002 in Fig 5; identifier not drawn)


def pt_px(points):
    return round(points * 4.0 / 3.0, 2)


FS_HEAD = pt_px(7.0)
FS_BODY = pt_px(6.0)
FS_LET = pt_px(10.0)

# palette (Fig 5A)
COL_TEXT = "#0b0b0b"
COL_TEXT_SEC = "#52514e"
COL_RULE = "#9a9a9a"
COL_GRID = "#d9d9d9"
COL_ARROW = "#6b6b6b"
COL_GENE = "#e69f00"
COL_E = "#4d4d4d"
COL_A = "#8c510a"
COL_COMM = "#bdbdbd"


# ===========================================================================
# data
# ===========================================================================
def build_tables():
    rows, genes, w, x = r_fingerprints()
    factors = sorted(rows.source_ids.unique(), key=str.lower)
    times = sorted(rows.time.unique(), key=lambda s: float(s.split("_")[1].rstrip("h")))
    assert len(factors) == 21 and len(times) == 24
    gi = genes.index(GENE)
    nrow = len(rows)

    recs = []
    for half, sign in (("activation", 1.0), ("repression", -1.0)):
        for tt in times:
            for f in factors:
                hit = rows.index[(rows.time == tt) & (rows.source_ids == f)]
                present = len(hit) == 1
                wt = float(w[hit[0], gi]) if present else 0.0
                part = max(sign * wt, 0.0)
                coord = float(x[(0 if sign > 0 else nrow) + hit[0], gi]) if present else 0.0
                recs.append(dict(gene_id=GENE, half=half, time_h=float(tt.split("_")[1].rstrip("h")),
                                 factor=f, row_in_network=present, weight=wt, half_weight=part,
                                 sqrt_half_weight=math.sqrt(part), fingerprint_value=coord))
    r_df = pd.DataFrame(recs)
    assert abs((r_df.fingerprint_value ** 2).sum() - 1.0) < 1e-9

    lay, ea = {}, []
    for layer, fn in (("E", "rnaexpr_scaled_v2.csv.gz"), ("A", "chraccs_scaled_v2.csv.gz")):
        lay[layer] = temporal_embedding(fn, [GENE, PARTNER])
        L = lay[layer]
        for j, gid in enumerate([GENE, PARTNER]):
            ea.append(pd.DataFrame(dict(gene_id=gid, layer=layer, sample=np.arange(256), time_h=L["t"],
                                        profile_scaled=L["y"][j], derivative=L["ydot"][j],
                                        profile_unit=L["uy"][j], derivative_unit=L["ud"][j])))
    ea_df = pd.concat(ea, ignore_index=True)

    pj = genes.index(PARTNER)
    s_r = float(np.clip(x[:, gi] @ x[:, pj], 0.0, 1.0))
    dist = [dict(layer="R", s=s_r, theta="pi/2", d=math.acos(s_r) / (math.pi / 2))]
    for layer in ("E", "A"):
        e = lay[layer]["emb"]
        s = float(np.clip(e[0] @ e[1], -1.0, 1.0))
        dist.append(dict(layer=layer, s=s, theta="pi", d=math.acos(s) / math.pi))
    dist.append(dict(layer="fused (mean)", s=np.nan, theta="", d=float(np.mean([r["d"] for r in dist]))))
    d_df = pd.DataFrame(dist)
    d_df.insert(0, "gene_h", PARTNER)
    d_df.insert(0, "gene_g", GENE)

    labels = I.labels()
    comm = I.clusters()[["cluster_id", "size"]]
    comm = comm.sort_values(["size", "cluster_id"], ascending=[False, True]).reset_index(drop=True)
    comm["size_rank"] = np.arange(1, len(comm) + 1)
    comm["community_of_rop65"] = comm.cluster_id == COMMUNITY
    assert len(comm) == 108
    lab = labels.set_index("target_ids")
    assert lab.cluster_ids[GENE] == COMMUNITY and lab.cluster_ids[PARTNER] == COMMUNITY

    summary = dict(
        n_edges=int((w != 0).sum()), n_factors=len(factors), n_windows=len(times),
        n_target_genes=len(genes), n_window_factor_rows=nrow,
        n_clustered_genes=int(len(labels)), n_committed_genes=int((labels.cluster_ids != "ml-NA").sum()),
        n_communities=int(len(comm)), community_size_min=int(comm["size"].min()),
        community_size_median=float(comm["size"].median()), community_size_max=int(comm["size"].max()),
        rop65_community_size=int(comm.set_index("cluster_id")["size"][COMMUNITY]),
        rop65_community_size_rank=int(comm.set_index("cluster_id")["size_rank"][COMMUNITY]),
        rop65_support=round(float(lab.support[GENE]), 4),
        rop65_n_edges=int((w[:, gi] != 0).sum()), rop65_n_activation=int((w[:, gi] > 0).sum()),
        rop65_n_repression=int((w[:, gi] < 0).sum()),
        rop65_n_factors=int(r_df[r_df.weight != 0].factor.nunique()),
        rop65_weight_min=round(float(r_df.loc[r_df.weight > 0, "weight"].min()), 4),
        rop65_weight_max=round(float(r_df.loc[r_df.weight > 0, "weight"].max()), 4),
        rop65_first_window_h=float(r_df.loc[r_df.weight != 0, "time_h"].min()),
        rop65_last_window_h=float(r_df.loc[r_df.weight != 0, "time_h"].max()),
        r_coordinates=int(x.shape[0]),
    )
    assert summary["n_edges"] == 308098 and summary["n_clustered_genes"] == 4619
    assert summary["n_committed_genes"] == 3838 and summary["rop65_community_size"] == 176
    return dict(r=r_df, ea=ea_df, dist=d_df, comm=comm, summary=summary, factors=factors, times=times)


# ===========================================================================
# drawing helpers (copied from the Fig 5A script)
# ===========================================================================
class Canvas:
    def __init__(self):
        self.fig = go.Figure()
        self.shapes = []
        self.fig.update_xaxes(range=[0, W_PX], visible=False, showgrid=False, zeroline=False, constrain="domain")
        self.fig.update_yaxes(range=[0, H_PX], visible=False, showgrid=False, zeroline=False,
                              scaleanchor="x", scaleratio=1, constrain="domain")
        self.fig.update_layout(width=W_PX, height=H_PX, margin=dict(l=0, r=0, t=0, b=0),
                               plot_bgcolor="white", paper_bgcolor="white", showlegend=False,
                               font=dict(family=PLOTLY_FONT))

    @staticmethod
    def Y(y):
        return H_PX - y

    def text(self, x, y, s, size=FS_BODY, color=COL_TEXT, xanchor="left", yanchor="top", angle=0):
        self.fig.add_annotation(x=x, y=self.Y(y), text=s, showarrow=False, xanchor=xanchor, yanchor=yanchor,
                                textangle=angle, font=dict(size=size, color=color), borderpad=0, borderwidth=0)

    def rect(self, x0, y0, x1, y1, fill=None, line=None, lw=0.6, opacity=1.0, dash="solid"):
        self.shapes.append(dict(type="rect", xref="x", yref="y", x0=x0, x1=x1, y0=self.Y(y1), y1=self.Y(y0),
                                fillcolor=fill or "rgba(0,0,0,0)", opacity=opacity, layer="above",
                                line=dict(width=lw if line else 0, color=line or "rgba(0,0,0,0)", dash=dash)))

    def line(self, x0, y0, x1, y1, color=COL_RULE, lw=0.6, dash="solid", opacity=1.0):
        self.shapes.append(dict(type="line", xref="x", yref="y", x0=x0, x1=x1, y0=self.Y(y0), y1=self.Y(y1),
                                opacity=opacity, layer="above", line=dict(width=lw, color=color, dash=dash)))

    def poly(self, pts, fill=None, line=None, lw=0.6, opacity=1.0, closed=True, dash="solid"):
        d = "M " + " L ".join(f"{x:.2f},{self.Y(y):.2f}" for x, y in pts) + (" Z" if closed else "")
        self.shapes.append(dict(type="path", xref="x", yref="y", path=d, fillcolor=fill or "rgba(0,0,0,0)",
                                opacity=opacity, layer="above",
                                line=dict(width=lw if line else 0, color=line or "rgba(0,0,0,0)", dash=dash)))

    def polyline(self, xs, ys, color, lw=1.0, dash="solid", opacity=1.0):
        self.fig.add_trace(go.Scatter(x=list(xs), y=[self.Y(v) for v in ys], mode="lines", hoverinfo="skip",
                                      line=dict(width=lw, color=color, dash=dash), opacity=opacity))

    def arrow(self, x0, y0, x1, y1, color=COL_ARROW, lw=0.9, head=4.0):
        ang = math.atan2(y1 - y0, x1 - x0)
        bx, by = x1 - head * math.cos(ang), y1 - head * math.sin(ang)
        self.line(x0, y0, bx, by, color=color, lw=lw)
        px, py = -math.sin(ang) * head * 0.5, math.cos(ang) * head * 0.5
        self.poly([(x1, y1), (bx + px, by + py), (bx - px, by - py)], fill=color)

    def finish(self):
        self.fig.update_layout(shapes=self.shapes)
        return self.fig


def mix(hex_color, frac):
    c = [int(hex_color[i:i + 2], 16) for i in (1, 3, 5)]
    return "#" + "".join(f"{round(255 + (v - 255) * frac):02x}" for v in c)


def head(cv, x, y, let, title):
    # capital panel letter, larger than the bold layer letters R/E/A in the artwork and set off from the title
    cv.text(x, y - 1.5, f"<b>{let.upper()}</b>", size=FS_LET)
    cv.text(x + 15, y + 1, title, size=FS_HEAD)


OMEGA = "<i>ω</i>"
# bars drawn as an overline span: a combining macron lands beside the italic omega in Chrome
OMEGA_BAR = "<span style='text-decoration:overline'><i>ω</i></span>"
QBAR = "<span style='text-decoration:overline'><i>Q</i></span>"


# ===========================================================================
# the figure
# ===========================================================================
def draw(data):
    cv = Canvas()
    s = data["summary"]

    # ---------------- a  consensus network (array) ----------------
    head(cv, 2, 3, "A", "Consensus network")
    cv.text(13, 15, f"{s['n_edges']:,} edges", color=COL_TEXT_SEC)
    fx0, fy0 = 30.0, 50.0
    fw, slab, rh = 54.0, 5.0, 45.0
    fh = 2 * slab + rh
    dvx, dvy = 32.0, -17.0

    def face(dx, dy):
        return [(fx0 + dx, fy0 + dy), (fx0 + fw + dx, fy0 + dy), (fx0 + fw + dx, fy0 + fh + dy),
                (fx0 + dx, fy0 + fh + dy)]

    cv.poly([(fx0, fy0), (fx0 + fw, fy0), (fx0 + fw + dvx, fy0 + dvy), (fx0 + dvx, fy0 + dvy)],
            fill=mix(COL_A, 0.35), line=COL_RULE, lw=0.5)
    cv.poly([(fx0 + fw, fy0), (fx0 + fw + dvx, fy0 + dvy), (fx0 + fw + dvx, fy0 + fh + dvy),
             (fx0 + fw, fy0 + fh)], fill="#f2f2f2", line=COL_RULE, lw=0.5)
    for k, (col, frac) in enumerate(((COL_A, 0.35), (COL_E, 0.22))):
        y_a, y_b = fy0 + k * slab, fy0 + (k + 1) * slab
        cv.poly([(fx0 + fw, y_a), (fx0 + fw + dvx, y_a + dvy), (fx0 + fw + dvx, y_b + dvy), (fx0 + fw, y_b)],
                fill=mix(col, frac), line=COL_RULE, lw=0.3)
    cv.rect(fx0, fy0, fx0 + fw, fy0 + slab, fill=mix(COL_A, 0.35), line=COL_RULE, lw=0.5)
    cv.rect(fx0, fy0 + slab, fx0 + fw, fy0 + 2 * slab, fill=mix(COL_E, 0.22), line=COL_RULE, lw=0.5)
    cv.rect(fx0, fy0 + 2 * slab, fx0 + fw, fy0 + fh, fill="white", line=COL_RULE, lw=0.5)
    for j in range(1, 6):
        xx = fx0 + j * fw / 6
        cv.line(xx, fy0 + 2 * slab, xx, fy0 + fh, color=COL_GRID, lw=0.4)
    for j in range(1, 7):
        yy = fy0 + 2 * slab + j * rh / 7
        cv.line(fx0, yy, fx0 + fw, yy, color=COL_GRID, lw=0.4)
    t = 0.55
    sl = face(t * dvx, t * dvy)
    cv.poly(sl, fill=COL_GENE, opacity=0.22)
    cv.poly(sl, line=COL_GENE, lw=1.0)
    cv.text(fx0 - 3, fy0 + slab / 2, "<b>A</b>", color=COL_A, xanchor="right", yanchor="middle")
    cv.text(fx0 - 3, fy0 + 1.5 * slab + 1.5, "<b>E</b>", color=COL_E, xanchor="right", yanchor="middle")
    cv.text(fx0 - 3, fy0 + 2 * slab + rh / 2, "<b>R</b>", color=COL_TEXT, xanchor="right", yanchor="middle")
    cv.text(8, fy0 + 2 * slab + rh / 2, f"{s['n_factors']} factors", color=COL_TEXT_SEC, angle=-90,
            xanchor="center", yanchor="middle")
    cv.text(fx0 + fw / 2, fy0 + fh + 2, f"{s['n_windows']} windows", color=COL_TEXT_SEC, xanchor="center")
    ang = math.degrees(math.atan2(dvy, dvx))
    nx_, ny_ = -dvy / math.hypot(dvx, dvy), dvx / math.hypot(dvx, dvy)
    cv.text(fx0 + fw + dvx / 2 + 6 * nx_ + 2, fy0 + fh + dvy / 2 + 6 * ny_, f"{s['n_target_genes']:,} genes",
            color=COL_TEXT_SEC, angle=ang, xanchor="center", yanchor="middle")
    ya = 130
    cv.text(4, ya, "<b>R</b> regulation, <b>E</b> expression, <b>A</b> accessibility", color=COL_TEXT_SEC)
    cv.text(4, ya + 9, f"slice = one gene (<span style='color:{COL_GENE}'>{GENE_NAME}</span>)",
            color=COL_TEXT_SEC)
    cv.text(4, ya + 22, f"edge weight {OMEGA}<sub><i>wfg</i></sub> = −{QBAR}<sub><i>wfg</i></sub>"
                        f" <i>s</i><sub><i>fg</i></sub>", color=COL_TEXT)
    cv.text(4, ya + 35, f"array entry {OMEGA_BAR}<sub><i>wfg</i></sub>: mean of {OMEGA}<sub><i>wfg</i></sub>",
            color=COL_TEXT_SEC)
    cv.text(4, ya + 44, "over the front networks that carry", color=COL_TEXT_SEC)
    cv.text(4, ya + 53, "the edge (0 where no edge)", color=COL_TEXT_SEC)

    # ---------------- b  gene slice ----------------
    c2 = 170.0
    cv.arrow(fx0 + fw + dvx + 3, fy0 + 22, c2 - 8, fy0 + 22)
    head(cv, c2 - 2, 3, "B", f"Gene fingerprint: <b><span style='color:{COL_GENE}'>{GENE_NAME}</span></b>")
    cv.text(c2 + 9, 15, f"{GENE}, {s['rop65_n_edges']} edges from {s['rop65_n_factors']} factors",
            color=COL_TEXT_SEC)
    r_df, factors, times = data["r"], data["factors"], data["times"]
    cw, ch = 2.9, 2.2
    gw, gh = cw * len(times), ch * len(factors)
    gap = 12
    gx0 = c2 + 10
    gy = 42.0
    vmax = r_df.fingerprint_value.max()
    for k, (half, col, lab) in enumerate((("activation", ACT, "R<b>+</b> activation"),
                                          ("repression", REP, "R<b>−</b> repression"))):
        gx = gx0 + k * (gw + gap)
        cv.text(gx, gy - 9.5, lab, color=col)
        cv.rect(gx, gy, gx + gw, gy + gh, fill="white", line=COL_RULE, lw=0.5)
        for j in range(1, 6):
            cv.line(gx + j * gw / 6, gy, gx + j * gw / 6, gy + gh, color="#eeeeee", lw=0.3)
        sub = r_df[(r_df.half == half) & (r_df.fingerprint_value > 0)]
        tvals = [float(tt.split("_")[1].rstrip("h")) for tt in times]
        for _, rr in sub.iterrows():
            i = min(range(len(tvals)), key=lambda q: abs(tvals[q] - rr.time_h))
            j = factors.index(rr.factor)
            cv.rect(gx + i * cw, gy + j * ch, gx + (i + 1) * cw, gy + (j + 1) * ch,
                    fill=mix(col, 0.25 + 0.75 * rr.fingerprint_value / vmax))
        if sub.empty:
            cv.text(gx + gw / 2, gy + gh / 2, "no edges", color=COL_TEXT_SEC, xanchor="center", yanchor="middle")
        cv.text(gx, gy + gh + 1, "0", color=COL_TEXT_SEC, xanchor="center")
        cv.text(gx + gw, gy + gh + 1, "6 h", color=COL_TEXT_SEC, xanchor="center")
        cv.text(gx + gw / 2, gy + gh + 1, f"{s['n_windows']} windows", color=COL_TEXT_SEC, xanchor="center")
    cv.text(gx0 - 6, gy + gh / 2, f"{s['n_factors']} factors", color=COL_TEXT_SEC, angle=-90,
            xanchor="center", yanchor="middle")
    cv.text(gx0 + gw + gap / 2, gy + gh + 11, f"√{OMEGA_BAR} per half, scaled to unit length", color=COL_TEXT_SEC,
            xanchor="center")

    ea = data["ea"]
    py0, ph = 133.0, 20.0
    for k, (layer, col, name) in enumerate((("E", COL_E, "expression"), ("A", COL_A, "accessibility"))):
        gx = gx0 + k * (gw + gap)
        cv.text(gx, py0 - 9.5, f"<b>{layer}</b> {name}", color=col)
        sub = ea[(ea.gene_id == GENE) & (ea.layer == layer)]
        lo = min(sub.profile_unit.min(), sub.derivative_unit.min())
        hi = max(sub.profile_unit.max(), sub.derivative_unit.max())
        xs = gx + sub.time_h.to_numpy() / 6.0 * gw

        def yy(v):
            return py0 + ph - (v - lo) / (hi - lo) * ph

        cv.line(gx, py0 + ph, gx + gw, py0 + ph, color=COL_GRID, lw=0.5)
        cv.polyline(xs, yy(sub.derivative_unit.to_numpy()), col, lw=0.8, dash="2px,1.5px", opacity=0.75)
        cv.polyline(xs, yy(sub.profile_unit.to_numpy()), col, lw=1.3)
        cv.text(gx, py0 + ph + 1, "0", color=COL_TEXT_SEC, xanchor="center")
        cv.text(gx + gw, py0 + ph + 1, "6 h", color=COL_TEXT_SEC, xanchor="center")
    cv.text(gx0 + gw + gap / 2, py0 + ph + 11, "profile (solid) and derivative (dashed), 256 samples each",
            color=COL_TEXT_SEC, xanchor="center")

    # ---------------- c  compare by angle ----------------
    c3 = 375.0
    cv.arrow(gx0 + 2 * gw + gap + 3, 80, c3 - 6, 80)
    head(cv, c3 - 2, 3, "C", "Compare by angle")
    d = data["dist"].set_index("layer")
    ox, oy, ln = c3 + 6, 62.0, 56.0
    a_h, a_g = math.radians(14), math.radians(42)
    for a, lab, col in ((a_g, GENE_NAME, COL_GENE), (a_h, PARTNER_NAME, COL_TEXT)):
        cv.arrow(ox, oy, ox + ln * math.cos(a), oy - ln * math.sin(a), color=col, lw=1.1, head=4.5)
        cv.text(ox + ln * math.cos(a) + 2, oy - ln * math.sin(a), f"<b>{lab}</b>", color=col, yanchor="middle")
    arc = [(ox + 22 * math.cos(a_h + (a_g - a_h) * i / 12), oy - 22 * math.sin(a_h + (a_g - a_h) * i / 12))
           for i in range(13)]
    cv.poly(arc, line=COL_TEXT_SEC, lw=0.6, closed=False)
    cv.text(c3, 70, "<i>d</i><sub>ℓ</sub> = arccos(<i>s</i><sub>ℓ</sub>) / <i>θ</i><sub>ℓ</sub>", color=COL_TEXT)
    ty = 84.0
    xc = (c3 + 2, c3 + 40, c3 + 96)
    for txt, x_, anc in (("layer", xc[0], "left"), ("<i>θ</i><sub>ℓ</sub>", xc[1], "left"),
                         ("<i>d</i>", xc[2], "right")):
        cv.text(x_, ty, f"<i>{txt}</i>" if txt == "layer" else txt, color=COL_TEXT_SEC, xanchor=anc)
    cv.line(c3, ty + 10, c3 + 98, ty + 10, color=COL_GRID, lw=0.5)
    rows3 = (("R", "π/2", d.loc["R", "d"], COL_TEXT), ("E", "π", d.loc["E", "d"], COL_E),
             ("A", "π", d.loc["A", "d"], COL_A))
    for k, (lay, th, dv, col) in enumerate(rows3):
        yk = ty + 12 + k * 9.5
        cv.text(xc[0], yk, f"<b>{lay}</b>", color=col)
        cv.text(xc[1], yk, th, color=COL_TEXT)
        cv.text(xc[2], yk, f"{dv:.2f}", color=COL_TEXT, xanchor="right")
    yk = ty + 12 + 3 * 9.5
    cv.line(c3, yk - 0.5, c3 + 98, yk - 0.5, color=COL_GRID, lw=0.5)
    cv.text(xc[0], yk + 0.5, "<b>fused</b> (mean)", color=COL_TEXT)
    cv.text(xc[2], yk + 0.5, f"<b>{d.loc['fused (mean)', 'd']:.2f}</b>", color=COL_TEXT, xanchor="right")
    cv.text(c3, yk + 13, "0 = same pattern, 1 = most distant", color=COL_TEXT_SEC)

    # ---------------- d  community sizes ----------------
    c4 = 505.0
    cv.arrow(c3 + 104, 80, c4 - 6, 80)
    head(cv, c4 - 2, 3, "D", "Gene communities")
    cv.text(c4 + 9, 15, f"fused distance, {s['n_clustered_genes']:,} genes clustered", color=COL_TEXT_SEC)
    comm = data["comm"]
    bx0, bx1, by0, by1 = c4 + 26, W_PX - 6, 50.0, 140.0
    smax = 200.0
    bw = (bx1 - bx0) / len(comm)
    for _, cr in comm.iterrows():
        hit = cr.cluster_id == COMMUNITY
        xx = bx0 + (cr.size_rank - 1) * bw
        hh = (by1 - by0) * cr["size"] / smax
        cv.rect(xx, by1 - hh, xx + bw * (0.98 if hit else 0.82), by1, fill=COL_GENE if hit else COL_COMM)
    cv.line(bx0, by1, bx1, by1, color=COL_RULE, lw=0.5)
    cv.line(bx0 - 2, by0, bx0 - 2, by1, color=COL_RULE, lw=0.5)
    for v in (0, 100, 200):
        yv = by1 - (by1 - by0) * v / smax
        cv.line(bx0 - 4, yv, bx0 - 2, yv, color=COL_RULE, lw=0.5)
        cv.text(bx0 - 5, yv, str(v), color=COL_TEXT_SEC, xanchor="right", yanchor="middle")
    cv.text(c4 + 1, (by0 + by1) / 2, "genes", color=COL_TEXT_SEC, angle=-90, xanchor="center",
            yanchor="middle")
    k2 = int(comm.index[comm.cluster_id == COMMUNITY][0])
    xh = bx0 + k2 * bw + bw / 2
    yh = by1 - (by1 - by0) * s["rop65_community_size"] / smax
    cv.line(xh + 1, yh, xh + 12, yh - 4, color=COL_GENE, lw=0.6)
    cv.text(xh + 13, yh - 9, f"<b>community of {GENE_NAME}</b>", color=COL_GENE, yanchor="middle")
    cv.text(xh + 13, yh, f"{s['rop65_community_size']} genes, incl. {PARTNER_NAME}", color=COL_GENE,
            yanchor="middle")
    cv.text(bx0, by1 + 2, f"{s['n_communities']} communities, largest first", color=COL_TEXT)
    cv.text(bx0, by1 + 11, f"{s['n_committed_genes']:,} genes committed", color=COL_TEXT_SEC)
    cv.text(bx0, by1 + 20, f"{s['community_size_min']}–{s['community_size_max']} genes "
                           f"(median {s['community_size_median']:g})", color=COL_TEXT_SEC)
    return cv.finish()
