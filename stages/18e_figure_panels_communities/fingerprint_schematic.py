"""Fig 3F (Fig 5A before the v8 manuscript): the gene fingerprint schematic (full-width strip, 624 x 141 px).

Code from the figure scripts of the paper: fig4/scripts/build_fingerprint_schematic.py, run as
"--redesign-5a --kz-cube --kz-slice-stack --rearr3 --v8" (the panel fig4_fingerprint_schematic_1page_5a_v8nums_provisional,
2026-12-18, which the v8 manuscript places as Fig 3F). See NOTICE.txt of this stage. The data functions
and the drawing code of that run are unchanged. The changes:

- Only the code of that run is kept. The other variants of the strip (the first strip with the angle
  diagram, community sizes and Proximity Recall, --trim-3e, --rop65-panel, the --rearr and --rearr3
  runs) are not kept. Their flags are constants here: COMM_PANELS "Fig. 4C–E", CUBE_REF "Fig. 3E",
  FA_TEST_REF "Fig. 4E". The --v8 run differs from the earlier --rearr run only in these three text
  labels. Its tables are identical byte for byte to those of the --rearr run and of the v3 run.
- The three text labels are the figure references of the v8 manuscript: the cube of Fig 3E and the
  community panels Fig 4C to 4E and Fig 4E. They are the same as in the image that v8 places.
- The inputs are files in data/ (fingerprint_inputs.py). The distance and co-association matrices of
  the clustering rerun (408 MB) are replaced by their extract (data/communities/fingerprint_extract,
  extract_sm8.py): the rows of the 3 tracked genes and the 16 x 16 blocks of the genes shown.
- The check that the 4,619 clustered genes are the target genes with E and A profiles that are not flat
  needs all profile rows. extract_sm8.py does it. Here its result in the manifest is checked.
- build_tables() does not compute the Proximity Recall example (payload.json.gz, mlrecall/meta.json).
  This panel does not show it.
- The tables are written as TSV files (common.write_tsv), not to fig4/out.
"""
from __future__ import annotations

import math

import numpy as np
import pandas as pd
import plotly.graph_objects as go

import fig4_layout as L1
import fingerprint_inputs as I
import shared_cube
from fig_fonts import PLOTLY_FONT
from tgrn_paper.figures.palette import ACT, REP

# the flags of the run "--redesign-5a --kz-cube --kz-slice-stack --rearr3 --v8"
COMM_PANELS = "Fig. 4C–E"
REDESIGN = True
KZ_CUBE = True
KZ_SLICE_STACK = True
TABLE_TAG = "5a_v8nums"
CUBE_REF = "Fig. 3E"
FA_TEST_REF = "Fig. 4E"

PX_PER_IN = 96.0
IMG_SCALE = 3.2

GENE = "TGME49_305270"        # ROP65, tracked protein of rea002
GENE_NAME = "ROP65"
PARTNER = "TGME49_218270"     # ROP48, rea002
PARTNER_NAME = "ROP48"
COMMUNITY = "ml002"           # = rea002
COMMUNITY_LABEL = "rea002"


def pt_px(points):
    return round(points * 4.0 / 3.0, 2)


# ---- type scale (printed points); 6 pt / 8 px is the spec floor ----
FS_HEAD = pt_px(7.0)
FS_BODY = pt_px(6.0)

# ---- palette ----
COL_TEXT = "#0b0b0b"
COL_TEXT_SEC = "#52514e"
COL_RULE = "#9a9a9a"
COL_GRID = "#d9d9d9"
COL_ARROW = "#6b6b6b"
COL_GENE = "#e69f00"          # rea002 link orange
COL_E = "#4d4d4d"             # expression
COL_A = "#8c510a"             # accessibility
COL_COMM = "#bdbdbd"          # community-size bars


# ===========================================================================
# data
# ===========================================================================
def r_fingerprints():
    """Consensus network as (row = window x factor) x gene, and the unit-length
    split / square-rooted R embedding of every gene (Methods S7.3)."""
    net = I.network_wide()
    genes = list(net.columns[2:])
    w = net[genes].fillna(0.0).to_numpy()
    x = np.sqrt(np.vstack([np.maximum(w, 0.0), np.maximum(-w, 0.0)]))
    norms = np.linalg.norm(x, axis=0)
    assert (norms > 0).all()
    return net[["time", "source_ids"]].reset_index(drop=True), genes, w, x / norms


def temporal_embedding(fn, gene_ids):
    """E/A embedding: drop the duplicated 6 h end point (256 samples), centre +
    unit-scale the profile and its periodic central difference, concatenate
    with weight sqrt(0.5) each (Methods S7.3)."""
    df = I.profiles(fn)
    y = df.loc[gene_ids].to_numpy(dtype=float)[:, :-1]
    assert y.shape[1] == 256
    ydot = (np.roll(y, -1, axis=1) - np.roll(y, 1, axis=1)) / 2.0

    def u(v):
        v = v - v.mean(axis=1, keepdims=True)
        return v / np.linalg.norm(v, axis=1, keepdims=True)

    uy, ud = u(y), u(ydot)
    emb = np.hstack([math.sqrt(0.5) * uy, math.sqrt(0.5) * ud])
    t = df.columns[:-1].astype(float).to_numpy()            # h, 0 .. 5.98
    assert abs(float(df.columns[-1]) - 6.0) < 1e-6
    return dict(t=t, y=y, ydot=ydot, uy=uy, ud=ud, emb=emb)


def build_tables():
    """The tables of the gene slice (R fingerprint, E and A profiles of ROP65 and ROP48) and the numbers
    of the strip."""
    rows, genes, w, x = r_fingerprints()
    factors = sorted(rows.source_ids.unique(), key=str.lower)
    times = sorted(rows.time.unique(), key=lambda s: float(s.split("_")[1].rstrip("h")))
    assert len(factors) == 21 and len(times) == 24
    gi = genes.index(GENE)
    nrow = len(rows)

    # ---- R fingerprint of the example gene: every (window, factor, half) cell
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

    # ---- E / A embeddings of the example gene and its partner
    lay = {}
    ea = []
    for layer in ("E", "A"):
        lay[layer] = temporal_embedding(I.PROFILE_FILES[layer], [GENE, PARTNER])
        L = lay[layer]
        for j, gid in enumerate([GENE, PARTNER]):
            ea.append(pd.DataFrame(dict(gene_id=gid, layer=layer, sample=np.arange(256), time_h=L["t"],
                                        profile_scaled=L["y"][j], derivative=L["ydot"][j],
                                        profile_unit=L["uy"][j], derivative_unit=L["ud"][j])))
    ea_df = pd.concat(ea, ignore_index=True)

    # ---- communities
    labels = I.labels()
    comm = I.clusters()[["cluster_id", "size"]]
    comm = comm.sort_values(["size", "cluster_id"], ascending=[False, True]).reset_index(drop=True)
    assert len(comm) == 108
    assert labels.set_index("target_ids").cluster_ids[GENE] == COMMUNITY
    assert labels.set_index("target_ids").cluster_ids[PARTNER] == COMMUNITY

    summary = dict(
        n_edges=int((w != 0).sum()), n_factors=len(factors), n_windows=len(times), n_target_genes=len(genes),
        n_clustered_genes=int(len(labels)), n_committed_genes=int((labels.cluster_ids != "ml-NA").sum()),
        n_communities=int(len(comm)), community_of_gene=COMMUNITY_LABEL,
        community_size=int(comm.set_index("cluster_id")["size"][COMMUNITY]),
        gene_n_edges=int((w[:, gi] != 0).sum()), gene_n_activation=int((w[:, gi] > 0).sum()),
        gene_n_repression=int((w[:, gi] < 0).sum()), r_coordinates=int(x.shape[0]),
    )
    assert summary["n_edges"] == 308098 and summary["n_clustered_genes"] == 4619
    assert summary["n_committed_genes"] == 3838
    return dict(r=r_df, ea=ea_df, comm=comm, summary=summary, factors=factors, times=times)


# ===========================================================================
# drawing helpers (px, y measured DOWN from the top edge; converted for plotly)
# ===========================================================================
REDESIGN_H = 141              # px; with the 8 + 163 + 8 + 448 px below, the artwork is 768 px = 8 in
W_PX, H_PX = L1.ART_W, REDESIGN_H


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
    """hex_color blended with white: frac 0 -> white, 1 -> the colour."""
    c = [int(hex_color[i:i + 2], 16) for i in (1, 3, 5)]
    return "#" + "".join(f"{round(255 + (v - 255) * frac):02x}" for v in c)


def head(cv, x, y, num, title):
    """Section heading; num = step number (None: title only)."""
    cv.text(x, y, (f"<b>{num}</b>  " if num else "") + f"<b>{title}</b>", size=FS_HEAD)


# ===========================================================================
# the strip
# ===========================================================================
def draw(data):
    """The strip of the run --redesign-5a --kz-cube --kz-slice-stack: step 1 (the cube shared with
    Fig 3E), step 2 (the ROP65 slice as a vertical stack), steps 3 and 4 and the annotator box."""
    cv = Canvas()
    s = data["summary"]
    lp = 8.5                              # line pitch of the stacked 6 pt text lines

    # ---------------- 1  consensus map (cube) ----------------
    head(cv, 22, 3, "1", "Consensus map")
    cv.text(22, 14, f"{CUBE_REF}, read by gene" if REDESIGN else f"{s['n_edges']:,} edges", color=COL_TEXT_SEC)
    # v3: the cube shared with Fig 3E step 1, R only (no A / E slabs)
    fx0, fy0 = 22.0, 38.0
    geo = shared_cube.draw_cube(cv, fx0, fy0, gene_depth=0.55, color=COL_GENE, fs=FS_BODY,
                                labels=dict(factors=f"{s['n_factors']} factors",
                                            windows=f"{s['n_windows']} windows",
                                            genes=f"{s['n_target_genes']:,} genes"))
    fw, dvx = geo["w"], geo["dx"]
    ly1 = 110
    cv.text(4, ly1 + lp, "<b>R</b> regulation (edge weights)", color=COL_TEXT_SEC)
    cv.text(4, ly1 + 2 * lp, f"slice = one gene (<span style='color:{COL_GENE}'>{GENE_NAME}</span>)",
            color=COL_TEXT_SEC)

    # v3: the slice as a vertical stack (R+, R-, E, A; one time axis)
    draw_slice_stack(cv, data, fx0 + fw + dvx + 3)

    # --redesign-5a: steps 3 and 4 + the annotator box
    draw_redesign_right(cv, data)
    return cv.finish()


# ===========================================================================
# --redesign-5a (provisional v2 / v3 of 2026-10-25 / 26)
# ===========================================================================
COL_REA = "#127a6e"           # d_REA / community teal
COMM_COLORS = {"ml002": ("rea002", "#e69f00"), "ml009": ("rea009", "#6a3d9a"), "ml028": ("rea028", "#cc79a7")}
ANCHORS = [("TGME49_305270", "ROP65"), ("TGME49_308010", "ROP67"), ("TGME49_213950", "ACM1")]   # tracked proteins
COL_OTHER, COL_UNASSIGNED = "#9a9a9a", "#ffffff"
COL_ANCHOR_MARK = "#000000"   # anchor triangles
COL_COASSOC = ("#ffffff", COL_REA, "#08403a")   # co-association ramp, fixed 0-1


def draw_slice_stack(cv, data, arrow_x0):
    s = data["summary"]
    lp = 8.5
    c2 = 116.0
    cv.arrow(arrow_x0, 52, c2 - 3, 52)
    cv.text(c2, 3, f"<b>2</b>  <b>Gene slice:</b> <b><span style='color:{COL_GENE}'>{GENE_NAME}</span></b>",
            size=FS_HEAD)
    cv.text(c2, 14, f"{GENE} · {s['community_of_gene']} ({COMM_PANELS})", color=COL_TEXT_SEC)
    r_df, factors, times = data["r"], data["factors"], data["times"]
    px0, px1 = 170.0, 252.0
    rows = {"activation": (24.0, 19.0), "repression": (45.0, 19.0), "E": (67.0, 14.0), "A": (84.0, 14.0)}
    cw, vmax = (px1 - px0) / len(times), r_df.fingerprint_value.max()
    for half, col, lab in (("activation", ACT, "R<b>+</b> activation"), ("repression", REP, "R<b>−</b> repression")):
        y0, h = rows[half]
        ch = h / len(factors)
        cv.text(c2, y0 + h / 2, lab, color=col, yanchor="middle")
        cv.rect(px0, y0, px1, y0 + h, fill="white", line=COL_RULE, lw=0.5)
        sub = r_df[(r_df.half == half) & (r_df.fingerprint_value > 0)]
        for _, rr in sub.iterrows():
            i = times.index(next(tt for tt in times if abs(float(tt.split("_")[1].rstrip("h")) - rr.time_h) < 1e-9))
            j = factors.index(rr.factor)
            cv.rect(px0 + i * cw, y0 + j * ch, px0 + (i + 1) * cw, y0 + (j + 1) * ch,
                    fill=mix(col, 0.25 + 0.75 * rr.fingerprint_value / vmax))
        cv.rect(px0, y0, px1, y0 + h, line=COL_RULE, lw=0.5)             # frame over the cells
        if sub.empty:
            cv.text((px0 + px1) / 2, y0 + h / 2, "no edges", color=COL_TEXT_SEC, xanchor="center", yanchor="middle")
    ea = data["ea"]
    for layer, col, name in (("E", COL_E, "expression"), ("A", COL_A, "accessibility")):
        y0, h = rows[layer]
        cv.text(c2, y0 + h / 2, f"<b>{layer}</b> {name}", color=col, yanchor="middle")
        cv.rect(px0, y0, px1, y0 + h, line=COL_GRID, lw=0.5)
        sub = ea[(ea.gene_id == GENE) & (ea.layer == layer)]
        lo = min(sub.profile_unit.min(), sub.derivative_unit.min())
        hi = max(sub.profile_unit.max(), sub.derivative_unit.max())
        xs = px0 + sub.time_h.to_numpy() / 6.0 * (px1 - px0)

        def yy(v, y0=y0, h=h, lo=lo, hi=hi):
            return y0 + h - 1.0 - (v - lo) / (hi - lo) * (h - 2.0)

        cv.polyline(xs, yy(sub.derivative_unit.to_numpy()), col, lw=0.8, dash="2px,1.5px", opacity=0.75)
        cv.polyline(xs, yy(sub.profile_unit.to_numpy()), col, lw=1.3)
    ya = rows["A"][0] + rows["A"][1]
    for t_, lab, xa in ((0, "0", "center"), (3, "3", "center"), (6, "6 h", "right")):
        xx = px0 + t_ / 6 * (px1 - px0)
        cv.line(xx, ya, xx, ya + 2.0, color=COL_TEXT_SEC, lw=0.5)
        cv.text(xx + (1.0 if xa == "right" else 0), ya + 2.5, lab, color=COL_TEXT_SEC, xanchor=xa)
    cv.text(c2, 110, "R: √w, unit length", color=COL_TEXT_SEC)
    cv.text(c2, 110 + lp, "E, A: profile + derivative (dashed)", color=COL_TEXT_SEC)
    cv.text(c2, 110 + 2 * lp, "256 + 256 samples, unit length", color=COL_TEXT_SEC)


def community_label(cid):
    return "unassigned" if cid == "ml-NA" else cid.replace("ml", "rea")


def community_color(cid):
    """(fill, outline) of a gene's community side-bar cell."""
    if cid in COMM_COLORS:
        return COMM_COLORS[cid][1], None
    return (COL_UNASSIGNED, COL_OTHER) if cid == "ml-NA" else (COL_OTHER, None)


def build_redesign_tables():
    """The 15 genes of steps 3 and 4, their distance and co-association blocks and the numbers of step 4.
    Returns (data, tables): tables = the genes, distances and summary tables of the original run."""
    meta = I.cluster_meta()
    geo, cfg = meta["geometry"], meta["config"]
    assert geo["score_transform"] == "sqrt" and geo["split"] and geo["metric"] == "angnorm" \
        and geo["layers"] == ["R", "E", "A"], geo
    assert "trsqrt" in meta["tag"]
    labels = I.labels().set_index("target_ids")
    clusters = I.clusters().set_index("cluster_id")
    n_universe, n_comm = int(meta["universe"]), int(meta["k"])
    n_committed, n_unassigned = int(meta["committed"]), int(meta["unassigned"])
    assert (n_universe, n_comm, n_committed, n_unassigned) == (4619, 108, 3838, 781) == (
        len(labels), len(clusters), int((labels.cluster_ids != "ml-NA").sum()), int((labels.cluster_ids == "ml-NA").sum()))
    assert (cfg["n_replicates"], cfg["item_frac"]) == (120, 0.8)
    assert labels.cluster_ids[GENE] == COMMUNITY and int(clusters["size"][COMMUNITY]) == 176
    # the 4,619 = the target genes whose E and A profiles are not flat (all 4,713 have R edges):
    # checked by extract_sm8.py on all profile rows
    net_genes = list(I.network_wide().columns[2:])
    man = I.extract_manifest()
    assert len(net_genes) == 4713 and man["checks"]["fig5a_universe_4619_equals_target_genes_with_nonflat_E_and_A"]

    # ---- the 15 genes: each tracked protein (ROP65, ROP67, ACM1) and the 4 genes most often co-clustered
    #      with it (highest co-association in the 120-resample matrix, 4,619-gene universe); ties broken by
    #      the smaller fused distance to the anchor. A gene already taken (or an anchor) is skipped and the
    #      next one used, so the 15 are distinct. Order: anchor, then its 4 by co-association, descending.
    genes = I.extract_genes()
    assert genes == labels.index.tolist()
    anchor_rows = I.extract_array("fp_anchor_rows")        # [co-association, fused distance] x 3 anchors
    names = I.gene_names()
    sel, anchor_of, d_anchor, c_anchor, skipped, ties = [], [], [], [], [], {}
    for a_id, a_name in ANCHORS:
        assert a_id in genes
    taken = {a for a, _ in ANCHORS}
    TIE_TOL = 1e-6
    for ka, (a_id, a_name) in enumerate(ANCHORS):
        ia = genes.index(a_id)
        drow = np.asarray(anchor_rows[1][ka], dtype=float)
        crow = np.asarray(anchor_rows[0][ka], dtype=float)
        assert abs(crow[ia] - 1.0) < 1e-6
        others = np.array([k for k in range(len(genes)) if k != ia])
        order = others[np.lexsort((drow[others], -crow[others]))]    # co-association desc, then d_REA asc
        sel.append(a_id)
        anchor_of.append(a_name)
        d_anchor.append(0.0)
        c_anchor.append(1.0)
        got = 0
        for k in order:
            g = genes[k]
            if g in taken:
                skipped.append(f"{a_name}: {g} (coassoc {crow[k]:.4f}, d {drow[k]:.4f}) already taken")
                continue
            sel.append(g)
            anchor_of.append(a_name)
            d_anchor.append(float(drow[k]))
            c_anchor.append(float(crow[k]))
            taken.add(g)
            got += 1
            if got == 4:
                break
        cut = c_anchor[-1]
        n_tied = int((np.abs(crow[others] - cut) < TIE_TOL).sum())
        n_above = int((crow[others] > cut + TIE_TOL).sum())
        below = crow[others][crow[others] < cut - TIE_TOL]
        ties[a_name] = dict(cutoff=cut, n_at_cutoff=n_tied, n_above=n_above,
                            n_taken_at_cutoff=sum(abs(c - cut) < TIE_TOL for c in c_anchor[-4:]),
                            next_below=float(below.max()) if len(below) else float("nan"),
                            n_coassoc_1=int((np.abs(crow[others] - 1.0) < TIE_TOL).sum()))
    assert len(sel) == 15 == len(set(sel))
    comm_of = [labels.cluster_ids[g] for g in sel]
    gtab = pd.DataFrame(dict(
        order=np.arange(1, 16), anchor=anchor_of, gene_id=sel, name=[names.get(g, g) for g in sel],
        community=[community_label(c) for c in comm_of], cluster_id=comm_of,
        support=[float(labels.support[g]) for g in sel], coassoc_to_anchor=c_anchor, d_rea_to_anchor=d_anchor,
        anchor_cutoff_coassoc=[ties[a]["cutoff"] for a in anchor_of],
        anchor_n_tied_at_cutoff=[ties[a]["n_at_cutoff"] for a in anchor_of],
        bar_color=[community_color(c)[0] for c in comm_of]))
    for a_id, a_name in ANCHORS:
        gtab.loc[gtab.gene_id == a_id, "name"] = a_name
    # the blocks of the 15 genes (and ROP48, row and column 15) in the extract
    blk_ids = I.extract_list("fp_block_genes.txt")
    assert blk_ids == sel + [PARTNER], "the extract does not hold the 15 genes selected here"
    blk = I.extract_array("fp_block")                       # d_R, d_E, d_A, d_fused, co-association
    mats = {}
    for k, lay in enumerate(("R", "E", "A", "fused")):
        mats[lay] = np.asarray(blk[k][:15, :15], dtype=float)
    assert np.allclose(mats["fused"], (mats["R"] + mats["E"] + mats["A"]) / 3.0, atol=2e-7)
    for k in range(3):
        assert np.allclose(mats["fused"][5 * k, 5 * k:5 * k + 5], d_anchor[5 * k:5 * k + 5], atol=1e-7)
    coassoc = np.asarray(blk[4][:15, :15], dtype=float)
    assert np.allclose(coassoc, coassoc.T) and np.allclose(np.diag(coassoc), 1.0)
    for k in range(3):
        assert np.allclose(coassoc[5 * k, 5 * k:5 * k + 5], c_anchor[5 * k:5 * k + 5], atol=1e-7)
    # ---- re-derive from the fingerprint vectors (exactly the stored method?) and compare
    _, ngenes, _, x = r_fingerprints()
    xi = x[:, [ngenes.index(g) for g in sel]]
    d_r = np.arccos(np.clip(xi.T @ xi, 0.0, 1.0)) / (math.pi / 2)
    np.fill_diagonal(d_r, 0.0)
    rec = {"R": d_r}
    for lay in ("E", "A"):
        emb = temporal_embedding(I.PROFILE_FILES[lay], sel)["emb"]
        d = np.arccos(np.clip(emb @ emb.T, -1.0, 1.0)) / math.pi
        np.fill_diagonal(d, 0.0)
        rec[lay] = d
    max_diff = {lay: float(np.abs(rec[lay] - mats[lay]).max()) for lay in rec}
    assert all(v < 1e-5 for v in max_diff.values()), max_diff
    ref = [float(blk[k][0, 15]) for k in range(3)]          # d_R, d_E, d_A of ROP65 and ROP48
    assert [round(v, 3) for v in ref] == [0.590, 0.079, 0.150], ref

    long = []
    for lay, m in list(mats.items()) + [("coassoc", coassoc)]:
        for i, gi in enumerate(sel):
            for j, gj in enumerate(sel):
                long.append(dict(layer=lay, gene_i=gi, community_i=community_label(comm_of[i]), gene_j=gj,
                                 community_j=community_label(comm_of[j]), value=m[i, j]))
    dist_long = pd.DataFrame(long)
    summ = dict(universe_genes_REA=n_universe, resamples=cfg["n_replicates"], gene_fraction=cfg["item_frac"],
                committed=n_committed, communities=n_comm, unassigned=n_unassigned,
                rop65_community="rea002", rea002_size=int(clusters["size"][COMMUNITY]),
                r_score_transform=geo["score_transform"], stored_tag=meta["tag"],
                selection="per anchor: 4 highest co-association (120 resamples, 4,619 genes); ties by smaller d_REA",
                subset=";".join(f"{g}:{community_label(c)}:co{ca:.4f}:d{d:.4f}"
                                for g, c, ca, d in zip(sel, comm_of, c_anchor, d_anchor)),
                ties=";".join(f"{a}: cutoff {v['cutoff']:.4f}, {v['n_at_cutoff']} genes at cutoff for "
                              f"{v['n_taken_at_cutoff']} slots, {v['n_above']} above, next below "
                              f"{v['next_below']:.4f}, {v['n_coassoc_1']} at 1.0" for a, v in ties.items()),
                substitutions="; ".join(skipped) or "none",
                recompute_max_abs_diff=";".join(f"{k}:{v:.2e}" for k, v in max_diff.items()),
                rop65_rop48_dR_dE_dA=";".join(f"{v:.4f}" for v in ref))
    summary = pd.Series(summ, name="value").rename_axis("key").reset_index()
    data = dict(sel=sel, comm=comm_of, mats=mats, coassoc=coassoc, gtab=gtab, ties=ties, n_universe=n_universe,
                n_comm=n_comm, n_committed=n_committed, n_unassigned=n_unassigned, resamples=cfg["n_replicates"],
                frac=cfg["item_frac"], rea002_size=int(clusters["size"][COMMUNITY]))
    return data, dict(genes=gtab, distances=dist_long, summary=summary)


def text_w(s_, bold=False, size_px=FS_BODY):
    from fig_fonts import pil_font
    return pil_font(int(round(size_px * 4)), bold=bold).getlength(s_) / 4.0


def ramp(stops, t):
    """Piecewise-linear colour ramp through hex stops, t in [0, 1]."""
    t = min(max(float(t), 0.0), 1.0)
    k = min(int(t * (len(stops) - 1)), len(stops) - 2)
    u = t * (len(stops) - 1) - k
    a_, b_ = [int(stops[k][i:i + 2], 16) for i in (1, 3, 5)], [int(stops[k + 1][i:i + 2], 16) for i in (1, 3, 5)]
    return "#" + "".join(f"{round(p + (q - p) * u):02x}" for p, q in zip(a_, b_))


def dist_t(m):
    """Per-map scaling of a distance matrix: 0 on the diagonal (darkest), 0.12-1 over its off-diagonal range."""
    n = len(m)
    off = ~np.eye(n, dtype=bool)
    lo, hi = m[off].min(), m[off].max()
    t = 0.12 + 0.88 * (m - lo) / (hi - lo)
    t[~off] = 0.0
    return t


def heat(cv, x0, y0, side, t, stops):
    """n x n heatmap of t in [0, 1] through the colour stops."""
    n = len(t)
    c = side / n
    for i in range(n):
        for j in range(n):
            cv.rect(x0 + j * c, y0 + i * c, x0 + (j + 1) * c, y0 + (i + 1) * c, fill=ramp(stops, t[i, j]))
    cv.rect(x0, y0, x0 + side, y0 + side, line=COL_RULE, lw=0.4)


def side_bars(cv, x, y0, side, comm, w=2.5):
    """One cell per gene: its community (rea002 / rea009 / rea028 colours, other communities gray,
    unassigned open)."""
    c = side / len(comm)
    for i, cid in enumerate(comm):
        fill, line = community_color(cid)
        cv.rect(x, y0 + i * c + 0.25, x + w, y0 + (i + 1) * c - 0.25, fill=fill, line=line, lw=0.35)


def anchor_marks(cv, x, y0, side, n, labels_, fs, label=True):
    """Black triangles (pointing right, tip at x) on the anchor rows (0, 5, 10), with names."""
    c = side / n
    for k, nm in enumerate(labels_):
        yy = y0 + (5 * k + 0.5) * c
        cv.poly([(x - 0.6, yy), (x - 4.0, yy - 2.0), (x - 4.0, yy + 2.0)], fill=COL_ANCHOR_MARK)
        if label:
            cv.text(x - 4.8, yy, f"<b>{nm}</b>", size=fs, color=COL_TEXT, xanchor="right", yanchor="middle")


def draw_redesign_right(cv, data):
    rd = data["rd"]
    fs5 = pt_px(5.0)
    names_a = [nm for _, nm in ANCHORS]
    gray = ("#1c1c1c", "#f4f4f4")
    teal = (COL_REA, "#f1f7f6")

    # ---------------- 3  fused distance ----------------
    c3 = 272.0
    cv.arrow(255.0, 57.0, c3 - 3, 57.0)
    head(cv, c3, 3, "3", "Fused distance")
    cv.text(c3, 14, "each view separately; R as √|w|", color=COL_TEXT_SEC)
    side, gap = 30.0, 4.0
    hy = 35.0
    for k, (lay, col) in enumerate((("R", COL_TEXT), ("E", COL_E), ("A", COL_A))):
        hx = c3 + 2 + k * (side + gap)
        cv.text(hx + side / 2, hy - 1.5, f"<b>d<sub>{lay}</sub></b>", color=col, xanchor="center", yanchor="bottom")
        heat(cv, hx, hy, side, dist_t(rd["mats"][lay]), gray)
    xl, xr = c3 + 2 + side / 2, c3 + 2 + 2 * (side + gap) + side / 2
    ym = hy + side + 3.5
    cv.line(xl, hy + side + 1.5, xl, ym, color=COL_ARROW, lw=0.7)
    cv.line(xr, hy + side + 1.5, xr, ym, color=COL_ARROW, lw=0.7)
    cv.line(xl, ym, xr, ym, color=COL_ARROW, lw=0.7)
    xc = (xl + xr) / 2
    rs = 40.0
    ry = ym + 9.0
    cv.arrow(xc - 4, ym, xc - 4, ry - 0.8, lw=0.7, head=3.0)
    cv.text(xc - 1.5, ym + 0.6, "mean", color=COL_TEXT_SEC)
    rx = xc - rs / 2 - 4
    heat(cv, rx, ry, rs, dist_t(rd["mats"]["fused"]), teal)
    anchor_marks(cv, rx, ry, rs, 15, names_a, fs5)
    side_bars(cv, rx + rs + 1.5, ry, rs, rd["comm"])
    cv.text(rx + rs + 6.5, ry + rs / 2, "<b>d<sub>REA</sub></b>", color=COL_REA, yanchor="middle")
    cv.text(c3, ry + rs + 3.5, "d<sub>REA</sub> = (d<sub>R</sub> + d<sub>E</sub> + d<sub>A</sub>) / 3", color=COL_TEXT)

    # ---------------- 4  reproducible communities ----------------
    c4 = 414.0
    cv.line(c4 - 7, 4, c4 - 7, H_PX - 4, color=COL_GRID, lw=0.6)
    cv.arrow(c3 + 2 + 3 * side + 2 * gap + 4, hy + side / 2, c4 - 10, hy + side / 2)
    head(cv, c4, 3, "4", "Reproducible communities")
    cv.text(c4, 14, f"{rd['n_universe']:,} genes with R, E and A", color=COL_TEXT_SEC)
    cv.text(c4, 22.5, f"{rd['resamples']} resamples of {rd['frac']:.0%} of genes", color=COL_TEXT_SEC)
    bx0, bx1, by0, by1 = c4, W_PX - 2, 34.0, 45.0
    xm = bx0 + (bx1 - bx0) * rd["n_committed"] / rd["n_universe"]
    cv.rect(bx0, by0, xm, by1, fill=COL_REA)
    cv.rect(xm + 0.8, by0, bx1, by1, fill="#d9d9d9")
    cv.text(bx0 + 3, (by0 + by1) / 2, f"<b>{rd['n_committed']:,} genes, {rd['n_comm']} communities</b>",
            color="white", yanchor="middle")
    cv.text((xm + bx1) / 2 + 0.4, (by0 + by1) / 2, f"{rd['n_unassigned']}", color=COL_TEXT, xanchor="center",
            yanchor="middle")
    cv.text(bx1, by1 + 1.0, "unassigned", color=COL_TEXT_SEC, xanchor="right")
    # co-association of the same 15 genes (same order), fixed 0-1 teal ramp
    px0, py0, ps = c4 + 2, 55.0, 50.0
    heat(cv, px0, py0, ps, rd["coassoc"], COL_COASSOC)
    anchor_marks(cv, px0, py0, ps, 15, names_a, fs5, label=False)
    side_bars(cv, px0 + ps + 1.5, py0, ps, rd["comm"])
    tx = px0 + ps + 9
    wg = text_w(GENE_NAME, bold=True)
    cv.rect(tx - 1.5, py0 + 1.0, tx + wg + 1.5, py0 + 10.5, line=COL_GENE, lw=0.8)
    cv.text(tx, py0 + 2.0, f"<b>{GENE_NAME}</b>", color=COL_TEXT)
    cv.text(tx + wg + 4, py0 + 2.0, f"→ <b>{COMMUNITY_LABEL}</b> ({rd['rea002_size']} genes)", color=COL_TEXT)
    cv.text(tx, py0 + 15.0, "left: co-association of the same", color=COL_TEXT_SEC)
    cv.text(tx, py0 + 23.5, f"15 genes across the {rd['resamples']} resamples", color=COL_TEXT_SEC)
    # colour scale 0-1
    sx0, sx1, sy = tx, tx + 50.0, py0 + 36.0
    for k in range(25):
        cv.rect(sx0 + k * (sx1 - sx0) / 25, sy, sx0 + (k + 1) * (sx1 - sx0) / 25 + 0.2, sy + 3.5,
                fill=ramp(COL_COASSOC, (k + 0.5) / 25))
    cv.rect(sx0, sy, sx1, sy + 3.5, line=COL_RULE, lw=0.3)
    cv.text(sx0, sy + 4.5, "0", size=fs5, color=COL_TEXT_SEC, xanchor="center")
    cv.text(sx1, sy + 4.5, "1", size=fs5, color=COL_TEXT_SEC, xanchor="center")

    # ---------------- separate REA-neighbor test (Functional Annotator) ----------------
    fx0, fy0, fx1, fy1 = c4 - 2, 110.0, W_PX - 1, H_PX - 1.5
    cv.rect(fx0, fy0, fx1, fy1, line=COL_GENE, lw=0.8)
    cv.text(fx0 + 3, fy0 + 2.5, "<b>Separate REA-neighbor test</b> (Functional Annotator):", color=COL_TEXT)
    wg = text_w(GENE_NAME, bold=True)
    cv.rect(fx0 + 1.8, fy0 + 11.3, fx0 + 4.2 + wg, fy0 + 20.3, line=COL_GENE, lw=0.7)
    cv.text(fx0 + 3, fy0 + 12, f"<b>{GENE_NAME}</b> → ", color=COL_TEXT)
    x_n = fx0 + 3 + wg + text_w(" → ")                  # "nearest" and the continuation share this x
    cv.text(x_n, fy0 + 12, "nearest annotated genes nominate", color=COL_TEXT)
    cv.text(x_n, fy0 + 20.5, f"<b>rhoptry</b> (candidate; tested in {FA_TEST_REF})", color=COL_TEXT)


def make():
    """(figure, tables): the strip and its tables (fingerprint_R, profiles_EA, genes, distances, summary)."""
    d_ = build_tables()
    d_["rd"], t = build_redesign_tables()
    fig = draw(d_)
    return fig, dict(fingerprint_R=d_["r"], profiles_EA=d_["ea"], **t)
