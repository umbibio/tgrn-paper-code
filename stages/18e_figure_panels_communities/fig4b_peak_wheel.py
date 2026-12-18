"""Fig 4B (Fig 5C before the v8 manuscript): the 108 communities at their expression peak (wheel) and
the FA annotation cards.

A copy of the parts of tgrn-figures fig4/scripts/build_peak_wheel.py that the placed panel uses
(the run --fa-cards --fa-final: build_cards8(fa_cards=True)), see NOTICE. Changes to the copy:

  * The community tables come from assets.py (made again from data/communities), the members from
    data/communities/members_long.csv.gz.
  * The hyperLOPIT call of each gene (allocation and probability) comes from gene_localization.csv
    of the gene-communities run and not from the sqrt v5_payload.json. The calls are the same. A gene
    without a row counts as "not measured": this changes the "no call" and "not detected" counts of
    20 measured genes with probability < 0.99, which the FA cards do not show.
  * The card numbers come from fig4b_fa_counts.py (the copy of fa_imputation_counts.py), not from
    its CSV file. The table is written and read again first, as the original script read it.
  * The link colors and badge size of the page assembler (build_assembled_pdf.py) are copied here.
  * The cross-check against the superseded 8-card panel table is not made.
  * The figure is written with common.export_plotly, the card table is returned.
"""
import math

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from reportlab.pdfbase.pdfmetrics import stringWidth

import assets as A
import fig4_layout as L1
from common import DATA, export_plotly
from fig4b_fa_counts import fa_imputation_counts
from legacy_csv import read_csv, roundtrip

BASE = f"fig4_peak_wheel{L1.SUFFIX}"                   # Figure 5 C (build_cards8)
MEMBERS = DATA / "communities" / "members_long.csv.gz"
GENE_LOC = DATA / "communities" / "gene_localization.csv"
GENES = DATA / "annotation" / "community_functional_tightness" / "gene_functional_states.csv.gz"

CYCLE = 6.0
BIN_H = 0.125                 # peak-time bin (h) = 7.5 deg
G1_WAVE_MAX_H = 2.0           # G1 wave: peak < 2 h
PROB_MIN = 0.99
IMG_SCALE = 3.2

# slide 16 order; badges 3 and 4 have no card ("no matching compartment")
BADGES = ["rea012", "rea007", "rea015", "rea001", "rea002", "rea005", "rea018", "rea006"]
NO_CARD = {"rea015", "rea001"}

# ---- house palette ----
PHASE_COL = {"G1a": "#4a3aa7", "G1b": "#2a78d6", "S": "#1baf7a", "M": "#eda100", "C": "#e34948"}
PHASE_TXT = {"G1a": "#ffffff", "G1b": "#ffffff", "S": "#ffffff", "M": "#1a1a1a", "C": "#ffffff"}
PHASES5 = [("G1a", 0.0, 1.6), ("G1b", 1.6, 3.7), ("S", 3.7, 4.9), ("M", 4.9, 5.6), ("C", 5.6, 6.0)]
WAVE_COL = {"G1": ("#0f6e5c", "#a9ded0"), "S->C": ("#6e6e6e", "#cbcbcb")}   # (badged, other); Fig 5B teal
CARD_FILL = "#f4f4f2"
SEG_COL = {"named": "#3b4754", "other": "#e3d5bb", "nocall": "#cfcfcf", "notdet": "#ffffff"}
SEG_LABEL = {"named": "Named", "other": "Other", "nocall": "No call", "notdet": "Not detected"}
COL_TEXT, COL_SEC, COL_LINE = "#0b0b0b", "#52514e", "#8c8c8c"
from fig_fonts import PLOTLY_FONT as FONT, RL_BOLD, RL_FONT, register_reportlab  # noqa: E402  Arial


def pt_px(points):
    return round(points * 4.0 / 3.0, 2)


FS6, FS65, FS5 = pt_px(6.0), pt_px(6.5), pt_px(5.0)

# ---- geometry (layout px, origin top-left) ----
# H: height of the superseded six-card C and of the provisional variants (build, build_dfh,
# build_plus_dfh; the pre-2026-10-22 SLIDE_H). Figure 5 C (build_cards8) is L1.SLIDE_H tall.
H_SLIDE16 = 139
W, H = L1.SLIDE_W, H_SLIDE16
R_RING_IN, R_RING_OUT = 20.5, 28.0
R_STACK0, R_STACK_MAX = 30.5, 61.0
BADGE_R = 4.3
BADGE_GAP = 6.5               # stack end -> badge centre, minus BADGE_R


# ----------------------------------------------------------------------------- data
def load():
    t = A.community_timing()
    t = t[t["clustering"] == "rea"].set_index("cluster_id")
    assert len(t) == 108
    mem = pd.read_csv(MEMBERS, usecols=["cluster_id", "gene_id"])
    sizes = mem.groupby("cluster_id").size()
    assert (sizes.reindex(t.index) == t["size"]).all(), "members_long sizes != community_timing sizes"
    gl = read_csv(GENE_LOC)
    genes = pd.read_csv(GENES, usecols=["model", "gene_id"])           # the 4,619 clustered genes
    genes = genes.loc[genes["model"] == "REA", "gene_id"]
    hl = pd.DataFrame({"gene_id": genes}).merge(
        gl.rename(columns={"loc_class": "alloc", "joint_prob": "prob"})[["gene_id", "alloc", "prob"]],
        on="gene_id", how="left")
    hl["status"] = np.where(hl["gene_id"].isin(gl["gene_id"]), "measured", "not_measured")
    assert len(hl) == 4619 and set(mem["gene_id"]) <= set(hl["gene_id"])
    cmap = dict(zip(gl["loc_class"], gl["loc_compartment"]))
    hi = hl["prob"] >= PROB_MIN
    assert hl.loc[hi, "alloc"].isin(cmap).all(), "class without a compartment name"
    hl["comp"] = hl["alloc"].map(cmap).where(hi)
    enr = A.community_compartment_enrichment()
    enr = enr[enr["clustering"] == "rea"]
    return t, mem.merge(hl, on="gene_id", how="left"), hl, enr


def card_rows(t, x, hl, enr):
    N = len(hl)
    K = hl.dropna(subset=["comp"]).groupby("comp").size()
    rows = []
    for b, cid in enumerate(BADGES, start=1):
        if cid in NO_CARD:
            e = enr[enr["cluster_id"] == cid]
            rows.append(dict(badge=b, cluster_id=cid, card=False, peak_h=t.loc[cid, "expr_peak_time"],
                             genes=int(t.loc[cid, "size"]),
                             top_enriched=(e.sort_values("q")["compartment"].iloc[0] if len(e) else "")))
            continue
        comp = enr[enr["cluster_id"] == cid].sort_values("q")["compartment"].iloc[0]
        s = x[x["cluster_id"] == cid]
        n = len(s)
        named = int((s["comp"] == comp).sum())
        other = int((s["comp"].notna() & (s["comp"] != comp)).sum())
        nocall = int(((s["status"] == "measured") & s["comp"].isna()).sum())
        notdet = int((s["status"] != "measured").sum())
        assert named + other + nocall + notdet == n == t.loc[cid, "size"]
        rows.append(dict(badge=b, cluster_id=cid, card=True, compartment=comp, peak_h=t.loc[cid, "expr_peak_time"],
                         genes=n, named=named, other=other, nocall=nocall, notdet=notdet,
                         pct=100.0 * named / n, fold=(named / n) / (K[comp] / N), K=int(K[comp]), N=N,
                         top_enriched=comp))
    return pd.DataFrame(rows)


def text(ann, s, x, y, size=FS6, color=COL_TEXT, xa="center", ya="middle", bold=False):
    ann.append(dict(text=f"<b>{s}</b>" if bold else s, x=x, y=y, xref="x", yref="y", xanchor=xa, yanchor=ya,
                    showarrow=False, font=dict(size=size, color=color, family=FONT)))


def text_w(s, size, bold=False):
    register_reportlab()
    return stringWidth(s, RL_BOLD if bold else RL_FONT, size)


def spread(angles_deg, radii, min_px):
    """Push sorted angles apart so neighbouring badges (at their radii) are at
    least min_px apart along the smaller radius, keeping their mean."""
    a = list(angles_deg)
    for _ in range(500):
        moved = False
        for i in range(len(a) - 1):
            d = a[i + 1] - a[i]
            min_sep = math.degrees(min_px / min(radii[i], radii[i + 1]))
            if d < min_sep - 1e-9:
                s = (min_sep - d) / 2.0
                a[i] -= s
                a[i + 1] += s
                moved = True
        if not moved:
            break
    return a
DFH = [("rea002", "ROP65"), ("rea009", "ROP67"), ("rea028", "ACM1")]   # D, F, H; names as in the E/G/I IMF labels


# the D/F/H link colors and badges of the page assembler (fig4/scripts/build_assembled_pdf.py)
LINK_COLORS = {
    "rea002": (0xe6 / 255, 0x9f / 255, 0x00 / 255),
    "rea009": (0x6a / 255, 0x3d / 255, 0x9a / 255),
    "rea028": (0xcc / 255, 0x79 / 255, 0xa7 / 255),
}
LINK_TEXT = {"rea002": (0, 0, 0), "rea009": (1, 1, 1), "rea028": (0, 0, 0)}   # badge number ink
LINK_BADGE_R_PX = 4.6
LINK_FONT_PX = 8.0                      # 6 pt
DETAILS = ["rea002", "rea009", "rea028"]   # the D, F and H detail panels, top to bottom


def dfh_link_style():
    """Link colors / badge geometry exactly as build_assembled_pdf draws them beside D/F/H."""
    hexc = {c: "#" + "".join(f"{round(v * 255):02x}" for v in LINK_COLORS[c]) for c, _ in DFH}
    ink = {c: "#" + "".join(f"{round(v * 255):02x}" for v in LINK_TEXT[c]) for c, _ in DFH}
    assert DETAILS == [c for c, _ in DFH], f"assembler D/F/H order {DETAILS}"
    return hexc, ink, LINK_BADGE_R_PX, LINK_FONT_PX


def dfh_card_rows(t, x, hl, enr):
    N = len(hl)
    K = hl.dropna(subset=["comp"]).groupby("comp").size()
    rows = []
    for b, (cid, gene) in enumerate(DFH, start=1):
        e = enr[enr["cluster_id"] == cid].sort_values("q")
        s = x[x["cluster_id"] == cid]
        n = len(s)
        if len(e):
            comp, q, sig = e["compartment"].iloc[0], float(e["q"].iloc[0]), True
            assert q < 0.05
        else:   # no significant compartment: largest called compartment, ties -> fail loudly
            vc = s["comp"].value_counts()
            assert len(vc) and (len(vc) == 1 or vc.iloc[0] > vc.iloc[1]), f"{cid}: tie for largest call {vc.to_dict()}"
            comp, q, sig = vc.index[0], float("nan"), False
        named = int((s["comp"] == comp).sum())
        other = int((s["comp"].notna() & (s["comp"] != comp)).sum())
        nocall = int(((s["status"] == "measured") & s["comp"].isna()).sum())
        notdet = int((s["status"] != "measured").sum())
        assert named + other + nocall + notdet == n == t.loc[cid, "size"]
        rows.append(dict(badge=b, cluster_id=cid, gene=gene, significant=sig,
                         shown=("most significant enrichment" if sig else "largest called compartment (no significant enrichment)"),
                         compartment=comp, q=q, peak_h=t.loc[cid, "expr_peak_time"], genes=n, named=named,
                         other=other, nocall=nocall, notdet=notdet, called=named + other, measured=n - notdet,
                         pct=100.0 * named / n, fold=(named / n) / (K[comp] / N), K=int(K[comp]), N=N,
                         top_enriched=(comp if sig else "")))
    return pd.DataFrame(rows)


def fmt_fold(f):
    return f"{f:.0f}-fold" if f >= 10 else f"{f:.1f}-fold"


# ----------------------------------------------------------------------------- six cards + D/F/H (opt-in)
# PROVISIONAL alternate panel C for review (2026-10-22): the six slide cards of
# build() plus rea009 and rea028 (the other two D/F/H communities), eight cards
# in peak-time order, same 346 x 139 px (the assembler asserts C's size and the
# caption leaves < 1 pt of slack over its 24 pt bottom margin, so C cannot grow).
# Badges: the three D/F/H communities get the assembler's filled link-color
# badges 1-3 (wheel and cards); the other five carded communities get open
# lowercase-letter badges a-e in card order, so no number appears twice; the
# slide's badges 3/4 (rea015, rea001: no card) are dropped and their blocks take
# the light (unbadged) shade.  Card numbers for the six are card_rows() exactly;
# rea009/rea028 are dfh_card_rows() (rea028: no significant compartment -> bar
# against its largest call, plus a muted text-only line with its curated ToxoDB
# gene set from community_go_leaf_terms.csv, annotation == "toxodb", the row
# set panel H's title term is picked from).  To fit eight cards: wave key moved
# under the no-peak label, cards widened to start at PL_CARD_X0, card type
# 6 pt name / 5 pt meta and numbers, numbers right-aligned under the bar.
# Writes NEW files only (PL_BASE.*, PL_BASE_cards.csv).
PL_BASE = "fig4_peak_wheel_plus_dfh_provisional"
PL_LETTERS = "abcde"
COL_MUTED = "#6f6e6a"


# ----------------------------------------------------------------------------- 8 cards: Figure 5 C (default)
# build_plus_dfh() as promoted from the _trial8 page (2026-10-22): same eight
# cards, badges, card numbers and colors, C = fig4_layout.SLIDE_H tall, and
#   - the wheel is scaled up by C8_S (all radii; badges keep their size),
#   - the wave key sits in the top-right corner of the wheel area,
#   - card type 6.5 pt names / 6 pt meta and numbers,
#   - the rea028 card drops the curated gene-set line; its title is the bar's
#     compartment with that community's (non-significant) enrichment q from the
#     full upstream table, in gray italics ("ER (q = 1)" · ACM1), so every card
#     has two lines,
#   - cards 18.7 px tall (~1 px padding, 0.5 px gaps; 21.5 px on the trial page,
#     whose freed 26 px went to the D/F/H stack).
# Writes C8_BASE.* (= BASE, fig4_peak_wheel_1page) and C8_BASE_cards.csv.
C8_BASE = BASE
C8_H = L1.SLIDE_H
C8_S = 1.30                   # wheel scale vs build()/build_plus_dfh() radii
C8_CARD_X0 = 128.0
C8_KEY_H = 10.0
C8_GAP = 0.5                  # between cards (was 1.0 on the _trial8 page)
C8_TXT_DX = 13.5
C8_RIGHT = W - 3.0
C8_FS_NAME, C8_FS_META = FS65, FS6
C8_ASC_N = 0.716 * C8_FS_NAME  # cap height of the name line, px
C8_ASC_M = 0.716 * C8_FS_META
C8_DESC_N, C8_DESC_M = 0.21 * C8_FS_NAME, 0.21 * C8_FS_META
C8_PITCH1, C8_PITCH2 = 8.8, 8.4   # baseline pitch: name -> meta line, meta -> third line
C8_BAR_H = 4.6
C8_WK_PITCH = 8.5             # wave key rows
C8_WHEEL_DY = 3.0             # wheel centre below the panel's mid-height (badge e clears the wave key)


def build_cards8(fa_cards=True):
    assert fa_cards, "this copy makes the FA cards only (--fa-cards)"
    hexc, ink, b_r, b_font = dfh_link_style()
    t, x, hl, enr = load()
    six = card_rows(t, x, hl, enr)
    six = six[six["card"]].copy()
    dfh = dfh_card_rows(t, x, hl, enr).set_index("cluster_id")
    dfh_num = {c: k for k, (c, _) in enumerate(DFH, start=1)}
    gene_of = dict(DFH)
    rows = []
    for r in six.itertuples():          # as build_plus_dfh()
        d = dict(cluster_id=r.cluster_id, slide_badge=r.badge, compartment=r.compartment, significant=True,
                 peak_h=r.peak_h, genes=r.genes, named=int(r.named), other=int(r.other), nocall=int(r.nocall),
                 notdet=int(r.notdet), pct=r.pct, fold=r.fold, K=r.K, N=r.N,
                 fold_txt=f"{int(math.floor(r.fold + 0.5))}-fold")
        if r.cluster_id in dfh.index:
            e = dfh.loc[r.cluster_id]
            assert (e["named"], e["genes"], e["compartment"]) == (d["named"], d["genes"], d["compartment"])
            d["q"] = e["q"]
        rows.append(d)
    for cid in ("rea009", "rea028"):
        e = dfh.loc[cid]
        rows.append(dict(cluster_id=cid, slide_badge=None, compartment=e["compartment"],
                         significant=bool(e["significant"]), q=e["q"], peak_h=e["peak_h"], genes=int(e["genes"]),
                         named=int(e["named"]), other=int(e["other"]), nocall=int(e["nocall"]),
                         notdet=int(e["notdet"]), pct=e["pct"], fold=e["fold"], K=int(e["K"]), N=int(e["N"]),
                         fold_txt=fmt_fold(e["fold"])))
    cards = pd.DataFrame(rows).sort_values("peak_h").reset_index(drop=True)
    cards["slide_badge"] = cards["slide_badge"].astype("Int64")
    assert len(cards) == 8
    k_open = iter(PL_LETTERS)
    cards["badge"] = [str(dfh_num[c]) if c in dfh_num else next(k_open) for c in cards["cluster_id"]]
    cards["badge_style"] = ["filled link color" if c in dfh_num else "open" for c in cards["cluster_id"]]
    cards["gene"] = [gene_of.get(c, "") for c in cards["cluster_id"]]
    cards["bar_compartment_basis"] = ["most significant enrichment" if s else "largest call (no significant enrichment)"
                                      for s in cards["significant"]]
    ids = list(cards["cluster_id"])
    lab = dict(zip(cards["cluster_id"], cards["badge"]))

    tg1 = t[t["expr_peak_time"] < G1_WAVE_MAX_H]
    tsc = t[t["expr_peak_time"] >= G1_WAVE_MAX_H]
    gap = (round(float(tg1["expr_peak_time"].max()), 2), round(float(tsc["expr_peak_time"].min()), 2))

    def rad_of(cid):
        return b_r if cid in dfh_num else BADGE_R

    # ---- wheel geometry relative to its centre (radii x C8_S), then placed
    r_in, r_out, r0s, rmax = R_RING_IN * C8_S, R_RING_OUT * C8_S, R_STACK0 * C8_S, R_STACK_MAX * C8_S

    def pol(r, h, c=(0.0, 0.0)):
        a = 2 * math.pi * h / CYCLE
        return c[0] + r * math.sin(a), c[1] - r * math.cos(a)

    tt = t.reset_index()
    tt["bin"] = np.floor(tt["expr_peak_time"] / BIN_H).astype(int)
    tt["wave"] = np.where(tt["expr_peak_time"] < G1_WAVE_MAX_H, "G1", "S->C")
    bin_sum = tt.groupby("bin")["size"].sum()
    k_px = (rmax - r0s) / bin_sum.max()
    blocks = []
    for b, g in tt.groupby("bin"):
        r = r0s
        for row in g.sort_values(["size", "cluster_id"]).itertuples():
            r1 = r + row.size * k_px
            blocks.append(dict(cluster_id=row.cluster_id, wave=row.wave, bin=b, bin_h0=b * BIN_H, r0=r, r1=r1))
            r = r1
    blocks = pd.DataFrame(blocks)
    stack_end = blocks.groupby("bin_h0")["r1"].max()
    assert len(blocks) == 108
    bb = blocks.set_index("cluster_id").loc[ids]
    ang = [(r.bin_h0 + BIN_H / 2.0) / CYCLE * 360.0 for r in bb.itertuples()]
    rad = [stack_end.loc[r.bin_h0] + BADGE_GAP + rad_of(c) for c, r in zip(ids, bb.itertuples())]
    order = np.argsort(ang)
    sp = spread([ang[i] for i in order], [rad[i] for i in order], 2 * b_r + 2.0)
    badge_rel = {}
    for k, i in enumerate(order):
        badge_rel[ids[i]] = (rad[i], sp[k])
    # extents (relative): block corners, badges, the no-peak label
    ex = []
    for r in blocks.itertuples():
        for hh in np.linspace(r.bin_h0, r.bin_h0 + BIN_H, 4):
            ex.append(pol(r.r1, hh))
    for cid, (r_b, a_b) in badge_rel.items():
        bx, by = pol(r_b, a_b / 360.0 * CYCLE)
        rr = rad_of(cid)
        ex += [(bx - rr, by - rr), (bx + rr, by + rr)]
    lxr, lyr = pol(r0s + 13.0, 2.85)
    w_np = 1.06 * max(text_w("No peaks", FS6), text_w(f"{gap[0]:.1f}–{gap[1]:.1f} h", FS6))
    ex += [(lxr - w_np / 2, lyr - 3.6 - FS6 / 2), (lxr + w_np / 2, lyr + 4.2 + FS6 / 2)]
    exx, exy = [p[0] for p in ex], [p[1] for p in ex]
    cx_ = 2.0 - min(exx)                                       # left edge 2 px in
    cy_ = (C8_H - (max(exy) + min(exy))) / 2.0 + C8_WHEEL_DY   # centred vertically, nudged down clear of the wave key
    assert cx_ + max(exx) <= C8_CARD_X0 - 3.0, f"wheel {cx_ + max(exx):.1f} px runs into the cards (s={C8_S})"
    assert cy_ + min(exy) >= 1.0 and cy_ + max(exy) <= C8_H - 1.0, "wheel taller than the panel"
    C = (cx_, cy_)

    def P(r, h):
        return pol(r, h, C)

    def sec(r0_, r1_, h0, h1, n=10):
        pts = [P(r1_, h0 + (h1 - h0) * k / n) for k in range(n + 1)]
        pts += [P(r0_, h1 - (h1 - h0) * k / n) for k in range(n + 1)]
        return "M " + " L ".join(f"{a:.3f},{b:.3f}" for a, b in pts) + " Z"

    shapes, ann, texts = [], [], []

    def any_badge(cid, bx, by):
        if cid in dfh_num:
            shapes.append(dict(type="circle", xref="x", yref="y", x0=bx - b_r, x1=bx + b_r, y0=by - b_r,
                               y1=by + b_r, fillcolor=hexc[cid], line=dict(width=0)))
            text(ann, lab[cid], bx, by + 0.2, size=b_font, color=ink[cid], bold=True)
        else:
            shapes.append(dict(type="circle", xref="x", yref="y", x0=bx - BADGE_R, x1=bx + BADGE_R,
                               y0=by - BADGE_R, y1=by + BADGE_R, fillcolor="white",
                               line=dict(color=COL_TEXT, width=0.6)))
            text(ann, lab[cid], bx, by - 0.3, size=FS6, color=COL_TEXT)

    def stext(s, x_, baseline, fs, color, xa):
        texts.append(go.Scatter(x=[x_], y=[baseline - 0.25 * fs], mode="text", text=[s],
                                textposition="middle right" if xa == "left" else "middle left",
                                textfont=dict(size=fs, color=color, family=FONT), hoverinfo="skip",
                                showlegend=False, cliponaxis=False))

    # ---- phase ring (labels 6 pt once the ring is >= 9 px wide), 0 h / 3 h
    fs_ph = FS6 if (r_out - r_in) >= 9.0 else FS5
    for p, a, b in PHASES5:
        shapes.append(dict(type="path", path=sec(r_in, r_out, a + 0.012, b - 0.012, n=24),
                           fillcolor=PHASE_COL[p], line=dict(width=0)))
        hm = (a + b) / 2.0
        xm, ym = P((r_in + r_out) / 2.0, hm)
        th = hm / CYCLE * 360.0
        ang_ = th if (th <= 90.0 or th >= 270.0) else th - 180.0
        ann.append(dict(text=f"<b>{p}</b>", x=xm, y=ym, xref="x", yref="y", xanchor="center", yanchor="middle",
                        textangle=ang_, showarrow=False, font=dict(size=fs_ph, color=PHASE_TXT[p], family=FONT)))
    text(ann, "0 h", C[0], C[1] - 12.0, size=FS65, color=COL_SEC)
    text(ann, "3 h", C[0], C[1] + 12.0, size=FS65, color=COL_SEC)

    # ---- blocks: D/F/H in link colors, the other carded communities dark, the rest light
    for r in blocks.itertuples():
        h0, h1 = r.bin_h0 + 0.006, r.bin_h0 + BIN_H - 0.006
        col = hexc.get(r.cluster_id, WAVE_COL[r.wave][0 if r.cluster_id in ids else 1])
        shapes.append(dict(type="path", path=sec(r.r0, r.r1, h0, h1, n=6), fillcolor=col,
                           line=dict(color="white", width=0.3)))

    # ---- no-peak gap
    for (px, py) in [P(r0s + 1.5, gap[0] + (gap[1] - gap[0]) * k / n_)
                     for n_ in [max(2, int(2 * math.pi * (r0s + 1.5) * (gap[1] - gap[0]) / CYCLE / 2.6))]
                     for k in range(n_ + 1)]:
        shapes.append(dict(type="circle", xref="x", yref="y", x0=px - 0.45, x1=px + 0.45, y0=py - 0.45,
                           y1=py + 0.45, fillcolor=COL_LINE, line=dict(width=0)))
    lx, ly = P(r0s + 13.0, 2.85)
    text(ann, "No peaks", lx, ly - 3.6, size=FS6, color=COL_SEC)
    text(ann, f"{gap[0]:.1f}–{gap[1]:.1f} h", lx, ly + 4.2, size=FS6, color=COL_SEC)

    # ---- badges with leader lines
    badge_xy = {}
    for cid in ids:
        r_b, a_b = badge_rel[cid]
        badge_xy[cid] = P(r_b, a_b / 360.0 * CYCLE)
        row = bb.loc[cid]
        x0, y0 = P(row.r1 if row.r1 >= stack_end.loc[row.bin_h0] - 1e-9 else (row.r0 + row.r1) / 2.0,
                   row.bin_h0 + BIN_H / 2.0)
        x1, y1 = P(r_b - rad_of(cid), a_b / 360.0 * CYCLE)
        shapes.append(dict(type="line", xref="x", yref="y", x0=x0, y0=y0, x1=x1, y1=y1,
                           line=dict(color=COL_LINE, width=0.6)))
    letter_box = 14 / 0.75 + 1.0
    for cid in ids:
        bx, by = badge_xy[cid]
        rr = rad_of(cid)
        any_badge(cid, bx, by)
        assert rr <= bx <= C8_CARD_X0 - rr - 2 and rr <= by <= C8_H - rr, (cid, bx, by)
        assert not (bx - rr < letter_box and by - rr < letter_box), f"badge {lab[cid]} under the letter box"
    for i in range(len(ids)):
        for j in range(i + 1, len(ids)):
            assert math.dist(badge_xy[ids[i]], badge_xy[ids[j]]) >= rad_of(ids[i]) + rad_of(ids[j]) + 1.0, \
                "badges overlap"

    # ---- wave key: top-right corner of the wheel area, text right edge 4 px left of the cards
    labels_wk = (("G1", "G1 wave"), ("S->C", "S→C wave"))
    wk_w = 11.5 + 1.06 * max(text_w(lb, FS6) for _, lb in labels_wk)
    kx = C8_CARD_X0 - 4.0 - wk_w
    ky0 = 5.0
    for j, (wave, label) in enumerate(labels_wk):
        yy = ky0 + C8_WK_PITCH * j
        for k, col in enumerate(WAVE_COL[wave][::-1]):
            shapes.append(dict(type="rect", xref="x", yref="y", x0=kx + 4.6 * k, x1=kx + 4.6 * k + 4.0,
                               y0=yy - 2.6, y1=yy + 2.6, fillcolor=col, line=dict(width=0)))
        text(ann, label, kx + 11.5, yy, size=FS6, color=COL_TEXT, xa="left")
    wk_box = (kx - 1.0, 0.0, C8_CARD_X0 - 3.0, ky0 + C8_WK_PITCH + FS6 / 2 + 1.0)
    for cid in ids:                      # key clear of every badge and block
        bx, by = badge_xy[cid]
        rr = rad_of(cid)
        assert bx + rr < wk_box[0] or by - rr > wk_box[3], f"badge {lab[cid]} under the wave key"
    for r in blocks.itertuples():
        for hh in np.linspace(r.bin_h0, r.bin_h0 + BIN_H, 4):
            px, py = P(r.r1, hh)
            assert px < wk_box[0] or py > wk_box[3], f"block {r.cluster_id} under the wave key"

    # PROVISIONAL FA-imputation cards: same wheel/badges above, own cards + files
    return c8_fa_section(cards, shapes, ann, texts, any_badge, stext, rad_of, hexc, dfh_num, lab,
                         badge_xy, k_px, (cx_, cy_), ids)


# ----------------------------------------------------------------------------- FA-imputation cards (opt-in)
# PROVISIONAL alternate panel C for review (2026-10-23): build_cards8()'s wheel,
# badges, card order and size (346 x 163), with cards that show the
# functional-annotation (FA) imputation of each card's term instead of the
# hyperLOPIT make-up.  Numbers are read (not recomputed) from
# planning/fig5c_annotation_cards_2026-10-23/fa_imputation_counts.csv (see its
# fa_imputation_counts.py for definitions).  Per card:
#   line 1  term (rea028: the curated budding set) · gene | FA bar over ALL
#           members | three test squares, fixed order hyperLOPIT, GO, FA
#           (filled q < 0.05, open n.s., dotted + slash n/a);
#   line 2  community id | "imputed/members imputed · new (hypothetical)".
# Bar: known & imputed | new imputed (the D/F/H cards in their link color, the
# others dark, as the hyperLOPIT "Named" segment is now) | known, not imputed |
# other FA call | no FA call.  Two-row key above the cards.  Writes NEW files
# only (FA_BASE.*, FA_BASE_cards.csv).
FA_BASE = "fig4_peak_wheel_fa_fa4619_provisional"   # --fa-final
FA_CSV = "fig4b_fa_counts.fa_imputation_counts()"     # the FA-final fa_imputation_counts.csv
FA_KEY_H = 17.0
FA_KEY_Y = (4.25, 12.75)      # key row centres
FA_PITCH1 = 8.4               # name -> second line baseline
FA_SQ = 5.5                   # test square side
FA_SQ_PITCH = 11.5
FA_BAR_GAP = 3.5              # bar end -> first square
FA_SEGS = ["known_imputed", "new_imputed", "known_not_imputed", "other_call", "no_call_segment"]
FA_SEG_COL = {"known_imputed": "#8f9aa6", "new_imputed": SEG_COL["named"], "known_not_imputed": "#d5dade",
              "other_call": SEG_COL["other"], "no_call_segment": "#ffffff"}
FA_SEG_LABEL = {"known_imputed": "Known, imputed", "new_imputed": "New, imputed",
                "known_not_imputed": "Known, missed", "other_call": "Other call", "no_call_segment": "No call"}
FA_TESTS = [("hl", "LOPIT"), ("go", "GO"), ("fa", "FA")]
FA_SQ_ON = "#2b2b2b"
FA_TITLE = {"rea028": "Budding (curated)"}


def c8_fa_section(cards, shapes, ann, texts, any_badge, stext, rad_of, hexc, dfh_num, lab, badge_xy, k_px,
                  centre, ids):
    counts, _ = fa_imputation_counts()
    fa = roundtrip(counts)
    fa["badge"] = fa["badge"].astype(str)
    fa = fa.set_index("cluster_id")
    assert list(fa.index) == ids, f"FA table order {list(fa.index)} != cards {ids}"
    assert all(fa.loc[c, "badge"] == lab[c] for c in ids), "FA table badges differ from the panel's"
    assert (fa.loc[ids, "members"].values == cards["genes"].values).all()
    for c in ids:
        assert fa.loc[c, FA_SEGS].sum() == fa.loc[c, "members"]
        assert fa.loc[c, "imputed"] == fa.loc[c, "known_imputed"] + fa.loc[c, "new_imputed"]
    W6 = lambda s, bold=False: 1.05 * text_w(s, C8_FS_META, bold)      # noqa: E731
    W5 = lambda s: 1.05 * text_w(s, FS5)                                 # noqa: E731

    def rect(x0, x1, y0, y1, fill, line=None):
        shapes.append(dict(type="rect", xref="x", yref="y", x0=x0, x1=x1, y0=y0, y1=y1, fillcolor=fill,
                           line=line or dict(width=0)))

    def square(state, xc, yc):
        h = FA_SQ / 2.0
        if state == "pass":
            rect(xc - h, xc + h, yc - h, yc + h, FA_SQ_ON, dict(color=FA_SQ_ON, width=0.6))
        elif state == "fail":
            rect(xc - h, xc + h, yc - h, yc + h, "white", dict(color=COL_SEC, width=0.6))
        else:
            assert state == "na", state
            rect(xc - h, xc + h, yc - h, yc + h, "white", dict(color=COL_MUTED, width=0.6, dash="dot"))
            shapes.append(dict(type="line", xref="x", yref="y", x0=xc - h, y0=yc + h, x1=xc + h, y1=yc - h,
                               line=dict(color=COL_MUTED, width=0.6)))

    def seg_swatch(key, x0, yc):
        y0, y1 = yc - 3.0, yc + 3.0
        if key == "new_imputed":        # dark half + the three link colors (as the Named swatch)
            rect(x0, x0 + 3.0, y0, y1, FA_SEG_COL[key])
            for j, (c, _) in enumerate(DFH):
                rect(x0 + 3.0 + j, x0 + 4.0 + j, y0, y1, hexc[c])
            rect(x0, x0 + 6.0, y0, y1, "rgba(0,0,0,0)", dict(color="#9a9a9a", width=0.4))
        else:
            rect(x0, x0 + 6.0, y0, y1, FA_SEG_COL[key], dict(color="#9a9a9a", width=0.4))

    # ---- squares column (right edge) and bar column (after the longest name line)
    sq_x = [C8_RIGHT - FA_SQ / 2.0 - (len(FA_TESTS) - 1 - j) * FA_SQ_PITCH for j in range(len(FA_TESTS))]
    tx = C8_CARD_X0 + C8_TXT_DX
    names = {}
    for r in cards.itertuples():
        head = FA_TITLE.get(r.cluster_id, r.compartment[0].upper() + r.compartment[1:])
        gene = f" · {r.gene}" if r.gene else ""
        names[r.cluster_id] = (f"<b>{head}</b>{gene}", head,
                               1.05 * (text_w(head, C8_FS_NAME, True) + text_w(gene, C8_FS_NAME)))
    bar_x0 = tx + max(v[2] for v in names.values()) + 4.0
    bar_x1 = sq_x[0] - FA_SQ / 2.0 - FA_BAR_GAP
    bar_w = bar_x1 - bar_x0
    assert bar_w >= 45.0, f"bar only {bar_w:.1f} px"

    # ---- key, row 1: imputed segments | square states (5 pt, right-aligned)
    k1, k2 = FA_KEY_Y
    cx = C8_CARD_X0
    for key in ("known_imputed", "new_imputed"):
        seg_swatch(key, cx, k1)
        text(ann, FA_SEG_LABEL[key], cx + 8.0, k1, size=C8_FS_META, color=COL_TEXT, xa="left")
        cx += 8.0 + W6(FA_SEG_LABEL[key]) + 6.0
    row1_end = cx - 6.0
    states = [("pass", "q < 0.05"), ("fail", "n.s."), ("na", "n/a")]
    sw_ = sum(FA_SQ + 2.0 + W5(s) for _, s in states) + 3.0 * (len(states) - 1)
    sx = C8_RIGHT - sw_
    assert row1_end + 5.0 <= sx, f"key row 1 collides ({row1_end:.1f} > {sx - 5:.1f})"
    for st_, s in states:
        square(st_, sx + FA_SQ / 2.0, k1)
        text(ann, s, sx + FA_SQ + 2.0, k1, size=FS5, color=COL_TEXT, xa="left")
        sx += FA_SQ + 2.0 + W5(s) + 3.0
    # ---- key, row 2: not-imputed segments | square column header (5 pt, over the squares)
    cx = C8_CARD_X0
    for key in ("known_not_imputed", "other_call", "no_call_segment"):
        seg_swatch(key, cx, k2)
        text(ann, FA_SEG_LABEL[key], cx + 8.0, k2, size=C8_FS_META, color=COL_TEXT, xa="left")
        cx += 8.0 + W6(FA_SEG_LABEL[key]) + 6.0
    row2_end = cx - 6.0
    hdr = [lb for _, lb in FA_TESTS]
    # GO, FA centred on their squares; LOPIT (wider than the pitch) right-aligned left of GO
    text(ann, hdr[2], sq_x[2], k2, size=FS5, color=COL_TEXT)
    text(ann, hdr[1], sq_x[1], k2, size=FS5, color=COL_TEXT)
    l_right = min(sq_x[0] + W5(hdr[0]) / 2.0, sq_x[1] - W5(hdr[1]) / 2.0 - 1.5)
    text(ann, hdr[0], l_right, k2, size=FS5, color=COL_TEXT, xa="right")
    assert l_right <= sq_x[1] - W5(hdr[1]) / 2.0 - 1.0 and l_right - W5(hdr[0]) <= sq_x[0], "LOPIT header"
    assert sq_x[2] - W5(hdr[2]) / 2.0 >= sq_x[1] + W5(hdr[1]) / 2.0 + 1.0, "GO / FA headers collide"
    assert sq_x[2] + W5(hdr[2]) / 2.0 <= W - 0.5, "FA header off the panel"
    assert row2_end + 5.0 <= l_right - W5(hdr[0]), f"key row 2 collides ({row2_end:.1f})"
    assert k2 + FS6 / 2.0 <= FA_KEY_H, "key taller than its band"

    # ---- cards: two lines each, equal top/bottom padding
    ext2 = C8_ASC_N + FA_PITCH1 + C8_DESC_M
    assert FA_PITCH1 - C8_DESC_N - C8_ASC_M > 0.5, "lines collide"
    pad = (C8_H - FA_KEY_H - C8_GAP * (len(ids) - 1) - len(ids) * ext2) / (2 * len(ids))
    assert pad >= 0.6, f"card padding {pad:.3f} px"
    y = FA_KEY_H
    geo, rows = [], []
    for r in cards.itertuples():
        cid = r.cluster_id
        f = fa.loc[cid]
        hgt = ext2 + 2 * pad
        yb1 = y + pad + C8_ASC_N
        yb2 = yb1 + FA_PITCH1
        if cid in dfh_num:
            col = hexc[cid]
            rgb = tuple(int(col[i:i + 2], 16) for i in (1, 3, 5))
            fill = f"rgba({rgb[0]},{rgb[1]},{rgb[2]},0.15)"
        else:
            col, fill = FA_SEG_COL["new_imputed"], CARD_FILL
        rect(C8_CARD_X0, W - 0.5, y, y + hgt, fill)
        byc = (yb1 - C8_ASC_N + yb2 + C8_DESC_M) / 2.0
        any_badge(cid, C8_CARD_X0 + 6.5, byc)
        assert byc - rad_of(cid) >= y + 0.3 and byc + rad_of(cid) <= y + hgt - 0.3, (cid, byc)
        markup, head, w1 = names[cid]
        stext(markup, tx, yb1, C8_FS_NAME, COL_TEXT, "left")
        assert tx + w1 <= bar_x0 - 4.0 + 1e-9
        # bar
        ym = yb1 - C8_ASC_N / 2.0
        y0b, y1b = ym - C8_BAR_H / 2, ym + C8_BAR_H / 2
        bx = bar_x0
        for key in FA_SEGS:
            w_ = bar_w * int(f[key]) / int(f["members"])
            rect(bx, bx + w_, y0b, y1b, col if key == "new_imputed" else FA_SEG_COL[key])
            bx += w_
        rect(bar_x0, bar_x1, y0b, y1b, "rgba(0,0,0,0)", dict(color="#9a9a9a", width=0.4))
        # test squares
        for (key, _), xc in zip(FA_TESTS, sq_x):
            square(f[f"{key}_flag"], xc, ym)
        assert ym - FA_SQ / 2.0 >= y + 0.3
        # line 2: id | numbers
        stext(cid, tx, yb2, C8_FS_META, COL_SEC, "left")
        imp, n, new, hyp = int(f["imputed"]), int(f["members"]), int(f["new_imputed"]), int(f["new_hypothetical"])
        a_, b_, c_, d_ = f"{imp}/{n}", " imputed · ", f"{new} new", f" ({hyp} hypothetical)"
        stext(f"<b>{a_}</b>{b_}<b>{c_}</b>{d_}", C8_RIGHT, yb2, C8_FS_META, COL_TEXT, "right")
        wn = W6(a_, True) + W6(b_) + W6(c_, True) + W6(d_)
        assert tx + W6(cid) + 4.0 <= C8_RIGHT - wn, f"{cid}: id runs into the numbers"
        assert yb1 - C8_ASC_N >= y + 0.3 and yb2 + C8_DESC_M <= y + hgt - 0.3, (cid, pad)
        geo.append(dict(cluster_id=cid, card_y0=round(y, 2), card_h=round(hgt, 2), pad=round(pad, 2),
                        numbers_x0=round(C8_RIGHT - wn, 1)))
        rows.append(dict(badge=lab[cid], badge_style="filled link color" if cid in dfh_num else "open",
                         cluster_id=cid, gene=r.gene, title=head, term_id=f["term_id"], term_name=f["term_name"],
                         peak_h=r.peak_h, members=n, imputed=imp, imputed_frac=imp / n,
                         known_imputed=int(f["known_imputed"]), new_imputed=new, new_hypothetical=hyp,
                         known_not_imputed=int(f["known_not_imputed"]), other_call=int(f["other_call"]),
                         no_call_segment=int(f["no_call_segment"]), hl_flag=f["hl_flag"], hl_q=f["hl_q"],
                         go_flag=f["go_flag"], go_q=f["go_q"], fa_flag=f["fa_flag"], fa_q=f["fa_q"],
                         new_segment_color=col, numbers_text=f"{a_}{b_}{c_}{d_}"))
        y += hgt + C8_GAP
    assert abs(y - C8_GAP - C8_H) < 1e-6, y
    for sh in shapes:
        sh["layer"] = "below"

    fig = go.Figure()
    fig.update_layout(
        width=W, height=C8_H, margin=dict(l=0, r=0, t=0, b=0), plot_bgcolor="white", paper_bgcolor="white",
        xaxis=dict(range=[0, W], visible=False, fixedrange=True),
        yaxis=dict(range=[C8_H, 0], visible=False, fixedrange=True),
        shapes=shapes, annotations=ann, showlegend=False, font=dict(family=FONT),
        meta=dict(peak_wheel_fa_provisional=dict(provisional=True, cards=ids, badges=lab, link_colors=hexc,
                                                 source=FA_CSV, segments=FA_SEGS, segment_colors=FA_SEG_COL,
                                                 tests=[k for k, _ in FA_TESTS], bin_h=BIN_H, px_per_gene=k_px,
                                                 wheel_scale=C8_S, centre=list(centre), bar_w=bar_w,
                                                 badge_xy={c: list(v) for c, v in badge_xy.items()})),
    )
    fig.add_traces(texts)
    export_plotly(fig, FA_BASE)
    out = pd.DataFrame(rows)
    print(out.drop(columns=["term_name", "new_segment_color"]).to_string(index=False))
    print(pd.DataFrame(geo).to_string(index=False))
    print(f"-> {FA_BASE} {W:.0f}x{C8_H} px; key {FA_KEY_H} px, pad {pad:.2f} px, bar {bar_x0:.1f}-{bar_x1:.1f} "
          f"({bar_w:.1f} px), squares at x {', '.join(f'{v:.1f}' for v in sq_x)}")
    return dict(cards=out, counts=counts, fig=fig)
