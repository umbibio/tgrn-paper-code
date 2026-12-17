"""Fig 1G (DE genes per factor, direct and indirect) and Fig 1H (direction of the direct targets).

Code from the figure scripts of the paper: fig1/scripts/fig1_data.py (the counts),
fig1/scripts/build_panels.py (panels G and H) and fig1/scripts/fig1_layout.py (the grid). See
src/tgrn_paper/NOTICE. Only the bulk count set is kept, because the panels draw only that set.

Definitions:
    DE         p_adj < 0.05, |Qbar| > 1, detection fraction > 0.05 (tgrn_paper.de_criteria)
    repressed  Qbar > 0 (up in KD)       activated  Qbar < 0 (down in KD)
    direct     DE and bound by the factor in CUT&RUN (peak on the TSS +-1 kb, q < 0.075)
    indirect   DE and not bound
The test is the pooled bulk test (KD against WT, all cells).
"""
from __future__ import annotations

import math
import random
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go

from tgrn_paper import de_criteria as DEC
from tgrn_paper.figures.palette import ACT, ACT_TINT, REP, REP_TINT
from tgrn_paper.figures.pxcanvas import COL_MUTED, COL_TEXT, FS, Canvas, text_w

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DATA = ROOT / "data"
DE_DIR = DATA / "de" / "pooled20"
DE_VER = "nodupsPureCCA"
CNR = DATA / "cnr" / "network_CnR_2026-08-11_nodups_q0.075_fe1.0.csv.gz"
FACTORS_CSV = DATA / "common" / "factors.csv"
ROWS_TSV = HERE / "decisions" / "fig1_rows.tsv"

P_ADJ_MAX = DEC.FDR_MAX

# ---------------------------------------------------------------- grid of the Fig 1 artwork (px)
# 1 px = 1/96 in. Panels B to G share one 21-row factor grid.
ROW_Y0 = 46                    # first factor row, relative to the panel top
ROW_H = 12
N_ROWS = 21
ROWS_END = ROW_Y0 + N_ROWS * ROW_H          # 298
TOP_H = 178
MID_H = 362
BOX_G = (150, MID_H)           # w, h of panel G
BOX_H = (198, TOP_H)           # w, h of panel H

# family colors of the factor names
FAMILY_COL = {"AP2": "#3a9a78", "EpiF": "#6a63a8", "Myb": "#d39a5c", "other": "#c2338a"}

MIN_BOUND = 25                 # dagger, and no point in 1H, below this many CUT&RUN targets
COL_GRID = "#d9d9d9"
COL_DIRECT = "#74c476"         # 1H direct targets
COL_DIRECT_LINE = "#31a354"


def _rows() -> pd.DataFrame:
    r = pd.read_csv(ROWS_TSV, sep="\t")
    assert list(r["row"]) == list(range(1, N_ROWS + 1))
    return r


ROWS = _rows()
ORDER = list(ROWS["factor"])
FAMILY = dict(zip(ROWS["factor"], ROWS["family"]))


def label(f):
    """Short display label (the prefix AP2 is dropped)."""
    return f[3:] if f.startswith("AP2") else f


# ---------------------------------------------------------------- data
def canonical() -> dict[str, str]:
    """Alias in the file names -> factor name, from factors.csv (HP1 -> EPL1, MYBX -> Cdc5, ...)."""
    fac = pd.read_csv(FACTORS_CSV, dtype=str).fillna("")
    out = {}
    for f, aliases in zip(fac["factor"], fac["aliases"]):
        for a in filter(None, aliases.split(";")):
            out[a.strip()] = f
    return out


def de_files(kind):
    canon = canonical()
    out = {}
    for f in sorted(DE_DIR.glob(f"*.{DE_VER}.de_pooled_{kind}.csv.gz")):
        raw = f.name.split("_RH")[0]
        out[canon.get(raw, raw)] = f
    assert set(out) == set(ORDER), set(ORDER) ^ set(out)
    return out


def significant(d, p_adj_max=P_ADJ_MAX):
    return d[DEC.de_mask(d, fdr_max=p_adj_max)]


def bound_sets():
    c = pd.read_csv(CNR, usecols=["factor_name", "gene_id"])
    return {k: set(v) for k, v in c.groupby("factor_name")["gene_id"]}


def split(up, dn, b):
    return dict(rep_dir=len(up & b), rep_ind=len(up - b),
                act_dir=len(dn & b), act_ind=len(dn - b))


def counts(p_adj_max=P_ADJ_MAX) -> pd.DataFrame:
    """Bulk DE counts per factor, split by direction and CUT&RUN binding. Rows in ORDER."""
    bound = bound_sets()
    rows = []
    for fac, f in de_files("bulk").items():
        s = significant(pd.read_csv(f, comment="#", usecols=[
            "gene_ids", "Qbar", "p_adj", "pct_expr_cnd", "pct_expr_ref"]), p_adj_max)
        b = bound.get(fac, set())
        rows.append(dict(factor=fac, n_bound=len(b),
                         **split(set(s.gene_ids[s.Qbar > 0]), set(s.gene_ids[s.Qbar < 0]), b)))
    r = pd.DataFrame(rows)
    r["direct"] = r.rep_dir + r.act_dir
    r["de"] = r.direct + r.rep_ind + r.act_ind
    r["pct_act_direct"] = np.where(r.direct > 0, 100 * r.act_dir / r.direct.clip(lower=1), np.nan)
    r["pct_act_de"] = np.where(r.de > 0, 100 * (r.act_dir + r.act_ind) / r.de.clip(lower=1), np.nan)
    return r.set_index("factor").loc[ORDER].reset_index()


# ---------------------------------------------------------------- drawing helpers
def row_y(i):
    return ROW_Y0 + (i + 0.5) * ROW_H


def name_of(f, counts=None, dagger=True):
    s = label(f)
    if dagger and counts is not None and counts.loc[f, "n_bound"] < MIN_BOUND:
        s += "†"
    return s


def nice_step(span, n=2):
    raw = span / n
    mag = 10 ** math.floor(math.log10(raw))
    for m in (1, 2, 2.5, 5, 10):
        if m * mag >= raw:
            return m * mag
    return 10 * mag


def factor_names(cv, x_right, counts=None):
    for i, f in enumerate(ORDER):
        cv.text(x_right, row_y(i), name_of(f, counts), anchor="right", bold=True,
                color=FAMILY_COL[FAMILY[f]])


# ---------------------------------------------------------------- 1G
def g_header(cv, title="Transcriptional changes"):
    cv.text(20, 6, title, size=9)


def g_legend(cv, y0):
    cv.text(50, y0, "repressed", anchor="right", color=COL_MUTED)
    cv.text(54, y0, "activated", anchor="left", color=COL_MUTED)
    for k, (dark, tint, lab) in enumerate([(REP, ACT, "direct targets"),
                                           (REP_TINT, ACT_TINT, "indirect targets")]):
        yy = y0 + 13 + 12 * k
        cv.rect(41, yy - 4, 49, yy + 4, dark)
        cv.rect(55, yy - 4, 63, yy + 4, tint)
        cv.text(68, yy, lab)


def draw_rows(cv, c, xc, s, bh=8):
    for i, f in enumerate(ORDER):
        r = c.loc[f]
        y0, y1 = row_y(i) - bh / 2, row_y(i) + bh / 2
        a = xc - r.rep_dir * s
        cv.rect(a, y0, xc, y1, REP)
        cv.rect(a - r.rep_ind * s, y0, a, y1, REP_TINT)
        b = xc + r.act_dir * s
        cv.rect(xc, y0, b, y1, ACT)
        cv.rect(b, y0, b + r.act_ind * s, y1, ACT_TINT)


def panel_g(cnt: pd.DataFrame):
    w, h = BOX_G
    cv = Canvas(w, h)
    c = cnt.set_index("factor")
    X0, X1 = 40, w - 4
    g_header(cv)
    left = (c.rep_dir + c.rep_ind).max()
    right = (c.act_dir + c.act_ind).max()
    step = nice_step(max(left, right), 3)
    lmax, rmax = math.ceil(left / step) * step, math.ceil(right / step) * step
    s = (X1 - X0) / (lmax + rmax)
    xc = X0 + lmax * s
    cv.text((X0 + X1) / 2, 19, "Number of genes", anchor="center", color=COL_MUTED)
    ya = 40
    cv.line(X0, ya, X1, ya, COL_TEXT, lw=0.6)
    ticks = [-k * step for k in range(int(lmax / step), 0, -1)] + \
            [k * step for k in range(0, int(rmax / step) + 1)]
    lab_every = 1 if step * s >= 30 else 2
    for v in ticks:
        xx = xc + v * s
        cv.line(xx, ya - 3, xx, ya, COL_TEXT, lw=0.6)
        if v != 0:
            cv.line(xx, ROW_Y0, xx, ROWS_END, COL_GRID, lw=0.5, dash="dot")
        if round(v / step) % lab_every:
            continue
        lab = f"{abs(v):g}"
        tw = text_w(lab)
        tx_ = min(max(xx, tw / 2 + 1), w - tw / 2 - 1)
        cv.text(tx_, ya - 8, lab, anchor="center")
    draw_rows(cv, c, xc, s)
    cv.line(xc, ROW_Y0 - 2, xc, ROWS_END, "#888888", lw=0.6)
    factor_names(cv, X0 - 3, c)
    g_legend(cv, 318)
    cv.check_overlaps("G bulk")
    return cv.finish(), dict(step=step, lmax=lmax, rmax=rmax)


# ---------------------------------------------------------------- 1H
HX0, HX1, HY0, HY1 = 34, 194, 24, 140          # plot area, px (H slot 198 x 178)
H_YMIN, H_YMAX = 1, 3000                        # fixed log domain (max direct = 1,072)
H_DMAX = 14.0                                   # marker diameter (px) at the largest count
COL_MINOR = "#eeeeee"
H_FILL_ALPHA = 0.65


def hx(p):
    """% activated among direct targets -> px (0 = 100% repressed, 100 = 100% activated)."""
    return HX0 + p / 100.0 * (HX1 - HX0)


def hy(n):
    a, b = math.log10(H_YMIN), math.log10(H_YMAX)
    return HY1 - (math.log10(n) - a) / (b - a) * (HY1 - HY0)


def size_px(n, nmax, dmax=H_DMAX):
    return max(2.5, dmax * math.sqrt(n / nmax))


def _rgba(hex_, a):
    h = hex_.lstrip("#")
    return "rgba(%d,%d,%d,%.2f)" % (int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16), a)


def _seg_cross(p1, p2, p3, p4):
    def ccw(a, b, c):
        return (c[1] - a[1]) * (b[0] - a[0]) - (b[1] - a[1]) * (c[0] - a[0])
    return (ccw(p1, p3, p4) * ccw(p2, p3, p4) < 0) and (ccw(p1, p2, p3) * ccw(p1, p2, p4) < 0)


def _owned(b, me, pts):
    """The label box is nearer to the edge of its own marker than to any other marker, so a short
    (or absent) leader cannot point at a neighbor."""
    def gap(q):
        cx = min(max(q["x"], b[0]), b[2])
        cy = min(max(q["y"], b[1]), b[3])
        return math.hypot(cx - q["x"], cy - q["y"]) - q["r"]
    mine = gap(me)
    return all(mine < gap(q) for q in pts if q is not me)


SHORT_LEADER = 5               # px; a label this close to its marker needs no leader


def _ambiguous(placed, q, pts):
    """A label with no (or an almost invisible) leader that is closer to another marker."""
    return placed[2] <= SHORT_LEADER and not _owned(placed[0], q, pts)


def place_labels(pts, w, tries=300):
    """Best of several greedy orders (crowded points first, then seeded shuffles): the layout with
    every label placed, no ambiguous label where this is possible, and the shortest total leader
    length. The shuffles use random.Random(1), so the layout is the same at each run."""
    rng = random.Random(1)
    best, best_cost = None, None
    for k in range(tries):
        order = None if k == 0 else rng.sample(range(len(pts)), len(pts))
        lay = _place_labels_once(pts, order, w)
        cost = 1e6 * (len(pts) - len(lay)) + sum(
            math.hypot(b[1][0] - q["x"], b[1][1] - q["y"]) if b[2] > 1.0 else 0.0
            for q in pts if q["f"] in lay for b in [lay[q["f"]]]) + 1e3 * sum(
            _ambiguous(lay[q["f"]], q, pts) for q in pts if q["f"] in lay)
        if best_cost is None or cost < best_cost:
            best, best_cost = lay, cost
    for q in pts:
        if q["f"] not in best:
            print(f"  [H] no free label position for {q['lab']}")
        elif _ambiguous(best[q["f"]], q, pts):
            print(f"  [H] label nearer another marker than its own: {q['lab']}")
    return best


def _place_labels_once(pts, order=None, w=198):
    """Label placement: candidates in 8 directions at increasing distance around each point. A
    label must stay in the plot box and not overlap another label or a marker. Its leader must not
    cross another leader or pass over a marker. Crowded points come first.
    Returns {factor: (box, anchor_xy, dist)}."""
    LH = FS + 1.0
    boxes, leaders, out = [], [], {}

    def hits_marker(b, skip=None):
        for q in pts:
            cx = min(max(q["x"], b[0]), b[2])
            cy = min(max(q["y"], b[1]), b[3])
            if (cx - q["x"]) ** 2 + (cy - q["y"]) ** 2 < (q["r"] + 0.6) ** 2:
                return True
        return False

    def seg_hits_marker(a, c, me):
        for q in pts:
            if q is me or math.hypot(q["x"] - me["x"], q["y"] - me["y"]) < q["r"] + me["r"]:
                continue                       # itself, or a marker that overlaps it
            vx, vy = c[0] - a[0], c[1] - a[1]
            L2 = vx * vx + vy * vy or 1.0
            t = max(0.0, min(1.0, ((q["x"] - a[0]) * vx + (q["y"] - a[1]) * vy) / L2))
            if math.hypot(a[0] + t * vx - q["x"], a[1] + t * vy - q["y"]) < q["r"] + 0.5:
                return True
        return False

    def seg_hits_box(a, c, bx):
        """Leader a->c crosses box bx (sampled, the boxes are small)."""
        for t in [i / 24 for i in range(1, 24)]:
            x_, y_ = a[0] + t * (c[0] - a[0]), a[1] + t * (c[1] - a[1])
            if bx[0] - 0.5 < x_ < bx[2] + 0.5 and bx[1] - 0.5 < y_ < bx[3] + 0.5:
                return True
        return False

    def free(b):
        if b[0] < hx(50) + 1.5 and b[2] > hx(50) - 1.5:       # keep off the 50/50 line
            return False
        if any(seg_hits_box(*l, b) for l in leaders):
            return False
        if b[0] < HX0 + 1 or b[2] > w - 1 or b[1] < HY0 + 1 or b[3] > HY1 - 1:
            return False
        if any(b[0] < o[2] and b[2] > o[0] and b[1] < o[3] and b[3] > o[1] for o in boxes):
            return False
        return not hits_marker(b)

    def crowd(p):
        return sum(1 for q in pts if q is not p and math.hypot(q["x"] - p["x"], q["y"] - p["y"]) < 28)

    dirs = [(1, 0), (-1, 0), (0, -1), (0, 1), (1, -1), (-1, -1), (1, 1), (-1, 1)]
    seq = sorted(pts, key=lambda q: (-crowd(q), q["y"])) if order is None else [pts[i] for i in order]
    for p in seq:
        tw = text_w(p["lab"]) + 1.0
        best = None
        # first pass: only positions that are clearly the label of this point
        cands = [(st, d_, v_) for st in (True, False)
                 for d_ in (1.0, 3, 5, 7, 9, 11, 13, 16, 19, 23, 27, 32, 38, 44, 50, 56)
                 for v_ in dirs]
        for strict, dist, (dx, dy) in cands:
            if best:
                break
            ox, oy = p["x"] + dx * (p["r"] + dist), p["y"] + dy * (p["r"] + dist)
            x0 = ox if dx > 0 else (ox - tw if dx < 0 else ox - tw / 2)
            y0 = oy if dy > 0 else (oy - LH if dy < 0 else oy - LH / 2)
            b = (x0, y0, x0 + tw, y0 + LH)
            if not free(b) or (strict and dist <= SHORT_LEADER and not _owned(b, p, pts)):
                continue
            tx_, ty_ = min(max(p["x"], b[0]), b[2]), min(max(p["y"], b[1]), b[3])
            seg = ((p["x"], p["y"]), (tx_, ty_))
            if dist > 1.0 and (any(_seg_cross(*seg, *l) for l in leaders)
                               or seg_hits_marker(*seg, p)
                               or any(seg_hits_box(*seg, o) for o in boxes)):
                continue
            best = (b, (tx_, ty_), dist)
        if best is None:
            continue
        boxes.append(best[0])
        if best[2] > 1.0:
            leaders.append(((p["x"], p["y"]), best[1]))
        out[p["f"]] = best
    return out


def panel_h(cnt: pd.DataFrame):
    """Returns (figure, table of the points and their labels)."""
    w, h = BOX_H
    cv = Canvas(w, h)
    c = cnt.set_index("factor").reindex(ORDER)
    flagged = [f for f in ORDER if c.loc[f, "n_bound"] < MIN_BOUND]
    zero = [f for f in ORDER if f not in flagged and c.loc[f, "direct"] == 0]
    pts_df = c[(c.n_bound >= MIN_BOUND) & (c.direct > 0)]
    nmax = pts_df.direct.max()
    assert nmax < H_YMAX and pts_df.direct.min() >= H_YMIN
    cv.text(20, 6, "Direct targets per factor", size=9)
    # tinted direction halves
    cv.rect(hx(0), HY0, hx(50), HY1, _rgba(REP_TINT, 0.30), layer="below")
    cv.rect(hx(50), HY0, hx(100), HY1, _rgba(ACT_TINT, 0.30), layer="below")
    # log grid and y ticks
    for d in range(0, 4):
        for m in range(1, 10):
            v = m * 10 ** d
            if v < H_YMIN or v > H_YMAX:
                continue
            if m == 1:
                cv.line(HX0, hy(v), HX1, hy(v), COL_GRID, lw=0.5, layer="below")
                cv.line(HX0 - 3, hy(v), HX0, hy(v), COL_TEXT, lw=0.6)
                cv.text(HX0 - 5, hy(v), f"{v:,}", anchor="right")
            else:
                cv.line(HX0, hy(v), HX1, hy(v), COL_MINOR, lw=0.4, layer="below")
    # x ticks: 100% repressed .. 50/50 .. 100% activated
    for p, lab, anc in [(0, "100%", "left"), (25, "75%", "center"), (50, "50/50", "center"),
                        (75, "75%", "center"), (100, "100%", "right")]:
        cv.line(hx(p), HY1, hx(p), HY1 + 3, COL_TEXT, lw=0.6)
        cv.text(hx(p), HY1 + 9, lab, anchor=anc)
    cv.line(hx(50), HY0, hx(50), HY1, "#888888", lw=0.6, dash="dash", layer="below")
    cv.line(HX0, HY1, HX1, HY1, COL_TEXT, lw=0.6, layer="below")
    cv.line(HX0, HY0, HX0, HY1, COL_TEXT, lw=0.6, layer="below")
    cv.text(HX0, HY1 + 20, "← repressed", color=REP)
    cv.text(HX1, HY1 + 20, "activated →", anchor="right", color=ACT)
    cv.text((HX0 + HX1) / 2, HY1 + 20, "direct targets", anchor="center", color=COL_MUTED)
    cv.text(6, (HY0 + HY1) / 2, "Direct targets (log)", anchor="center", angle=-90)
    # size key, right of the title
    kx = w - 2
    for v in (1000, 100):
        lab = f"{v:,}"
        cv.text(kx, 7, lab, anchor="right", color=COL_MUTED)
        d = size_px(v, nmax)
        kx -= text_w(lab) + 3 + d / 2
        cv.fig.add_trace(go.Scatter(x=[kx], y=[7], mode="markers", hoverinfo="skip",
                                    marker=dict(size=d, color="rgba(0,0,0,0)",
                                                line=dict(color="#888888", width=0.6))))
        kx -= d / 2 + 8
    # points (largest first)
    pts = []
    for f, r in pts_df.sort_values("direct", ascending=False).iterrows():
        px, py, d = hx(r.pct_act_direct), hy(r.direct), size_px(r.direct, nmax)
        cv.fig.add_trace(go.Scatter(
            x=[px], y=[py], mode="markers", hoverinfo="text",
            text=[f"{f}: {r.pct_act_direct:.1f}% activated, {int(r.direct)} direct targets"],
            # translucent fill and opaque darker outline: where circles overlap both edges stay
            # visible. Drawn largest first, so small circles are on top.
            marker=dict(size=d, color=_rgba(COL_DIRECT, H_FILL_ALPHA), opacity=1.0,
                        line=dict(color=COL_DIRECT_LINE, width=0.7))))
        pts.append(dict(f=f, x=px, y=py, r=d / 2, lab=label(f)))
    placed = place_labels(pts, w)
    for f, ((x0, y0, x1, y1), (tx_, ty_), dist) in placed.items():
        p = next(q for q in pts if q["f"] == f)
        if dist > 1.0:
            L_ = math.hypot(tx_ - p["x"], ty_ - p["y"]) or 1.0
            cv.line(p["x"] + (tx_ - p["x"]) * p["r"] / L_, p["y"] + (ty_ - p["y"]) * p["r"] / L_,
                    tx_, ty_, "#9e9e9e", lw=0.5)
        cv.text(x0 + 0.5, (y0 + y1) / 2, p["lab"])
    # factors not shown
    note = []
    if flagged:
        # the reason (< 25 CUT&RUN targets) is in the caption. The full phrase does not fit.
        note.append("not shown: " + ", ".join(label(f) for f in flagged))
    if zero:
        note.append("no direct targets: " + ", ".join(label(f) for f in zero))
    for k, t in enumerate(note):
        cv.text(2, HY1 + 31 + 9 * k, t, color=COL_MUTED)
    cv.check_overlaps("H bulk")

    rows = []
    by_f = {q["f"]: q for q in pts}
    for f in ORDER:
        r = c.loc[f]
        q = by_f.get(f)
        row = dict(factor=f, label=label(f), n_bound=int(r.n_bound), direct=int(r.direct),
                   pct_act_direct=r.pct_act_direct,
                   shown="yes" if q else "no",
                   reason="" if q else ("fewer than 25 CUT&RUN targets" if f in flagged
                                        else "no direct targets"))
        if q:
            (x0, y0, x1, y1), _, dist = placed[f]
            row.update(marker_x=q["x"], marker_y=q["y"], marker_size=2 * q["r"],
                       label_x=x0 + 0.5, label_y=(y0 + y1) / 2,
                       leader="yes" if dist > 1.0 else "no")
        rows.append(row)
    return cv.finish(), pd.DataFrame(rows)
