"""Fig 1A (cell-cycle phase scores, polar) and the UMAP elements of Fig 1F (see src/tgrn_paper/NOTICE).

Code from the figure scripts of the paper: fig1/scripts/build_panels_af.py (panels A and F),
fig2/scripts/phase_scores.py (band_alpha, peaks and the phase colors) and fig1/scripts/fig1_layout.py
(the size of panel A). The calculations, the drawing code and the asserts are unchanged. Changes:

- The paths point to data/. The phase scores come from data/scrna/phase_scores/ (the cache of the
  original build). The UMAP coordinates come from data/scrna/umap/fig1f/ (the cache of
  fig1/scripts/fig1_umap_data.py), read with legacy_csv as pandas 3.0 read them.
- Only the embeddings "stored" and "own" of panel F are kept, the two of the figure export of
  2026-12-18. The "shared" embedding is removed.
- No export here: run.py writes the files. Panel A returns its tables, panel F its cells.

A   wild-type (RH) sctype phase scores fitted along the 0-6 h cell-cycle clock (periodic NDBSpline),
    one ring per phase G1a (inside) .. C (outside), white -> phase colour by score (clipped at 0, one
    global maximum); the dark tick on each ring marks that phase's peak. Clockwise from 0 h at the top.
F   -IAA wild type (RH) and +IAA AP2XII-8 knock-down, coloured by cell-cycle phase:
      own     each dataset's own UMAP from its own stored PCA (OWN_SETTING)
      stored  the X_2Dumap stored in each h5ad (the embedding the previous Figure 1f was drawn from)
    Each embedding is rotated / reflected (orthogonal Procrustes on the phase centroids) to the
    previous figure's orientation; UMAP axes carry no meaning, so this changes nothing but the view.

Rasterisation: the 1F scatter points and the 1A ring fills are drawn here (matplotlib / numpy) into one
RGBA image at RASTER_DPI (768 dpi at print size) and placed as a Plotly layout image; everything else
(text, circles, spokes, ticks) is a Plotly vector shape/annotation. 1F PNGs are written at 600 dpi.
"""
from __future__ import annotations

import base64
import io
import math
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image
from scipy.spatial import cKDTree

from legacy_csv import read_csv
from tgrn_paper.figures.pxcanvas import COL_MUTED, FS, Canvas, text_w

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DATA = ROOT / "data"
CACHE_C = DATA / "scrna" / "phase_scores" / "panelC_nodupsPureCCA_v3.npz"
UMAP_DIR = DATA / "scrna" / "umap" / "fig1f"

# ---------------------------------------------------------------- phase_scores.py
CC_PHASES = ("G1a", "G1b", "S", "M", "C")
CC_COLORS = {
    "G1a": "#4a3aa7",   # violet
    "G1b": "#2a78d6",   # blue
    "S":   "#1baf7a",   # aqua
    "M":   "#eda100",   # yellow
    "C":   "#e34948",   # red
}


def band_alpha(Y, vmax=None):
    """Clip at 0 and divide by one shared maximum -> per-phase opacity in [0, 1].

    This is `clip_negative=True, normalize="global"` from the notebook's polar
    renderer.  Pass `vmax` to share the scale across several samples.
    """
    Y = np.clip(np.asarray(Y, float), 0.0, None)
    if vmax is None:
        vmax = float(Y.max())
    assert vmax > 0, "all phase scores are <= 0"
    return np.clip(Y / vmax, 0.0, 1.0), float(vmax)


def peaks(grid, A):
    """`{phase: (t_peak, alpha_peak)}` -- where each band is at its brightest."""
    return {p: (float(grid[A[:, i].argmax()]), float(A[:, i].max()))
            for i, p in enumerate(CC_PHASES)}


# ---------------------------------------------------------------- build_panels_af.py
PHASES = list(CC_PHASES)
PHASE_COL = dict(CC_COLORS)
COL_GRID = "#9a9a9a"
RASTER_PX = 8                                  # raster px per layout px = 768 dpi
RASTER_DPI = 96 * RASTER_PX
F_PNG_SCALE = 600 / 96                         # 1F element PNGs: 600 dpi
BOX_A = (186, 178)                             # w, h of panel A (fig1_layout.BOXES["A"])


def _data_uri(png):
    return "data:image/png;base64," + base64.b64encode(png).decode("ascii")


# ---------------------------------------------------------------------------
# A: polar phase-score rings
# ---------------------------------------------------------------------------
A_CX, A_CY, A_R = 93.0, 97.0, 68.0             # centre and outer (solid) circle, px
A_R0, A_R1, A_GAP = 0.25, 0.92, 0.025          # band span and gap, fraction of A_R
A_SS = 3 * RASTER_PX                           # supersampled raster px per layout px
TICK_DARK = 0.4                                # peak tick colour = phase colour x 0.4


def _band_radii():
    n = len(PHASES)
    bw = (A_R1 - A_R0 - (n - 1) * A_GAP) / n
    return [(A_R * (A_R0 + i * (bw + A_GAP)), A_R * (A_R0 + i * (bw + A_GAP) + bw))
            for i in range(n)]


def _polar_xy(hour, r):
    a = 2 * math.pi * hour / 6.0               # clockwise from the top
    return A_CX + r * math.sin(a), A_CY - r * math.cos(a)


def _rings_png(t, A, radii):
    """RGBA image of the five rings (white -> phase colour by score), transparent
    elsewhere; covers the square [A_CX +- r_out, A_CY +- r_out] in layout px."""
    r_out = radii[-1][1]
    n = int(math.ceil(2 * r_out * A_SS))
    g = (np.arange(n) + 0.5) / A_SS - r_out
    X, Y = np.meshgrid(g, g)                   # layout px offsets, y down
    R = np.hypot(X, Y)
    hour = (np.degrees(np.arctan2(X, -Y)) % 360.0) / 60.0
    X, Y, R, hour = (v.astype(np.float32) for v in (X, Y, R, hour))
    img = np.zeros((n, n, 4), np.float32)
    for i, (r0, r1) in enumerate(radii):
        m = (R >= r0) & (R < r1)
        a = np.interp(hour[m], t, A[:, i])
        col = np.array([int(PHASE_COL[PHASES[i]][k:k + 2], 16) for k in (1, 3, 5)], float)
        img[m, :3] = 255.0 * (1 - a[:, None]) + col * a[:, None]
        img[m, 3] = 255.0
    # 3x3 box filter for antialiased ring edges, down to RASTER_PX per px (premultiplied)
    pm = img.copy()
    pm[..., :3] *= pm[..., 3:4] / 255.0
    k = 3
    n3 = n // k
    pm = pm[:n3 * k, :n3 * k].reshape(n3, k, n3, k, 4).mean(axis=(1, 3))
    alpha = pm[..., 3:4]
    rgb = np.where(alpha > 0, pm[..., :3] * 255.0 / np.maximum(alpha, 1e-9), 255.0)
    out = np.concatenate([rgb, alpha], axis=2).clip(0, 255).astype(np.uint8)
    buf = io.BytesIO()
    Image.fromarray(out, "RGBA").save(buf, "PNG", optimize=True)
    return buf.getvalue(), r_out


LABEL_MAX_FILL = 0.2                           # band opacity a phase label may sit on
                                               # (near 2 h every band is at most this pale)


def _box_fill(b, t, A, radii):
    """Highest band opacity under the label box (sampled on a grid)."""
    worst = 0.0
    for x_ in np.linspace(b[0] - 0.5, b[2] + 0.5, 9):
        for y_ in np.linspace(b[1] - 0.5, b[3] + 0.5, 5):
            dx, dy = x_ - A_CX, y_ - A_CY
            r = math.hypot(dx, dy)
            hr = (math.degrees(math.atan2(dx, -dy)) % 360.0) / 60.0
            for i, (r0, r1) in enumerate(radii):
                if r0 - 0.5 <= r < r1 + 0.5:
                    worst = max(worst, float(np.interp(hr, t, A[:, i])))
    return worst


def phase_scores():
    """The stored RH phase scores: grid t (h), scores Y (361 x 5), alpha A, shared maximum, peaks, RH cells."""
    d = np.load(CACHE_C)
    t, Yp = d["phase_t"], d["ref_phase_Y"]
    A, vmax = band_alpha(Yp)
    pk = peaks(t, A)
    return t, Yp, A, vmax, pk, int(d["ref_n"])


def tick_hex(color):
    rgb = tuple(int(int(color[k:k + 2], 16) * TICK_DARK) for k in (1, 3, 5))
    return "#%02x%02x%02x" % rgb


def panel_a():
    """(figure, tables). The tables are the plotted scores (long) and one row per phase, as in
    fig1/scripts/export_fig1a_phase_table.py."""
    w, h = BOX_A
    cv = Canvas(w, h)
    t, Yp, A, vmax, pk, n_ref = phase_scores()
    radii = _band_radii()

    png, r_out = _rings_png(t, A, radii)
    cv.fig.add_layout_image(dict(
        source=_data_uri(png),
        xref="x", yref="y", x=A_CX - r_out, y=A_CY - r_out, sizex=2 * r_out, sizey=2 * r_out,
        xanchor="left", yanchor="top", sizing="stretch", layer="below"))

    # dotted guide circles in the gaps, solid clock face, dashed hour spokes
    def circle(r, dash, lw, color):
        cv.fig.add_shape(type="circle", x0=A_CX - r, y0=A_CY - r, x1=A_CX + r, y1=A_CY + r,
                         layer="above", line=dict(color=color, width=lw, dash=dash))
    guides = [radii[0][0] - A_GAP * A_R / 2] + [(radii[i][1] + radii[i + 1][0]) / 2
                                                for i in range(len(radii) - 1)]
    guides.append(radii[-1][1] + A_GAP * A_R / 2)
    for r in guides:
        circle(r, "dot", 0.5, "#b0b0b0")
    circle(A_R, "solid", 0.7, "#555555")
    for hr in range(6):
        x0_, y0_ = _polar_xy(hr, guides[1])        # clear of the phase-name row
        x1_, y1_ = _polar_xy(hr, A_R)
        cv.line(x0_, y0_, x1_, y1_, COL_GRID, lw=0.5, dash="dash")
    # peak ticks: a radial stroke across each band at the score maximum
    for i, p in enumerate(PHASES):
        hp = pk[p][0]
        r0, r1 = radii[i]
        rgb = tuple(int(int(PHASE_COL[p][k:k + 2], 16) * TICK_DARK) for k in (1, 3, 5))
        xa, ya = _polar_xy(hp, r0)
        xb, yb = _polar_xy(hp, r1)
        cv.line(xa, ya, xb, yb, "rgb(%d,%d,%d)" % rgb, lw=1.1)
    # hour labels outside the clock face
    for hr in range(6):
        lx, ly = _polar_xy(hr, A_R + 7.5)
        anc = "center" if hr in (0, 3) else ("left" if hr < 3 else "right")
        if hr in (1, 2, 4, 5):
            lx += -1.5 if anc == "right" else 1.5
        cv.text(lx, ly, f"{hr} h", anchor=anc)
    # phase names, staggered as in the previous figure: each at its own ring's radius
    # along the 2 h spoke, at the angle nearest 2 h where the label covers only pale fill
    # (opacity <= LABEL_MAX_FILL on every band it touches) and no other label.  A
    # horizontal 8 px label is wider than the 9.5 px ring pitch, so G1b steps a little
    # off the spoke and G1a sits just inside its ring, in the empty centre.
    boxes = []
    labels = {}
    for i in reversed(range(len(PHASES))):     # outer rings first
        p = PHASES[i]
        rc = (radii[i][0] + radii[i][1]) / 2
        hw, hh = (text_w(p) + 1.0) / 2, FS / 2
        spot = None
        # the innermost name may also step into the empty centre, against its ring
        rs = [rc] + (list(np.arange(rc - 1, 4, -0.5)) if i == 0 else [])
        cands = [(r_, h_) for r_ in rs
                 for h_ in sorted(np.arange(1.5, 2.51, 0.01), key=lambda v: abs(v - 2.0))]
        for r_, hr in cands:
            lx, ly = _polar_xy(hr, r_)
            b = (lx - hw, ly - hh, lx + hw, ly + hh)
            if any(b[0] < o[2] + 1 and b[2] > o[0] - 1 and b[1] < o[3] + 1 and b[3] > o[1] - 1
                   for o in boxes):
                continue
            if _box_fill(b, t, A, radii) > LABEL_MAX_FILL:
                continue
            spot = (lx, ly, b, hr)
            break
        assert spot, f"no clear label position for {p}"
        boxes.append(spot[2])
        cv.text(spot[0], spot[1], p, anchor="center")
        labels[p] = (spot[0], spot[1], float(spot[3]), _box_fill(spot[2], t, A, radii))
    cv.text(A_CX + 8, 6, "cell division cycle", anchor="center", size=9)
    cv.check_overlaps("A")

    # the plotted values (as fig1/scripts/export_fig1a_phase_table.py wrote them)
    long = pd.DataFrame({
        "hour": np.tile(t, len(PHASES)),
        "phase": np.repeat(PHASES, len(t)),
        "score": np.clip(Yp, 0.0, None).T.reshape(-1),      # fitted RH score after clipping at 0
        "alpha": A.T.reshape(-1),                           # score / shared_max, as used for shading
    })
    summ = pd.DataFrame({
        "phase": PHASES,
        "ring": range(1, len(PHASES) + 1),
        "radius_inner_px": [r[0] for r in radii],
        "radius_outer_px": [r[1] for r in radii],
        "peak_hour": [pk[p][0] for p in PHASES],
        "color_hex": [PHASE_COL[p] for p in PHASES],
        "tick_color_hex": [tick_hex(PHASE_COL[p]) for p in PHASES],
        "peak_score": [float(np.clip(Yp[:, i], 0, None).max()) for i in range(len(PHASES))],
        "peak_alpha": [pk[p][1] for p in PHASES],
        "shared_max": vmax,
        "n_rh_cells": n_ref,
        "label_x": [labels[p][0] for p in PHASES],
        "label_y": [labels[p][1] for p in PHASES],
        "label_hour": [labels[p][2] for p in PHASES],
        "label_max_fill": [labels[p][3] for p in PHASES],
    })
    return cv.finish(), long, summ


# ---------------------------------------------------------------------------
# F: UMAP elements
# ---------------------------------------------------------------------------
F_W, F_H = 104, 112                            # px (1.08 x 1.17 in)
F_TOP = 12                                     # caption strip
F_PAD = 3
OWN_SETTING = "pcall_nn15_md0.5"               # scanpy defaults on all 30 stored PCs
CAPTION = {"wt": ("\u2212IAA", "wild type"), "kd": ("+IAA", "AP2XII-8 KD")}
K_NEAR = 40                                    # robust "distance to a phase"
POINT = {"wt": (1.7, 0.75), "kd": (2.0, 0.8)}  # marker px, opacity (KD has 2.3x fewer cells)
SAMPLES = {"wt": "RH_221220.WT", "kd": "AP2XII-8_RH.KD.2h"}
KINDS = ("own", "stored")


@lru_cache(maxsize=None)
def own_embeddings(key):
    """The cache of fig1_umap_data.own_embeddings (index: barcodes), floats as pandas 3.0 read them."""
    d = read_csv(UMAP_DIR / f"fig1F_own_{key}.csv.gz")
    return d.set_index(d.columns[0]).rename_axis(None)


def _embedding(key, kind):
    o = own_embeddings(key)
    col = "stored" if kind == "stored" else OWN_SETTING
    return o["cc_phase"], o[[f"{col}_x", f"{col}_y"]].to_numpy(float)


def _centroids(phase, xy):
    c = xy.mean(axis=0)
    return np.array([np.median(xy[(phase == p).to_numpy()], axis=0) - c for p in PHASES]), c


def _target():
    """Phase-centroid directions of the previous Figure 1f (WT): the stored X_2Dumap,
    mirrored in x, reproduces that view, so it is the reference orientation."""
    phase, xy = _embedding("wt", "stored")
    xy = xy * np.array([-1.0, 1.0])
    P, _ = _centroids(phase, xy)
    return P / np.linalg.norm(P, axis=1, keepdims=True)


def _orient(phase, xy, target):
    """Orthogonal Procrustes (rotation or reflection) of the phase centroids onto the
    reference directions; returns the transformed points (centred)."""
    P, c = _centroids(phase, xy)
    P = P / np.linalg.norm(P, axis=1, keepdims=True)
    u, _, vt = np.linalg.svd(P.T @ target)
    Rm = u @ vt
    return (xy - c) @ Rm


def _points_png(X, Y, colors, size, alpha):
    """The cells as one transparent RGBA image covering the whole element
    (F_W x F_H layout px) at RASTER_PX px per layout px; marker diameter `size` px."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(F_W / 96, F_H / 96), dpi=RASTER_DPI)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, F_W)
    ax.set_ylim(F_H, 0)
    ax.axis("off")
    ax.scatter(X, Y, s=(size * 0.75) ** 2, c=colors, alpha=alpha, linewidths=0)
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=RASTER_DPI, transparent=True)
    plt.close(fig)
    return buf.getvalue()


def panel_f(key, kind, frame=None):
    """(figure, cells, half). cells: one row per cell in the drawing order, with the oriented
    coordinates and the position in layout px. half: the half width of the data box (data units)."""
    phase, xy = _embedding(key, kind)
    xy = _orient(phase, xy, _target())
    # px mapping: square data box below the caption strip, shared scale if given
    half = frame if frame is not None else np.abs(xy).max()
    box = min(F_W, F_H - F_TOP) - 2 * F_PAD
    cxp, cyp = F_W / 2, F_TOP + (F_H - F_TOP) / 2
    sc = box / (2 * half)
    X, Y = cxp + xy[:, 0] * sc, cyp - xy[:, 1] * sc
    cv = Canvas(F_W, F_H)
    rng = np.random.default_rng(0)
    o = rng.permutation(len(X))                # unbiased overplotting
    size, alpha = POINT[key]
    ph_arr = phase.to_numpy()[o]
    png = _points_png(X[o], Y[o], [PHASE_COL[p] for p in ph_arr], size, alpha)
    cv.fig.add_layout_image(dict(
        source=_data_uri(png), xref="x", yref="y", x=0, y=0, sizex=F_W, sizey=F_H,
        xanchor="left", yanchor="top", sizing="stretch", layer="below"))
    # phase names: the free spot (no cells, no other label, inside the data box) that
    # is nearest to the bulk of that phase's cells and not nearer to another phase's
    trees = {p: cKDTree(np.c_[X, Y][(phase == p).to_numpy()]) for p in PHASES}
    gx, gy = np.meshgrid(np.arange(4, F_W - 4, 0.5), np.arange(F_TOP + 5, F_H - 4, 0.5))
    gx, gy = gx.ravel(), gy.ravel()
    placed = []
    for p in PHASES:
        hw, hh = (text_w(p, bold=True) + 2) / 2, FS / 2 + 0.5
        ok = (gx - hw > 1) & (gx + hw < F_W - 1)
        for a, c, b_ in placed:
            ok &= ~((np.abs(gx - a) < hw + b_ + 1) & (np.abs(gy - c) < 2 * hh))
        cx_, cy_ = gx[ok], gy[ok]
        cand = np.c_[cx_, cy_]
        # cells under the label box (Chebyshev ball in box-scaled coordinates)
        boxed = cKDTree(np.c_[X / hw, Y / hh])
        hits = boxed.query_ball_point(np.c_[cx_ / hw, cy_ / hh], r=1.0, p=np.inf,
                                      return_length=True)
        free = hits == 0
        # distance to the K-th nearest cell: stray cells cannot attract a label
        d_own = trees[p].query(cand, k=[K_NEAR])[0][:, 0]
        d_oth = np.min([trees[q].query(cand, k=[K_NEAR])[0][:, 0]
                        for q in PHASES if q != p], axis=0)
        score = d_own + 3 * np.maximum(0, d_own - d_oth) + 1e3 * ~free
        i = int(np.argmin(score))
        lx, ly = cand[i]
        placed.append((lx, ly, hw))
        cv.text(lx, ly, p, anchor="center", bold=True, color=PHASE_COL[p])
    tag, name = CAPTION[key]
    cv.text(2, 6, tag, bold=True)
    cv.text(F_W - 2, 6, name, anchor="right", color=COL_MUTED)
    cv.check_overlaps(f"F {key} {kind}")
    cells = pd.DataFrame(dict(
        draw_order=np.arange(1, len(o) + 1), cell=phase.index.to_numpy()[o], cc_phase=ph_arr,
        x=xy[o, 0], y=xy[o, 1], x_px=X[o], y_px=Y[o]))
    return cv.finish(), cells, half


def panels_f():
    """The four elements, {(key, kind): (figure, cells, half)}. One scale per pair (kind), so -IAA and +IAA
    are drawn at the same zoom."""
    out = {}
    for kind in KINDS:
        halves = [panel_f(k, kind)[2] for k in ("wt", "kd")]
        for key in ("wt", "kd"):
            out[(key, kind)] = panel_f(key, kind, frame=max(halves))
    return out
