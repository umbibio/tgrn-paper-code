"""Fig 1B: the mRNA profiles of the 21 knockdown factors along the cell cycle (see src/tgrn_paper/NOTICE).

Code from the figure scripts of the paper: fig1/scripts/build_panels.py (panel_b, the family key and
the factor names), fig1/scripts/fig1_data.py (expression) and fig1/scripts/fig1_layout.py (the grid),
with the color scale S1g of scripts/de_palette.py. The calculation and the drawing code are unchanged.
Changes:

- The profiles come from the extract data/profiles/rnaexpr_scaled_v2_factors.csv.gz (the rows of the
  factor genes of rnaexpr_scaled_v2.csv.gz), read with legacy_csv as pandas 3.0 read them. The factor
  genes come from data/common/factors.csv.
- The row order and the families are in decisions/fig1_rows.tsv (the same file as in stage 18c).
- Only the placed scale S1g is drawn. The comparison scales S0, S1 and S2 are not made.
- expression() also returns the values of the file before the scaling, for the TSV file.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go

from legacy_csv import read_csv
from tgrn_paper.figures.pxcanvas import COL_TEXT, Canvas, text_w

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DATA = ROOT / "data"
EXPR = DATA / "profiles" / "rnaexpr_scaled_v2_factors.csv.gz"
FACTORS_CSV = DATA / "common" / "factors.csv"
ROWS_TSV = HERE / "decisions" / "fig1_rows.tsv"

# ---------------------------------------------------------------- grid of the Fig 1 artwork (px)
# 1 px = 1/96 in. Panels B to G share one 21-row factor grid (fig1_layout.py).
ROW_Y0 = 46                    # first factor row, relative to the panel top
ROW_H = 12
N_ROWS = 21
ROWS_END = ROW_Y0 + N_ROWS * ROW_H          # 298
MID_H = 362
BOX_B = (193, MID_H)           # w, h of panel B

# family colours read off the previous Figure 1
FAMILY_COL = {"AP2": "#3a9a78", "EpiF": "#6a63a8", "Myb": "#d39a5c", "other": "#c2338a"}
FAMILY_ORDER = ["AP2", "EpiF", "Myb", "other"]
# Figure 2 phase palette and RH phase boundaries (h)
PHASE_COL = {"G1a": "#4a3aa7", "G1b": "#2a78d6", "S": "#1baf7a", "M": "#eda100", "C": "#e34948"}
PHASES5 = [("G1a", 0.0, 1.6), ("G1b", 1.6, 3.7), ("S", 3.7, 4.9), ("M", 4.9, 5.6), ("C", 5.6, 6.0)]


def _even(stops):
    return [[i / (len(stops) - 1), c] for i, c in enumerate(stops)]


# de_palette.EXPR_SCALES["S1g"]: S1 (lighter RdBu-7 ends, low = red, high = blue) with a light-mid
# neutral grey midpoint instead of white (Fig 1B only)
S1G = _even(["#d6604d", "#f4a582", "#eabfad", "#d9d9d9", "#b7cfdc", "#92c5de", "#4393c3"])


def _rows() -> pd.DataFrame:
    r = pd.read_csv(ROWS_TSV, sep="\t")
    assert list(r["row"]) == list(range(1, N_ROWS + 1))
    return r


ROWS = _rows()
ORDER = list(ROWS["factor"])
FAMILY = dict(zip(ROWS["factor"], ROWS["family"]))


def label(f):
    """Short display label, as in the previous Figure 1 (AP2 prefix dropped)."""
    return f[3:] if f.startswith("AP2") else f


def row_y(i):
    return ROW_Y0 + (i + 0.5) * ROW_H


def factor_names(cv, x_right):
    for i, f in enumerate(ORDER):
        cv.text(x_right, row_y(i), label(f), anchor="right", bold=True,
                color=FAMILY_COL[FAMILY[f]])


def expression():
    """(m, raw): the per-gene min-max scaled mRNA profiles of the 21 factors (rows in ORDER, columns the
    times in h), and the values of the profile file before the scaling."""
    fac = pd.read_csv(FACTORS_CSV).set_index("factor")["gene_id"]
    e = read_csv(EXPR)
    e = e.set_index(e.columns[0]).rename_axis(None)
    raw = e.loc[[fac[f] for f in ORDER]]
    m = raw.sub(raw.min(axis=1), axis=0).div(raw.max(axis=1) - raw.min(axis=1), axis=0)
    m.index = ORDER
    m.columns = m.columns.astype(float)
    return m, raw


def panel_b(m):
    cscale = S1G
    w, h = BOX_B
    cv = Canvas(w, h)
    X0, X1 = 40, w - 2
    tx = lambda t: X0 + t / 6.0 * (X1 - X0)                                # noqa: E731
    cv.text((X0 + X1) / 2, 6, "mRNA", size=9, anchor="center")
    # family key (starts right of the panel-letter box)
    kx = 24
    for fam in FAMILY_ORDER:
        cv.rect(kx, 16, kx + 7, 23, FAMILY_COL[fam])
        cv.text(kx + 9, 19.5, fam)
        kx += 9 + text_w(fam) + 8
    # phase bar
    for name, a, b in PHASES5:
        cv.rect(tx(a), 30, tx(b), 42, PHASE_COL[name], line="white", lw=0.6)
        cv.text((tx(a) + tx(b)) / 2, 36, name, anchor="center", color="white")
    # heatmap
    t = m.columns.values
    dt = t[1] - t[0]
    dx = (X1 - X0) * dt / 6.0
    cv.fig.add_trace(go.Heatmap(
        z=m.values, x0=X0 + dx / 2, dx=dx, y0=row_y(0), dy=ROW_H,
        zmin=0, zmax=1, colorscale=cscale, showscale=False, zsmooth=False,
        hovertemplate="%{z:.2f}<extra></extra>"))
    for i in range(1, N_ROWS):
        yy = ROW_Y0 + i * ROW_H
        cv.line(X0, yy, X1, yy, "white", lw=0.8)
    factor_names(cv, X0 - 3)
    # time axis
    ya = ROWS_END
    for k in range(7):
        cv.line(tx(k), ya, tx(k), ya + 3, COL_TEXT, lw=0.6)
        cv.text(tx(k), ya + 9, str(k), anchor="center")
    cv.text(X0 - 3, ya + 9, "Time (h)", anchor="right")
    # colour bar
    cb0, cb1, cby = X0, X0 + 100, 326
    cv.text(cb0, cby - 7, "Expression (scaled)", anchor="left")
    n = 101
    cv.fig.add_trace(go.Heatmap(
        z=[np.linspace(0, 1, n)], x0=cb0 + (cb1 - cb0) / (2 * n), dx=(cb1 - cb0) / n,
        y0=cby + 4, dy=8, zmin=0, zmax=1, colorscale=cscale, showscale=False,
        hoverinfo="skip"))
    cv.rect(cb0, cby, cb1, cby + 8, "rgba(0,0,0,0)", line="#999999", lw=0.5)
    for v in (0, 0.5, 1):
        xx = cb0 + v * (cb1 - cb0)
        cv.line(xx, cby + 8, xx, cby + 11, COL_TEXT, lw=0.6)
        cv.text(xx, cby + 17, f"{v:g}", anchor="center")
    cv.check_overlaps("B")
    return cv.finish()
