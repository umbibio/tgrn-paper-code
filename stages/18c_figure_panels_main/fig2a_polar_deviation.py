"""Figure 2, Panel A -- transcriptomic deviation from RH along the cell cycle.

A small-multiples grid of 5 x 6 polar sub-panels: the key first (top left),
then one per knock-down factor (21), then the colour bars (two slots at the
bottom left).  The lower right (rows 5-6, columns 3-5) is left empty: panel B
(build_cc_accumulation.py) is placed in that hole by build_assembled_pdf.py.

Per sub-panel
-------------
angle   cell-cycle time (0-6 h), 0 h at the top, running clockwise
radius  X_shift = || F_RH(t_i) - x_i ||, the Euclidean distance in the shared
        10-d scVI embedding between a cell and the smoothed RH reference
        trajectory evaluated at that cell's own cell-cycle time
gray    the same quantity computed for RH's own cells against their own
band    reference curve (periodic rolling mean +/- 1 sd) -- i.e. how much
        spread is normal *without* a knock-down
colour  von Mises (angular) x Gaussian (radial) product KDE evaluated at each
        point, on a scale shared by all 21 sub-panels
rings   two circular heat-map bands of differentially expressed gene counts
        per 1 h sliding window (24 windows on a 15 min grid): the inner ring
        is down-regulated in KD, the middle ring is up-regulated in KD
acc.    the outermost ring: KD - RH cell-time density along the cycle, from
ring    panel B's own per-grid-point table (build_cc_accumulation.py ->
        out/fig2_cc_accumulation_panel_curves.csv, read here, not recomputed),
        shown only where panel B marks accumulation (green) or depletion
        (purple) and white elsewhere; diverging, white at 0, one symmetric
        scale for all 21 factors (see load_accumulation)
centre  factor name and the number of cells in that KD sample

Key unit
--------
The polar key (first grid slot) has the same diameter and radial geometry as
the factor polars.  It carries the hour labels (a clock face inside the centre
disc, around the word "key"), schematic DE and accumulation rings (linear
ramps over each ring's colour scale) and the five cell-cycle phase bands (G1a
innermost to C outermost, palette shared with panel B's phase bar), whose
opacity at each angle is that phase's interpolated sc-type score -- so two
adjacent bands are both lit where the phases overlap (phase_scores.py).  By
default (`--phase-place annulus`) the bands are thin concentric rings INSIDE
the circle, in the empty outer part of the data annulus between RH's gray
reference band and the DE rings, and the phase names sit at their peak angles
on the inner part of the annulus.  `--phase-place outer|inner` restores the
older stacks outside the accumulation ring / inside the data annulus (they
enlarge the key's radial layout and put the hour labels outside it, which the
5-column slot has no room for); `--phase-ring all` puts the bands on every
factor polar (outer / inner only).  `--phase-arc` adds a thin arg-max-phase
ring at the hole edge of every polar (off by default: at print size it crowds
the longest centre labels).

Reference trajectory
--------------------
`sclab.tools.cellflow.utils.interpolate.NDBSpline` (used by the prototype
notebook, fig2/assets/21_*.ipynb) is NOT importable in this venv, so the
periodic spline is reimplemented here: the RH embedding is periodically
triplicated at time-6 / time / time+6, smoothed with a 0.5 h centred rolling
mean, resampled onto a regular 120-point grid over [0, 6) and fitted with
`scipy.interpolate.CubicSpline(..., bc_type="periodic")` per embedding
dimension.  See `periodic_reference_spline`.

Port in stage 18c
-----------------
Code from fig2/scripts/build_polar_deviation.py of the figure scripts (see src/tgrn_paper/NOTICE).
The defaults of the published panel are fixed: order panelb, phase ring on the key, phase source
RH, phase place annulus, no phase arc, hybrid SVG/PDF. The command-line options are removed.
The interpolated sc-type phase scores (RH and each KD sample) come from the stored arrays
(data/scrna/phase_scores/panelC_nodupsPureCCA_v3.npz), because they need the filtered scRNA-seq
objects and sclab. Everything else is computed again: X_shift, the point KDE, the RH reference
band, the DE ring counts and the accumulation ring (from the Fig 2B tables of this stage).
The PDF is hybrid: the dense sector and cell-marker layers are embedded rasters, while text,
axes, gridlines, band outlines and color bars stay vector. The PNG is all vector.
"""
import argparse
import glob
import json
import os
import re
import sys
import time as _time

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from scipy.interpolate import CubicSpline
from scipy.special import i0

from pathlib import Path

from tgrn_paper import de_criteria as DEC  # the one DE definition of all figures
from tgrn_paper.figures import kaleido_compat  # noqa: F401
from tgrn_paper.figures.fonts import PLOTLY_FONT

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fig2a_phase_scores as ph  # noqa: E402
# Factor names are discovered from the data-file prefixes, three of which are
# aliases (HP1 / MYBX / MYBY).  Everything that reaches a reader -- the centre
# labels, the hover strings and the stats CSV -- goes through display_name(),
# which maps them to the canonical EPL1 / Cdc5 / DMAP1 of factors.csv; the raw
# names stay in place for finding the files.  See factor_names.py.
from fig2b_cc_accumulation import display_name  # noqa: E402

# ---------------------------------------------------------------------------
# paths / data selection
# ---------------------------------------------------------------------------
ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
ANNOT = DATA / "scrna" / "annotations"
DOUBLETS = DATA / "scrna" / "doublets"
EMBEDDING = DATA / "scrna" / "embedding"
DE = DATA / "de" / "pooled20"
PHASE_SCORES = DATA / "scrna" / "phase_scores" / "panelC_nodupsPureCCA_v3.npz"
BASE_NAME = "fig2_polar_deviation"

VERSION = "nodupsPureCCA"       # annotation / DE version tag (NOT nodupsCCNoPtContrastPureCCA)
WT_SAMPLE = "RH_221220.WT"      # the one WT reference dataset
PERIOD = 6.0                    # cell cycle length, hours
EMB_COLS = [f"X_scVI_{i}" for i in range(1, 11)]
TIME_ERROR_MAX = 0.25           # same QC cut as the prototype notebook

# ---------------------------------------------------------------------------
# algorithm parameters
# ---------------------------------------------------------------------------
SMOOTH_HALF_WIDTH = 0.25        # 0.5 h centred rolling mean on the RH embedding
SPLINE_GRID = 120               # knots of the periodic cubic spline over [0, 6)
BAND_WINDOW = 1.0               # reference band: 1 h periodic rolling window
BAND_N_STD = 1.0                # reference band: mean +/- 1 sd
BAND_GRID = 241                 # samples of the reference band over [0, 6]
DENSITY_BANDWIDTH = 0.2         # angular KDE bandwidth, hours
DENSITY_KAPPA = (PERIOD / (2 * np.pi * DENSITY_BANDWIDTH)) ** 2   # ~22.80
MAX_POINTS = 4000               # per-panel marker cap (KDE always uses every cell)
RNG_SEED = 0

# ---------------------------------------------------------------------------
# what counts as "differentially expressed" in one 1 h window
# ---------------------------------------------------------------------------
# All three are overridable from the command line (--p-adj-max / --logfc-min /
# --pct-expr-min); a gene has to clear all three to be counted.  `load_de_counts`
# reads them from this module, so changing them here changes the panel, the
# stats CSV and the DE cache key together.
# Defaults come from scripts/de_criteria.py (0.05 / 1 / 0.05, strict).
P_ADJ_MAX = DEC.FDR_MAX       # BH-adjusted p, per interval (see the caveat in load_de_counts)
LOGFC_MIN = DEC.LFC_MIN       # |log-fold-change| floor, on the LOGFC_COL scale
PCT_EXPR_MIN = DEC.PCT_MIN    # max(pct_expr_cnd, pct_expr_ref) floor; both are fractions in [0, 1]

# The pooled DE tables carry no column literally named log2FC.  Their header
# declares `columns: effect=Qbar`, and Qbar is the Rubin-pooled per-gene effect
# on a log scale: it spans about -9 .. +9.5 with a median near 0, and correlates
# at r = 0.95 with log2(pct_expr_cnd / pct_expr_ref).  It is therefore the
# log-fold-change-like quantity here, and the one the sign split already used.
LOGFC_COL = DEC.LOGFC_COL     # "Qbar"

# ---------------------------------------------------------------------------
# print geometry (Cell Press artwork block; 1 layout px = 0.75 pt = 1/96 in)
# ---------------------------------------------------------------------------
# The panel is a 5 x 6 grid of slots (5 columns, 6 rows), one polar sub-panel
# each, filled in reading order: the key (slot 0, top left), then the 21
# factors in the free slots (1-21: rows 1-4 and the first two columns of row
# 5).  The colour bars take the two slots at the bottom left (25-26), and the
# lower-right block (rows 5-6, columns 3-5: B_HOLE_ROWS x B_HOLE_COLS slots) is
# left empty for panel B (the accumulation strip, build_cc_accumulation.py),
# which build_assembled_pdf.py drops into it at B_BOX_PX (written into the
# figure's layout.meta).  Everything below is in layout px and is placed with
# explicit subplot domains (no make_subplots), so every size here is the size
# that prints.
PX_PER_IN = 96.0
N_COLS = 5                      # slots per row
N_ROWS = 6
PANEL_W_PX = 624                # 6.5 in
MARGIN = dict(l=4, r=4, t=5, b=2)
UNIT_W_PX = (PANEL_W_PX - MARGIN["l"] - MARGIN["r"]) / N_COLS     # 123.2

POLAR_D_PX = 119.0              # factor polar diameter = 31.5 mm
ROW_PITCH_PX = POLAR_D_PX + 4.0  # polar + 4 px gap
UNIT_INSET_PX = (UNIT_W_PX - POLAR_D_PX) / 2.0

# key: the same diameter and radial geometry as the factor polars (its hour
# labels sit inside the centre disc, so nothing has to fit outside the circle)
KEY_D_PX = POLAR_D_PX
KEY_DY_PX = 0.0
KEY_SLOT = 0
LEGEND_SLOTS = (25, 26)         # colour bars, spanning these two slots (bottom left)
B_HOLE_COLS, B_HOLE_ROWS = 3, 2  # empty lower-right block for panel B
_HOLE_C0, _HOLE_R0 = N_COLS - B_HOLE_COLS, N_ROWS - B_HOLE_ROWS
HOLE_SLOTS = {r * N_COLS + c for r in range(_HOLE_R0, N_ROWS) for c in range(_HOLE_C0, N_COLS)}
FACTOR_SLOTS = [s for s in range(N_COLS * N_ROWS)
                if s != KEY_SLOT and s not in HOLE_SLOTS and s not in LEGEND_SLOTS][:21]
assert FACTOR_SLOTS == list(range(1, 22)), FACTOR_SLOTS

PANEL_H_PX = int(round(MARGIN["t"] + N_ROWS * ROW_PITCH_PX + MARGIN["b"]))     # 745
# panel B's box (x, y, w, h) in layout px: from the hole's left column edge to
# the artwork's right edge, from the hole's top row to the artwork bottom (B
# carries its own margins); build_cc_accumulation.py exports B at w x h
B_BOX_PX = (int(round(MARGIN["l"] + _HOLE_C0 * UNIT_W_PX)), int(MARGIN["t"] + _HOLE_R0 * ROW_PITCH_PX))
B_BOX_PX = B_BOX_PX + (PANEL_W_PX - B_BOX_PX[0], PANEL_H_PX - B_BOX_PX[1])        # (250, 497, 374, 248)
IMG_SCALE = 3.2                 # 96 * 3.2 = 307 dpi
# Every font here is specified in *print points* and converted with pt_px(),
# so these are the sizes that actually reach paper once the panel is placed at
# its native size.  Cell Press / this project's floor is 6 pt.
FS_CENTER_PT = 6.0              # factor name + cell count in the centre disc
FS_TICK_PT = 6.0                # hour labels, key unit only
FS_KEY_PT = 6.0                 # colour-bar labels
FS_CBAR_TICK_PT = 6.0           # colour-bar tick labels
FS_PHASE_PT = 6.0               # phase names inside the key sub-panel


def pt_px(points):
    """Plotly layout-px value that prints at `points` pt."""
    return round(points * 4.0 / 3.0, 2)


def _inner():
    return (PANEL_W_PX - MARGIN["l"] - MARGIN["r"], PANEL_H_PX - MARGIN["t"] - MARGIN["b"])


def xdom(x0, w):
    """Layout-px [x0, x0 + w] (from the panel's left edge) -> plot-fraction domain."""
    iw, _ = _inner()
    d = [(x0 - MARGIN["l"]) / iw, (x0 + w - MARGIN["l"]) / iw]
    assert -1e-9 <= d[0] < d[1] <= 1 + 1e-9, f"x domain {d} off the plot area"
    return [max(0.0, d[0]), min(1.0, d[1])]


def ydom(y0, h):
    """Layout-px [y0, y0 + h] (from the panel's *top* edge) -> plot-fraction domain."""
    _, ih = _inner()
    d = [1 - (y0 + h - MARGIN["t"]) / ih, 1 - (y0 - MARGIN["t"]) / ih]
    assert -1e-9 <= d[0] < d[1] <= 1 + 1e-9, f"y domain {d} off the plot area"
    return [max(0.0, d[0]), min(1.0, d[1])]


def xfrac(x):
    return (x - MARGIN["l"]) / _inner()[0]


def yfrac(y):
    return 1 - (y - MARGIN["t"]) / _inner()[1]


def _slot_box(slot, d, dy=0.0):
    """`(x0, y0, d, d)` in layout px of a `d`-px polar centred on grid slot `slot`'s
    factor-polar centre (shifted down by `dy`)."""
    row, col = divmod(slot, N_COLS)
    cx = MARGIN["l"] + col * UNIT_W_PX + UNIT_W_PX / 2.0
    cy = MARGIN["t"] + row * ROW_PITCH_PX + POLAR_D_PX / 2.0 + dy
    return (cx - d / 2.0, cy - d / 2.0, d, d)


def unit_box(i):
    """Polar box of the i-th factor (slot FACTOR_SLOTS[i])."""
    return _slot_box(FACTOR_SLOTS[i], POLAR_D_PX)


def key_box():
    """Polar box of the key (slot KEY_SLOT, top left)."""
    return _slot_box(KEY_SLOT, KEY_D_PX, KEY_DY_PX)


# ---------------------------------------------------------------------------
# radial geometry, in X_shift units.  Plot radius = HOLE + X_shift, so the
# centre disc is free for the label and every factor panel shares one radial
# scale.
# ---------------------------------------------------------------------------
R_DATA_MAX = 5.0                # shared X_shift ceiling; larger values clip to the rim
R_RING_GAP = 0.30               # white gap between the data annulus and the DE rings
RING_W = 1.25                   # DE ring thickness (0.775 with the bar plots; ~1.5x the
                                # printed width, see print_layout_audit)
RING_GAP = 0.12                 # white gap between the two DE rings themselves (down inner,
                                # up outer); prints as ~1.2 device px at 307 dpi
ACC_GAP = 0.24                  # DE-up ring -> accumulation ring (wider than RING_GAP, so
                                # the two DE rings read as one pair)
ACC_W = 1.0                     # accumulation / depletion ring thickness
ACC_SECTORS = 128               # accumulation ring resolution: 4 KDE grid points per sector
R_PHASE_GAP = 0.24              # white gap on either side of the phase-band stack; the
                                # bands' blue/red phases sit next to the blue/red DE rings,
                                # so they need a visible break at 96 px

# -- the five per-phase score bands ----------------------------------------
# 0.32 + 0.14 prints as a ~0.8 pt band with a ~0.35 pt gap.  The gap matters more
# than it looks: at 0.09 (0.22 pt = 0.9 device px at 307 dpi) the five bands
# merge into one smear wherever several phases are lit at once, which is exactly
# the region the bands exist to show.
PHASE_BAND_W = 0.32             # one band's radial thickness
PHASE_BAND_GAP = 0.14           # white gap between two bands
PHASE_BAND_PAD = 0.18           # gap between the centre text disc and the innermost band
PHASE_SECTORS = 120             # band resolution, 3 deg = 0.05 h per sector
PHASE_LABEL_INSET = 1.15        # key panel: phase names this far inside DATA_OUT, in the
                                # white gap between the reference band and the DE rings
PHASE_LABEL_MIN_SEP = 0.42      # key panel: min spacing of two phase names, hours (M and C
                                # peak only 0.31 h apart and would otherwise touch)

# -- `--phase-place annulus` (default): the key's bands inside the circle -----
# The five bands fill the empty outer part of the key's data annulus (RH's
# reference band ends at X_shift 2.05; the DE rings start at 5.30), so the key
# keeps the factor polars' exact radial layout.  0.42 + 0.12 prints as ~1.85 px
# bands with ~0.5 px gaps at 119 px.  The phase names sit at their peak angles
# on the inner part of the annulus (over the gray band), and the hour labels
# form a clock face inside the centre disc, around the word "key".
ANNULUS_BAND0 = 2.25            # X_shift where the innermost (G1a) band starts
ANNULUS_BAND_W = 0.42           # one band's radial thickness
ANNULUS_BAND_GAP = 0.12         # white gap between two bands
ANNULUS_LABEL_R = 1.40          # X_shift of the phase names (middle of RH's band)
ANNULUS_LABEL_MIN_SEP = 0.55    # min spacing of two phase names, hours
KEY_HOUR_R_PX = 15.0            # hour labels: radius inside the centre disc, layout px


def spread_angles(t, min_sep=PHASE_LABEL_MIN_SEP, period=PERIOD, n_iter=50):
    """Push label positions (hours, periodic) apart until neighbours are >= min_sep."""
    t = np.asarray(t, float) % period
    for _ in range(n_iter):
        order = np.argsort(t)
        moved = False
        for a, b in zip(order, np.roll(order, -1)):
            gap = (t[b] - t[a]) % period
            if gap < min_sep:
                d = (min_sep - gap) / 2.0
                t[a], t[b] = (t[a] - d) % period, (t[b] + d) % period
                moved = True
        if not moved:
            break
    return t

# The centre disc has to stay the same *physical* size whatever else is on the
# panel: it holds two 6 pt lines (the factor name and the cell count), and 6 pt
# is the print floor.  19.2 layout px is what the longest name ("AP2VIIa-6")
# needs, so that number -- not a radius in X_shift units -- is the constant,
# and `Geom` solves for whatever TEXT radius delivers it.
TEXT_DISC_R_PX = 19.2
KEY_TEXT_R_PX = TEXT_DISC_R_PX    # the key's centre disc: the same, so key Geom == factor Geom

# -- optional compact phase indicator inside every polar (`--phase-arc`) -----
# One thin ring at the hole edge, coloured by the RH arg-max phase at each
# angle (the phase whose interpolated score is highest), so the phase <-> angle
# mapping of the key is repeated in place without the five-band stack.
ARC_PAD = 0.10                  # centre disc -> arc
ARC_W = 0.36                    # arc thickness
ARC_GAP = 0.22                  # arc -> X_shift = 0


class Geom:
    """Radial layout of one polar diagram of `diameter_px`, in X_shift units.

    Inside to outside: centre disc, data annulus, DE-down ring, DE-up ring,
    accumulation ring.  `phase_bands` adds the five-band stack: with
    `place="annulus"` inside the outer part of the data annulus (no extra
    radius, so the layout is that of a polar without bands), with `"outer"`
    outside the accumulation ring, with `"inner"` between the centre disc and
    the data annulus.
    The centre disc is pinned to `text_r_px` layout px; the rest of the radius
    is shared out in X_shift units, so `k` (px per unit) falls out.
    """

    def __init__(self, diameter_px, text_r_px=TEXT_DISC_R_PX, phase_bands=False, place="outer",
                 arc=False):
        self.diameter_px = float(diameter_px)
        self.phase_bands, self.place, self.arc = bool(phase_bands), place, bool(arc)
        assert place in ("annulus", "inner", "outer"), place
        stack = (5 * PHASE_BAND_W + 4 * PHASE_BAND_GAP) if phase_bands else 0.0
        rings = R_DATA_MAX + R_RING_GAP + 2 * RING_W + RING_GAP + ACC_GAP + ACC_W
        inner = phase_bands and place == "inner"
        inner_stack = (stack + PHASE_BAND_PAD + R_PHASE_GAP) if inner else 0.0
        arc_stack = (ARC_PAD + ARC_W + ARC_GAP) if arc else 0.0
        outer_stack = (stack + R_PHASE_GAP) if (phase_bands and place == "outer") else 0.0

        # TEXT * (diam/2) / OUTER == text_r_px, with OUTER = TEXT + rest
        rest = arc_stack + inner_stack + rings + outer_stack
        self.TEXT = text_r_px * rest / (diameter_px / 2.0 - text_r_px)
        self.ARC0 = self.TEXT + ARC_PAD
        self.HOLE = self.TEXT + arc_stack + inner_stack
        self.DATA_OUT = self.HOLE + R_DATA_MAX
        # down-regulated ring innermost, up-regulated ring outermost, RING_GAP of bare
        # paper between them so the two bands read as separate even where both are dark.
        self.RING_DN = self.DATA_OUT + R_RING_GAP
        self.RING_UP = self.RING_DN + RING_W + RING_GAP
        self.RING_ACC = self.RING_UP + RING_W + ACC_GAP
        self.OUTER = self.RING_ACC + ACC_W + outer_stack
        if place == "annulus":
            self.BAND0 = self.HOLE + ANNULUS_BAND0
            self.BAND_W, self.BAND_GAP = ANNULUS_BAND_W, ANNULUS_BAND_GAP
        else:
            self.BAND0 = ((self.TEXT + arc_stack + PHASE_BAND_PAD) if inner
                          else (self.RING_ACC + ACC_W + R_PHASE_GAP))
            self.BAND_W, self.BAND_GAP = PHASE_BAND_W, PHASE_BAND_GAP
        self.k = diameter_px / 2.0 / self.OUTER          # layout px per X_shift unit

    def band_radii(self):
        """`(base, width)` of each of the five bands, G1a innermost to C outermost."""
        return [(self.BAND0 + i * (self.BAND_W + self.BAND_GAP), self.BAND_W)
                for i in range(len(ph.CC_PHASES))]


COL_TEXT = "#1a1a1a"
COL_BAND = "rgba(120,120,120,0.35)"
COL_BAND_EDGE = "rgba(70,70,70,0.75)"
COL_GRID = "rgba(0,0,0,0.13)"
DENSITY_CSCALE = "Inferno"
UP_CSCALE = "Reds"
DN_CSCALE = "Blues"

# accumulation ring: panel B's two hues (build_cc_accumulation.COL_ACC_TICK /
# COL_DEP_TICK, the opaque versions of its fills), diverging through white at 0
COL_ACC = "rgb(0,128,0)"        # accumulation (KD - RH > 0)
COL_DEP = "rgb(128,0,128)"      # depletion    (KD - RH < 0)
ACC_CSCALE = [[0.0, COL_DEP], [0.5, "rgb(255,255,255)"], [1.0, COL_ACC]]
# Fig 2B tables of this stage (fig2b.tsv: curves, fig2b_rows.tsv: peaks and the row order)
KEEP_VECTOR = "keep-vector"     # trace `meta` tag: never rasterised by build_hybrid()

# colour bars: stacked in the two LEGEND_SLOTS (bottom left, left of panel B's
# hole), in ring order (cells, DE down, DE up, accumulation), one row per
# 25.5 px, the four rows centred vertically on the slot row's polars:
# the main title right-aligned at CBAR_LABEL_X_PX, the 4 px bar to its right,
# tick labels under the bar, and the ring qualifier ("(KDE)", "(inner ring)", ...)
# left-aligned to the right of the bar, level with it, ending short of B's box
CBAR_ROW_PX = 25.5
_LEG_X0 = MARGIN["l"] + (LEGEND_SLOTS[0] % N_COLS) * UNIT_W_PX
_LEG_X1 = MARGIN["l"] + (LEGEND_SLOTS[1] % N_COLS + 1) * UNIT_W_PX
_LEG_Y0 = (MARGIN["t"] + (LEGEND_SLOTS[0] // N_COLS) * ROW_PITCH_PX     # top of the slot row
           + (POLAR_D_PX - 4 * CBAR_ROW_PX) / 2.0)                       # + centring offset
CBAR_QUALIFIERS = ("(KDE)", "(inner ring)", "(middle ring)", "(outer ring)")
CBAR_QUAL_W_PX = 44.4               # widest qualifier, "(middle ring)", at 6 pt (Arial metrics)
CBAR_QUAL_GAP_PX = 6.0              # bar end -> qualifier text
CBAR_QUAL_END_PX = 248.0            # qualifiers end here, 2 px short of B's box (x = 250)
CBAR_LABEL_X_PX = _LEG_X0 + 89.0    # right edge of the titles (longest: 86 px at 6 pt)
CBAR_X0_PX = CBAR_LABEL_X_PX + 14.0  # clears the "−0.12" tick label (20 px wide) by ~3 px
CBAR_LEN_PX = (CBAR_QUAL_END_PX - 2.0 - CBAR_QUAL_W_PX - CBAR_QUAL_GAP_PX) - CBAR_X0_PX
CBAR_CX_PX = CBAR_X0_PX + CBAR_LEN_PX / 2.0
CBAR_THICK_PX = 4.0
CBAR_BAR_TOP_PX = tuple(_LEG_Y0 + k * CBAR_ROW_PX + 5.0 for k in range(4))   # top of each bar


def _polar_axes(g, domain, showticklabels, fs=None):
    """Shared polar-axis styling: 0 h at the top, clockwise, hour gridlines."""
    return dict(
        domain=domain,
        hole=0.0, bgcolor="white",
        radialaxis=dict(range=[0, g.OUTER], visible=False),
        angularaxis=dict(
            direction="clockwise", rotation=90, thetaunit="degrees",
            tickmode="array", tickvals=np.arange(PERIOD) * (360.0 / PERIOD),
            ticktext=["0 h"] + [f"{h:g}" for h in range(1, int(PERIOD))],
            showticklabels=showticklabels,
            tickfont=dict(size=fs or 1, color="#666"),
            gridcolor=COL_GRID, gridwidth=0.4, linewidth=0, ticks=""),
    )


def _cbar(row, tickvals, ticktext=None):
    """Horizontal colour bar number `row` (0-3) of the legend, untitled: its label
    is a separate annotation (`_cbar_label`), left of the bar."""
    return dict(
        orientation="h", x=xfrac(CBAR_CX_PX), xanchor="center",
        y=yfrac(CBAR_BAR_TOP_PX[row]), yanchor="top",
        len=CBAR_LEN_PX, lenmode="pixels", thickness=CBAR_THICK_PX, xpad=0, ypad=0,
        tickvals=tickvals, ticktext=ticktext,
        tickfont=dict(size=pt_px(FS_CBAR_TICK_PT)), outlinewidth=0, ticklen=2)


def _cbar_qualifier(row, text):
    """Ring qualifier of legend row `row`: left-aligned right of the bar, centred on it."""
    return dict(text=text, x=xfrac(CBAR_X0_PX + CBAR_LEN_PX + CBAR_QUAL_GAP_PX), xref="paper",
                xanchor="left", y=yfrac(CBAR_BAR_TOP_PX[row] + CBAR_THICK_PX / 2.0), yref="paper",
                yanchor="middle", align="left", showarrow=False,
                font=dict(size=pt_px(FS_KEY_PT), color=COL_TEXT))


def _cbar_label(row, text):
    """Right-aligned main title of legend row `row`, centred on the bar + ticks."""
    return dict(text=text, x=xfrac(CBAR_LABEL_X_PX), xref="paper", xanchor="right",
                y=yfrac(CBAR_BAR_TOP_PX[row] + 6.0), yref="paper", yanchor="middle",
                align="right", showarrow=False, font=dict(size=pt_px(FS_KEY_PT), color=COL_TEXT))


# ===========================================================================
# loading
# ===========================================================================
def list_samples():
    """All sample ids that have a shared scVI embedding, WT first."""
    ids = sorted({os.path.basename(p).split(".filtered10.")[0]
                  for p in glob.glob(f"{EMBEDDING}/*.filtered10.shared_embedding.csv.gz")})
    bad = [s for s in ids if s.startswith("sim") or (s.startswith("RH") and s != WT_SAMPLE)]
    assert not bad, f"unexpected reference-like samples present: {bad}"
    assert WT_SAMPLE in ids, f"{WT_SAMPLE} not found in {EMBEDDING}"
    return ids


def load_sample(sample):
    """Join annotations + doublets + shared scVI embedding for one sample.

    annotations.<version>.csv.gz : barcodes (index), cc_phase, pseudotime,
                                   time, time_error, ...
    doublets.csv.gz              : barcodes (unnamed index), singlet (bool), ...
    shared_embedding.csv.gz      : barcodes (index), X_scVI_1 .. X_scVI_10

    All three are keyed on the raw 10x barcode; the embedding is already
    restricted to singlets upstream, so the inner join is what defines the
    cell set.  `time_error < 0.25` is the same QC cut the notebook applies.
    """
    ann = pd.read_csv(ANNOT / f"{sample}.filtered10.annotations.{VERSION}.csv.gz", index_col=0)
    dbl = pd.read_csv(DOUBLETS / f"{sample}.filtered10.doublets.csv.gz", index_col=0)
    emb = pd.read_csv(EMBEDDING / f"{sample}.filtered10.shared_embedding.csv.gz", index_col=0)
    df = ann.join(dbl[["singlet"]], how="inner").join(emb, how="inner")
    df = df[df["singlet"].astype(bool) & (df["time_error"] < TIME_ERROR_MAX)]
    return df


# ===========================================================================
# periodic reference trajectory
# ===========================================================================
def periodic_reference_spline(df, half=SMOOTH_HALF_WIDTH, n_grid=SPLINE_GRID):
    """Smoothed, strictly periodic RH trajectory F(t) through the scVI embedding.

    Triplicates the table at time-6 / time / time+6, takes a `2*half`-wide
    centred rolling mean of the embedding, resamples it on a regular grid over
    [0, 6) and fits a periodic cubic spline.  Stands in for
    `NDBSpline(t_range=(0, 6), periodic=True)`, which is unavailable here.
    """
    t = df["time"].to_numpy(float) % PERIOD
    X = df[EMB_COLS].to_numpy(float)
    order = np.argsort(t)
    t, X = t[order], X[order]

    t3 = np.concatenate([t - PERIOD, t, t + PERIOD])
    X3 = np.concatenate([X, X, X])
    cumsum = np.vstack([np.zeros((1, X3.shape[1])), np.cumsum(X3, axis=0)])

    grid = np.linspace(0, PERIOD, n_grid, endpoint=False)
    lo = np.searchsorted(t3, grid - half, side="left")
    hi = np.searchsorted(t3, grid + half, side="right")
    assert (hi > lo).all(), "empty smoothing window -- widen SMOOTH_HALF_WIDTH"
    X_smooth = (cumsum[hi] - cumsum[lo]) / (hi - lo)[:, None]

    grid_closed = np.append(grid, PERIOD)
    X_closed = np.vstack([X_smooth, X_smooth[:1]])
    return CubicSpline(grid_closed, X_closed, bc_type="periodic", axis=0)


def x_shift(df, spline):
    """Distance from each cell to the reference curve at that cell's own time."""
    t = df["time"].to_numpy(float) % PERIOD
    return np.linalg.norm(spline(t) - df[EMB_COLS].to_numpy(float), axis=1)


def periodic_rolling_band(t, v, window=BAND_WINDOW, n_std=BAND_N_STD, n_grid=BAND_GRID):
    """Periodic rolling mean +/- n_std of `v` over `t`, sampled on a [0, 6] grid.

    Wrap-padding makes the window periodic, so the band closes cleanly at the
    0 h / 6 h seam.
    """
    t = np.asarray(t, float) % PERIOD
    v = np.asarray(v, float)
    order = np.argsort(t)
    t, v = t[order], v[order]

    t3 = np.concatenate([t - PERIOD, t, t + PERIOD])
    v3 = np.concatenate([v, v, v])
    c1 = np.concatenate([[0.0], np.cumsum(v3)])
    c2 = np.concatenate([[0.0], np.cumsum(v3 ** 2)])

    grid = np.linspace(0, PERIOD, n_grid)
    half = window / 2.0
    lo = np.searchsorted(t3, grid - half, side="left")
    hi = np.searchsorted(t3, grid + half, side="right")
    n = (hi - lo).astype(float)
    mean = (c1[hi] - c1[lo]) / n
    var = np.maximum((c2[hi] - c2[lo]) / n - mean ** 2, 0.0)
    std = np.sqrt(var * n / np.maximum(n - 1, 1))
    return grid, np.clip(mean - n_std * std, 0, None), mean + n_std * std


# ===========================================================================
# von Mises x Gaussian product KDE, evaluated at the data points themselves
# ===========================================================================
def vm_gauss_point_density(theta, r, kappa=DENSITY_KAPPA, h_r=None, chunk=2048):
    """Per-point density of a (theta, r) cloud under a product kernel.

    Angular part: von Mises with concentration `kappa`; radial part: Gaussian
    with bandwidth `h_r` (Silverman's rule by default).  The result is
    normalised to a proper density in (theta, r) coordinates -- i.e. divided by
    n and by both kernel normalisers -- so panels with different n and h_r are
    directly comparable and a single colour scale can serve all of them.

    This is the `mode="points"` branch of the notebook's `_add_density_vm`,
    re-derived without its leftover debug output and stale hard-coded limits.
    """
    theta = np.ascontiguousarray(theta, dtype=np.float64)
    r = np.ascontiguousarray(r, dtype=np.float64)
    n = theta.size
    if h_r is None:
        h_r = 1.06 * r.std(ddof=1) * n ** (-1 / 5)

    out = np.empty(n)
    for a in range(0, n, chunk):
        b = min(a + chunk, n)
        # the -1 keeps exp() in range for large kappa; undone by the exp(kappa) below
        ang = np.exp(kappa * (np.cos(theta[a:b, None] - theta[None, :]) - 1.0))
        rad = np.exp(-0.5 * ((r[a:b, None] - r[None, :]) / h_r) ** 2)
        out[a:b] = (ang * rad).sum(axis=1)

    norm = n * 2 * np.pi * i0(kappa) * np.sqrt(2 * np.pi) * h_r
    return out * np.exp(kappa) / norm, h_r


# ===========================================================================
# differential expression: two rings of gene counts per sliding window
# ===========================================================================
INTERVAL_RE = re.compile(r"^interval_(\d+):(\d+)m_to_(\d+)m\|(.+)$")


def parse_intervals(intervals):
    """`interval_K:HHHm_to_HHHm|KD_vs_WT` -> window centre and width, in hours.

    Four offset families of six 60 min windows each, stepped by 15 min, so the
    24 centres tile the 6 h cycle on a 15 min grid (0.00, 0.25, ... 5.75 h).
    The last window of each family wraps the seam (e.g. 315m_to_015m), which
    the modulo handles.
    """
    m = intervals.str.extract(INTERVAL_RE)
    m.columns = ["family", "start", "end", "contrast"]
    assert not m.isna().any().any(), f"unparsed intervals: {intervals[m.isna().any(1)].unique()}"
    assert (m["contrast"] == "KD_vs_WT").all(), m["contrast"].unique()
    start = m["start"].astype(int)
    width = (m["end"].astype(int) - start) % 360
    return ((start + width / 2.0) % 360) / 60.0, width / 60.0


def load_de_counts(factor, unfiltered=False):
    """Significant up / down gene counts per sliding window for one factor.

    A gene is counted in a window when it clears all three of

        p_adj        < P_ADJ_MAX
        |LOGFC_COL|  > LOGFC_MIN
        max(pct_expr_cnd, pct_expr_ref) > PCT_EXPR_MIN

    `Qbar` (= LOGFC_COL) is the pooled effect size (the file header states
    `columns: effect=Qbar`; `m_g` is the number of pooled imputations, 20).
    The contrast is KD_vs_WT, and Qbar correlates at r = 0.95 with
    log2(pct_expr_cnd / pct_expr_ref), so Qbar > 0 == up in the knock-down.
    Its range across a file is about -9 .. +9.5, i.e. an ordinary log2-scale
    effect; there is no column named log2FC in these tables.

    `pct_expr_cnd` / `pct_expr_ref` are the fractions of KD / WT cells in the
    window with a non-zero count for the gene, both in [0, 1]; taking their max
    keeps genes that are expressed on *either* side, so a gene silenced by the
    knock-down still counts.

    `p_adj` is BH-adjusted *within each interval only* and the file itself
    flags it as a ranking / stability score rather than a calibrated
    condition-level p-value; P_ADJ_MAX is therefore a consistent per-interval
    cutoff, nothing stronger -- which is part of why the effect-size and
    detection-rate floors are worth having.

    With `unfiltered=True` only the p_adj cut is applied, which is what the
    panel used before the two extra filters were added; `main` prints both so
    the effect of the thresholds is visible.
    """
    hits = [p for p in glob.glob(f"{DE}/*.annotations.{VERSION}.de_pooled_time.csv.gz")
            if os.path.basename(p).split("_RH.KD.")[0] == factor]
    assert len(hits) == 1, f"{factor}: expected 1 DE file, found {hits}"

    d = pd.read_csv(hits[0], comment="#",
                    usecols=["interval", "gene_ids", LOGFC_COL, "p_adj",
                             "pct_expr_cnd", "pct_expr_ref"])
    d["center_h"], width = parse_intervals(d["interval"])
    assert (width == 1.0).all(), f"{factor}: unexpected window widths {width.unique()}"
    assert d["center_h"].nunique() == 24, f"{factor}: {d['center_h'].nunique()} windows, expected 24"
    for c in ("pct_expr_cnd", "pct_expr_ref"):
        assert d[c].between(0, 1).all(), f"{factor}: {c} outside [0, 1]"

    keep = d["p_adj"] < P_ADJ_MAX
    if not unfiltered:
        pct_expr = np.maximum(d["pct_expr_cnd"].fillna(0.0), d["pct_expr_ref"].fillna(0.0))
        keep &= (d[LOGFC_COL].abs() > LOGFC_MIN) & (pct_expr > PCT_EXPR_MIN)

    sig = d[keep]
    counts = (sig.assign(up=sig[LOGFC_COL] > 0, dn=sig[LOGFC_COL] < 0)
                 .groupby("center_h")[["up", "dn"]].sum())
    return counts.reindex(np.arange(24) * 0.25, fill_value=0).reset_index(names="center_h")


# ===========================================================================
# assemble everything
# ===========================================================================
def compute():
    """Everything that does not depend on the DE thresholds.

    Cells, X_shift, the point KDE, the RH reference band, and the interpolated
    sc-type cell-cycle phase scores (`phase_scores.interpolated_scores`) for RH
    and for every KD sample.  DE gene counts are deliberately *not* in here:
    they move whenever P_ADJ_MAX / LOGFC_MIN / PCT_EXPR_MIN change, and they are
    cheap enough to keep in their own threshold-keyed cache (`compute_de`).
    """
    t0 = _time.time()
    samples = list_samples()
    print(f"{len(samples)} samples ({len(samples) - 1} KD factors + {WT_SAMPLE})")
    stored = stored_phase_scores()

    ref = load_sample(WT_SAMPLE)
    spline = periodic_reference_spline(ref)
    seam = np.linalg.norm(spline(0.0) - spline(PERIOD))
    assert seam < 1e-9, f"reference spline is not periodic (seam gap {seam:g})"
    ref_shift = x_shift(ref, spline)
    band_t, band_lo, band_hi = periodic_rolling_band(ref["time"].to_numpy(float), ref_shift)
    phase_t, ref_Y = stored["phase_t"], stored["ref_phase_Y"]
    print(f"  RH reference: n={len(ref):,}  X_shift median={np.median(ref_shift):.3f}  "
          f"band {band_lo.min():.2f}-{band_hi.max():.2f}")
    print("  RH interpolated-score arg-max arcs: " + "  ".join(
        f"{ph.CC_PHASES[p]} {a % PERIOD:.2f}-{b % PERIOD:.2f}h"
        for p, a, b, _ in ph.segments(phase_t, ref_Y)))

    rng = np.random.default_rng(RNG_SEED)
    panels = {}
    for sample in samples:
        factor = sample.split("_")[0]
        if factor == "RH":
            continue
        df = load_sample(sample)
        xs = x_shift(df, spline)
        theta = 2 * np.pi * (df["time"].to_numpy(float) % PERIOD) / PERIOD
        dens, h_r = vm_gauss_point_density(theta, xs)

        keep = np.arange(len(xs))
        if len(keep) > MAX_POINTS:
            keep = np.sort(rng.choice(len(xs), MAX_POINTS, replace=False))

        Y = stored["phase_Y"][factor]
        panels[factor] = dict(
            n_cells=int(len(df)),
            time=(df["time"].to_numpy(float) % PERIOD)[keep],
            x_shift=xs[keep],
            density=dens[keep],
            h_r=float(h_r),
            median_shift=float(np.median(xs)),
            q99_shift=float(np.quantile(xs, 0.99)),
            frac_clipped=float((xs > R_DATA_MAX).mean()),
            density_max=float(dens.max()),
            phase_Y=Y,
        )
        print(f"  {factor:<10s} n={len(df):>6,}  med={np.median(xs):.2f}  q99={np.quantile(xs, .99):.2f} "
              f" clip={100 * (xs > R_DATA_MAX).mean():.2f}%  h_r={h_r:.3f}  dens_max={dens.max():.3f}")

    print(f"computed in {_time.time() - t0:.0f}s")
    return dict(panels=panels, band_t=band_t, band_lo=band_lo, band_hi=band_hi,
                phase_t=phase_t, ref_phase_Y=ref_Y,
                ref_n=int(len(ref)), ref_median=float(np.median(ref_shift)))


def compute_de(factors):
    """Per-window up / down gene counts for every factor, at both filter levels.

    Returns `{factor: {de_center, de_up, de_dn, de_up_padj_only, de_dn_padj_only}}`.
    The `*_padj_only` arrays are the old `p_adj < 0.05`-only counts, kept so the
    stats CSV can report what the extra filters removed.
    """
    t0 = _time.time()
    print(f"DE filter: p_adj < {P_ADJ_MAX:g}  |{LOGFC_COL}| > {LOGFC_MIN:g}  "
          f"max(pct_expr_cnd, pct_expr_ref) > {PCT_EXPR_MIN:g}")
    out = {}
    for factor in factors:
        de = load_de_counts(factor)
        old = load_de_counts(factor, unfiltered=True)
        out[factor] = dict(
            de_center=de["center_h"].to_numpy(float),
            de_up=de["up"].to_numpy(int), de_dn=de["dn"].to_numpy(int),
            de_up_padj_only=old["up"].to_numpy(int),
            de_dn_padj_only=old["dn"].to_numpy(int))
        print(f"  {factor:<10s} up {old['up'].sum():>7,} -> {de['up'].sum():>6,}"
              f"   dn {old['dn'].sum():>7,} -> {de['dn'].sum():>6,}"
              f"   (per-window max {max(de['up'].max(), de['dn'].max()):>5,})")

    print(f"DE counts computed in {_time.time() - t0:.0f}s")
    return out


def load_accumulation(factors, curves, peaks):
    """Panel B's KD-vs-RH accumulation / depletion data, as ACC_SECTORS ring sectors.

    Reads out/fig2_cc_accumulation_panel_curves.csv, the per-grid-point table
    build_cc_accumulation.py writes next to panel B (same run, same 85 % CI):
    diff = KD - RH periodic-KDE cell-time density (1/h) on the closed 513-point
    [0, 6] h grid, and its accumulation (diff - band > 0) / depletion
    (diff + band < 0) masks.  Nothing is recomputed here.  The ring shows
    `diff` where panel B draws green or purple and 0 (white) elsewhere; each
    sector is the mean of 4 consecutive grid points.  Each factor's masked
    durations are checked against panel B's peaks table.

    Returns `{factor: {acc_center, acc_value}}` (hours, 1/h).
    """
    d = curves
    peaks = peaks.set_index("raw_name")
    assert set(d["raw_name"]) == set(factors), (set(d["raw_name"]) ^ set(factors))
    out = {}
    for f in factors:
        g = d[d["raw_name"] == f].sort_values("time_h")
        t = g["time_h"].to_numpy(float)
        assert t[0] == 0.0 and t[-1] == PERIOD, f"{f}: grid is not the closed [0, {PERIOD:g}] h grid"
        acc, dep = g["accumulation"].to_numpy(bool), g["depletion"].to_numpy(bool)
        assert not (acc & dep).any()
        dx = t[1] - t[0]
        for mask, col in ((acc, "accumulation_h"), (dep, "depletion_h")):
            assert abs(mask[:-1].sum() * dx - peaks.loc[f, col]) < 1e-3, f"{f}: {col} != panel B"
        shown = np.where(acc | dep, g["diff"].to_numpy(float), 0.0)[:-1]   # drop the 6 h == 0 h point
        per = len(shown) // ACC_SECTORS
        assert per * ACC_SECTORS == len(shown), (len(shown), ACC_SECTORS)
        out[f] = dict(acc_center=t[:-1].reshape(ACC_SECTORS, per).mean(axis=1),
                      acc_value=shown.reshape(ACC_SECTORS, per).mean(axis=1))
    return out


def stored_phase_scores(path=PHASE_SCORES):
    """The interpolated sc-type phase scores of the stored arrays: the grid, RH and each KD sample."""
    z = np.load(path, allow_pickle=False)
    factors = [str(f) for f in z["factors"]]
    return dict(phase_t=z["phase_t"], ref_phase_Y=z["ref_phase_Y"],
                phase_Y={f: z[f"panel/{f}/phase_Y"] for f in factors})


def load_stored(path=PHASE_SCORES):
    """All the stored arrays, for the comparison with the arrays computed again."""
    z = np.load(path, allow_pickle=False)
    factors = [str(f) for f in z["factors"]]
    panels = {}
    for factor in factors:
        prefix = f"panel/{factor}/"
        panels[factor] = {k[len(prefix):]: (v.item() if v.ndim == 0 else v)
                          for k, v in ((k, z[k]) for k in z.files) if k.startswith(prefix)}
    return dict(panels=panels, band_t=z["band_t"], band_lo=z["band_lo"], band_hi=z["band_hi"],
                phase_t=z["phase_t"], ref_phase_Y=z["ref_phase_Y"],
                ref_n=int(z["ref_n"]), ref_median=float(z["ref_median"]))


# ===========================================================================
# cell-cycle phase bands: one concentric band per phase, opacity = its score
# ===========================================================================
def _fade_on_white(hex_color, alpha):
    """`hex_color` at opacity `alpha` over white, as an *opaque* rgb string.

    Opaque matters: each band is drawn as 120 abutting Barpolar sectors, and
    semi-transparent sectors leave visible antialiasing seams between them.
    With opaque fills the seams can be closed by stroking each sector in its
    own colour.  The bands always sit on bare paper, so this is exact.
    """
    r, g, b = (int(hex_color[i:i + 2], 16) for i in (1, 3, 5))
    return "rgb({},{},{})".format(*(round(255 + (c - 255) * alpha) for c in (r, g, b)))


def resample_scores(phase_t, Y, n=PHASE_SECTORS):
    """Interpolate the score curves onto `n` sector centres.  Returns (centres, Y_s)."""
    edges = np.linspace(0, PERIOD, n + 1)
    centres = (edges[:-1] + edges[1:]) / 2.0
    xp, fp = phase_t[:-1], Y[:-1]              # drop the duplicated 6 h == 0 h seam point
    return centres, np.stack([np.interp(centres, xp, fp[:, i], period=PERIOD)
                              for i in range(Y.shape[1])], axis=1)


def phase_band_traces(g, phase_t, Y, vmax, hover_prefix=""):
    """Five concentric bands, G1a innermost to C outermost.

    Each band is `PHASE_SECTORS` abutting sectors of that phase's colour, faded
    towards white in proportion to the phase's own interpolated sc-type score
    at that angle (clipped at 0, divided by one `vmax` shared by all five
    phases -- `phase_scores.band_alpha`).  Because the five scores are separate
    standardised quantities rather than a partition of unity, two neighbouring
    bands can be lit at the same angle, which is the point: it shows where two
    phases' expression programmes are running at once.  The old single
    "dominant phase" rim could not show that -- it had to pick a winner.
    """
    centres, Y_s = resample_scores(phase_t, Y)
    A, _ = ph.band_alpha(Y_s, vmax)
    width = np.full(PHASE_SECTORS, 360.0 / PHASE_SECTORS)
    theta = centres * (360.0 / PERIOD)

    traces = []
    for i, ((base, w), name) in enumerate(zip(g.band_radii(), ph.CC_PHASES)):
        fills = [_fade_on_white(ph.CC_COLORS[name], a) for a in A[:, i]]
        traces.append(go.Barpolar(
            r=np.full(PHASE_SECTORS, w), base=np.full(PHASE_SECTORS, base),
            theta=theta, width=width,
            marker=dict(color=fills, line=dict(width=0.3, color=fills)),
            customdata=np.round(A[:, i], 3),
            hovertemplate=(f"{hover_prefix}{name} phase score<br>"
                           "%{customdata} of max<extra></extra>"),
            showlegend=False))
    return traces


def phase_arc_trace(g, phase_t, Y, subplot, hover_prefix=""):
    """One thin ring at the hole edge, each 3 deg sector in the arg-max phase's colour."""
    centres, Y_s = resample_scores(phase_t, Y)
    idx, _ = ph.dominant(Y_s)
    cols = [ph.CC_COLORS[ph.CC_PHASES[j]] for j in idx]
    return go.Barpolar(
        r=np.full(PHASE_SECTORS, ARC_W), base=np.full(PHASE_SECTORS, g.ARC0),
        theta=centres * (360.0 / PERIOD), width=np.full(PHASE_SECTORS, 360.0 / PHASE_SECTORS),
        marker=dict(color=cols, line=dict(width=0.3, color=cols)),
        customdata=[ph.CC_PHASES[j] for j in idx],
        hovertemplate=f"{hover_prefix}highest phase score: %{{customdata}}<extra></extra>",
        subplot=subplot, showlegend=False)


# ===========================================================================
# figure
# ===========================================================================
def _axis_names(n):
    """Plotly subplot names for grid slot number `n` (1-based)."""
    sfx = "" if n == 1 else str(n)
    return f"polar{sfx}", f"x{sfx}", f"y{sfx}", f"xaxis{sfx}", f"yaxis{sfx}"


def _acc_ring_trace(g, center, values, acc_vmax, subplot, colorbar=None, hover_prefix="",
                    keep_vector=False):
    """The accumulation / depletion ring: ACC_SECTORS abutting sectors on the
    diverging ACC_CSCALE (white at 0), each stroked in its own colour so the
    sector seams close (as the phase bands)."""
    values = np.asarray(values, float)
    common = dict(colorscale=ACC_CSCALE, cmin=-acc_vmax, cmax=acc_vmax)
    return go.Barpolar(
        r=np.full(len(values), ACC_W), base=np.full(len(values), g.RING_ACC),
        theta=np.asarray(center, float) * (360.0 / PERIOD),
        width=np.full(len(values), 360.0 / len(values)),
        marker=dict(color=values, **common, line=dict(width=0.3, color=values, **common),
                    showscale=colorbar is not None, colorbar=colorbar),
        customdata=values,
        hovertemplate=(f"{hover_prefix}KD − RH density %{{customdata:+.3f}} h<sup>-1</sup>"
                       "<br>(0 = no significant accumulation / depletion)<extra></extra>"),
        meta=KEEP_VECTOR if keep_vector else None,
        subplot=subplot, showlegend=False)


ROW_ORDER: list[str] = []      # set by build(): the row order of Fig 2B, raw factor names


def panel_b_row_order():
    """Panel B's row order, top to bottom, as raw factor names: the single source
    of panel A's circle order (fig2b_rows.tsv of this stage)."""
    assert ROW_ORDER, "build() sets the row order of Fig 2B first"
    return list(ROW_ORDER)


def build_figure(data, order="panelb", phase_ring="key", phase_source="rh",
                 phase_place="annulus", phase_arc=False):
    panels = data["panels"]
    # `factors` stays keyed by the raw on-disk names (that is what `panels` is
    # keyed by), but "alpha" means alphabetical in the names the reader sees.
    factors = sorted(panels, key=display_name)
    if order == "deviation":
        factors = sorted(factors, key=lambda f: -panels[f]["median_shift"])
    elif order == "panelb":
        # the circles follow panel B's rows, reading left to right, top to bottom
        factors = panel_b_row_order()
        assert sorted(factors) == sorted(panels), (set(factors) ^ set(panels))
        assert len(set(factors)) == len(factors)
    assert len(factors) == len(FACTOR_SLOTS) == 21, f"expected 21 KD factors, got {len(factors)}"

    dens_max = max(p["density_max"] for p in panels.values())
    dens_vmax = np.ceil(dens_max * 100) / 100          # shared, 2-dp ceiling
    de_max = max(max(p["de_up"].max(), p["de_dn"].max()) for p in panels.values())
    de_vmax = int(np.ceil(de_max / 100) * 100)         # shared, rounded up to 100
    acc_max = max(np.abs(p["acc_value"]).max() for p in panels.values())
    acc_vmax = float(np.ceil(acc_max * 50) / 50)       # shared, symmetric, rounded up to 0.02
    print(f"shared scales: density 0-{dens_vmax:g} (raw max {dens_max:.4f}), "
          f"DE 0-{de_vmax:,} (raw max {de_max:,}), "
          f"KD - RH density +/-{acc_vmax:g} 1/h (raw max {acc_max:.4f}), X_shift 0-{R_DATA_MAX:g}")

    # Factor polars carry the phase bands only with --phase-ring all; the key
    # carries them unless --phase-ring none.  Each gets its own radial layout
    # (with phase_place="annulus" the two are identical: the bands add no radius).
    annulus = phase_place == "annulus"
    assert not (annulus and phase_ring == "all"), \
        "--phase-place annulus is a key-only layout (the bands would sit under the cells)"
    gF = Geom(POLAR_D_PX, TEXT_DISC_R_PX, phase_bands=(phase_ring == "all"), place=phase_place,
              arc=phase_arc)
    gK = Geom(KEY_D_PX, KEY_TEXT_R_PX, phase_bands=(phase_ring != "none"), place=phase_place,
              arc=phase_arc)
    if annulus:
        for a in ("TEXT", "HOLE", "DATA_OUT", "RING_DN", "RING_UP", "RING_ACC", "OUTER", "k"):
            assert abs(getattr(gF, a) - getattr(gK, a)) < 1e-12, f"key Geom differs at {a}"

    fig = go.Figure()
    layout, annotations = {}, []

    # reference band ring: outward along `hi`, back along `lo`, closed
    bt, blo, bhi = data["band_t"], data["band_lo"], data["band_hi"]
    band_theta = np.concatenate([bt, bt[::-1]]) * (360.0 / PERIOD)
    band_r0 = np.concatenate([np.clip(bhi, 0, R_DATA_MAX), np.clip(blo, 0, R_DATA_MAX)[::-1]])

    fs_center, fs_tick = pt_px(FS_CENTER_PT), pt_px(FS_TICK_PT)
    fs_phase = pt_px(FS_PHASE_PT)
    phase_t, ref_Y = data["phase_t"], data["ref_phase_Y"]

    # One opacity scale for every band that is drawn, so a pale band means a
    # genuinely weaker phase programme and not a different normalisation.  With
    # --phase-source rh that is RH's own maximum (what the notebook's
    # `normalize="global"` does); with --phase-source factor it is the maximum
    # over the 21 KD samples, which keeps the 21 sub-panels comparable.
    phase_vmax = (float(np.clip(ref_Y, 0, None).max()) if phase_source == "rh" else
                  max(float(np.clip(p["phase_Y"], 0, None).max()) for p in panels.values()))
    print(f"phase bands: ring={phase_ring} source={phase_source} place={phase_place} "
          f"shared score vmax={phase_vmax:.3f}")

    # The factor polars keep the subplot names polar .. polar21 in factor order
    # (supp/scripts/ccdev_core.py reads them that way); the key, drawn in the
    # first grid slot, is polar22.
    for i, factor in enumerate(factors):
        polar = _axis_names(i + 1)[0]
        pbox = unit_box(i)
        p = panels[factor]
        first = i == 0
        shown = display_name(factor)      # canonical name, everything visible

        # -- cell-cycle phase-score bands (only with --phase-ring all) ---------
        if phase_ring == "all":
            Y = p["phase_Y"] if phase_source == "factor" else ref_Y
            for tr in phase_band_traces(gF, phase_t, Y, phase_vmax, f"{shown} &mdash; "):
                tr.subplot = polar
                fig.add_trace(tr)

        if phase_arc:
            Y = p["phase_Y"] if phase_source == "factor" else ref_Y
            fig.add_trace(phase_arc_trace(gF, phase_t, Y, polar, f"{shown} &mdash; "))

        # -- DE rings (down-regulated innermost, up-regulated next) -----------
        ring_theta = p["de_center"] * (360.0 / PERIOD)
        for values, base, cscale, name, cb_row in (
                (p["de_dn"], gF.RING_DN, DN_CSCALE, "DE down in KD (inner ring)", 1),
                (p["de_up"], gF.RING_UP, UP_CSCALE, "DE up in KD (middle ring)", 2)):
            fig.add_trace(go.Barpolar(
                r=np.full(24, RING_W), base=np.full(24, base), theta=ring_theta,
                width=np.full(24, 360.0 / 24), marker=dict(
                    color=values, colorscale=cscale, cmin=0, cmax=de_vmax,
                    line=dict(width=0), showscale=first,
                    colorbar=_cbar(cb_row, [0, de_vmax // 2, de_vmax])
                    if first else None),
                hovertemplate=(f"{shown} &mdash; {name}<br>"
                               "%{marker.color:,} genes<extra></extra>"),
                subplot=polar, showlegend=False))

        # -- accumulation / depletion ring (outermost) -------------------------
        fig.add_trace(_acc_ring_trace(
            gF, p["acc_center"], p["acc_value"], acc_vmax, polar,
            colorbar=_cbar(3, [-acc_vmax, 0, acc_vmax],
                           [f"−{acc_vmax:g}", "0", f"{acc_vmax:g}"]) if first else None,
            hover_prefix=f"{shown}<br>"))

        # -- RH reference band (fill under the cells) --------------------------
        fig.add_trace(go.Scatterpolar(
            r=band_r0 + gF.HOLE, theta=band_theta, mode="lines", fill="toself",
            fillcolor=COL_BAND, line=dict(width=0), hoverinfo="skip",
            subplot=polar, showlegend=False))

        # -- KD cells, coloured by their own KDE density -----------------------
        fig.add_trace(go.Scatterpolar(
            r=np.clip(p["x_shift"], 0, R_DATA_MAX) + gF.HOLE,
            theta=p["time"] * (360.0 / PERIOD),
            mode="markers",
            marker=dict(size=1.1, color=p["density"], colorscale=DENSITY_CSCALE,
                        cmin=0, cmax=dens_vmax, opacity=0.75, line=dict(width=0),
                        showscale=first,
                        colorbar=_cbar(0, [0, dens_vmax / 2, dens_vmax],
                                       ["0", "", f"{dens_vmax:g}"]) if first else None),
            hovertemplate=(f"{shown}<br>t=%{{customdata[0]:.2f}} h<br>"
                           "X_shift=%{customdata[1]:.2f}<extra></extra>"),
            customdata=np.column_stack([p["time"], p["x_shift"]]),
            subplot=polar, showlegend=False))

        # -- band edges, redrawn over the cells so the reference stays legible --
        for edge in (blo, bhi):
            fig.add_trace(go.Scatterpolar(
                r=np.append(np.clip(edge, 0, R_DATA_MAX), np.clip(edge, 0, R_DATA_MAX)[0]) + gF.HOLE,
                theta=np.append(bt, bt[0]) * (360.0 / PERIOD),
                mode="lines", line=dict(width=0.5, color=COL_BAND_EDGE),
                hoverinfo="skip", subplot=polar, showlegend=False))

        # -- centre label ------------------------------------------------------
        fig.add_trace(go.Scatterpolar(
            r=[0], theta=[0], mode="text",
            text=[f"<b>{shown}</b><br>N: {p['n_cells']:,}"],
            textposition="middle center",
            textfont=dict(size=fs_center, color=COL_TEXT),
            hoverinfo="skip", subplot=polar, showlegend=False))

        # hour labels live on the key panel only -- 21 sets of them collide
        layout[polar] = _polar_axes(gF, dict(x=xdom(pbox[0], pbox[2]), y=ydom(pbox[1], pbox[3])),
                                    showticklabels=False)

    # ---- key: schematic polar with hour labels, top left -----------------------
    polar = _axis_names(len(factors) + 1)[0]
    pbox = key_box()
    # annulus: the phase bands go in first, under everything else in the key
    # (like the Barpolar layers of the factor polars); they stay vector in the
    # hybrid SVG/PDF, because the phase names drawn later come close to them
    if phase_ring != "none" and annulus:
        top = gK.band_radii()[-1]
        assert top[0] + top[1] < gK.DATA_OUT, "phase stack runs into the DE rings"
        assert gK.HOLE + data["band_hi"].max() < gK.BAND0, "phase stack overlaps RH's band"
        for tr in phase_band_traces(gK, phase_t, ref_Y, phase_vmax, "RH &mdash; "):
            tr.subplot, tr.meta = polar, KEEP_VECTOR
            fig.add_trace(tr)
    demo_t = np.arange(24) * 0.25
    demo = np.linspace(0, de_vmax, 24)
    for base, cscale in ((gK.RING_DN, DN_CSCALE), (gK.RING_UP, UP_CSCALE)):
        fig.add_trace(go.Barpolar(
            r=np.full(24, RING_W), base=np.full(24, base),
            theta=demo_t * (360.0 / PERIOD), width=np.full(24, 15.0),
            marker=dict(color=demo, colorscale=cscale, cmin=0, cmax=de_vmax,
                        line=dict(width=0), showscale=False),
            # stays vector in the hybrid SVG/PDF: the phase names drawn later in
            # this polar overlap these rings and must stay on top (build_hybrid)
            meta=KEEP_VECTOR,
            hoverinfo="skip", subplot=polar, showlegend=False))
    # accumulation ring: the full diverging scale, depletion max at 0 h through
    # white at 3 h to accumulation max at 6 h
    acc_demo_t = (np.arange(ACC_SECTORS) + 0.5) * (PERIOD / ACC_SECTORS)
    acc_tr = _acc_ring_trace(gK, acc_demo_t, np.linspace(-acc_vmax, acc_vmax, ACC_SECTORS),
                             acc_vmax, polar, keep_vector=True)
    acc_tr.hoverinfo, acc_tr.hovertemplate = "skip", None
    fig.add_trace(acc_tr)
    fig.add_trace(go.Scatterpolar(
        r=band_r0 + gK.HOLE, theta=band_theta, mode="lines", fill="toself", fillcolor=COL_BAND,
        line=dict(width=0.5, color=COL_BAND_EDGE), hoverinfo="skip",
        subplot=polar, showlegend=False))
    fig.add_trace(go.Scatterpolar(
        r=[0], theta=[0], mode="text", text=["<b>key</b>"],
        textposition="middle center",
        textfont=dict(size=fs_center, color="#555"),
        hoverinfo="skip", subplot=polar, showlegend=False))

    if phase_arc:
        fig.add_trace(phase_arc_trace(gK, phase_t, ref_Y, polar, "RH &mdash; "))

    # -- key: the phase bands plus their legend, the phase names in place ------
    if phase_ring != "none":
        if not annulus:
            for tr in phase_band_traces(gK, phase_t, ref_Y, phase_vmax, "RH &mdash; "):
                tr.subplot = polar
                fig.add_trace(tr)
        # The bands are far too thin to write on, so each phase is named at the
        # angle where its own band is brightest, in its own colour -- which is
        # what ties name to band: annulus, on the inner part of the data annulus
        # (over RH's gray band); outer / inner, in the white gap of the annulus.
        A, _ = ph.band_alpha(ref_Y, phase_vmax)
        pk = ph.peaks(phase_t, A)
        lab_r, lab_sep = ((gK.HOLE + ANNULUS_LABEL_R, ANNULUS_LABEL_MIN_SEP) if annulus else
                          (gK.DATA_OUT - PHASE_LABEL_INSET, PHASE_LABEL_MIN_SEP))
        fig.add_trace(go.Scatterpolar(
            r=np.full(len(ph.CC_PHASES), lab_r),
            theta=spread_angles([pk[n][0] for n in ph.CC_PHASES], min_sep=lab_sep) * (360.0 / PERIOD),
            mode="text", text=[f"<b>{n}</b>" for n in ph.CC_PHASES],
            textposition="middle center",
            textfont=dict(size=fs_phase, color=[ph.CC_COLORS[n] for n in ph.CC_PHASES]),
            hoverinfo="skip", subplot=polar, showlegend=False))
        print("RH phase-score peaks: " + "  ".join(
            f"{n} {pk[n][0]:.2f}h (alpha {pk[n][1]:.2f})" for n in ph.CC_PHASES))
        ph.report_overlap(phase_t, A, "RH")

    if annulus:
        # hour labels as a clock face inside the centre disc, around "key" (outside
        # the ring "0 h" would leave the canvas and "3" would hit the polar below)
        fig.add_trace(go.Scatterpolar(
            r=np.full(int(PERIOD), KEY_HOUR_R_PX / gK.k),
            theta=np.arange(PERIOD) * (360.0 / PERIOD), mode="text",
            text=["0 h"] + [f"{h:g}" for h in range(1, int(PERIOD))],
            textposition="middle center", textfont=dict(size=fs_tick, color="#666"),
            hoverinfo="skip", subplot=polar, showlegend=False))

    layout[polar] = _polar_axes(gK, dict(x=xdom(pbox[0], pbox[2]), y=ydom(pbox[1], pbox[3])),
                                showticklabels=not annulus, fs=fs_tick)

    # colour-bar labels, in ring order (inside to outside)
    for row, text in enumerate((
            "cell density",
            "DE down in KD",
            "DE up in KD",
            f'<span style="color:{COL_DEP}">depletion</span> / '
            f'<span style="color:{COL_ACC}">accumulation</span><br>'
            "KD − RH, h<sup>−1</sup>")):
        annotations.append(_cbar_label(row, text))
        annotations.append(_cbar_qualifier(row, CBAR_QUALIFIERS[row]))
    assert CBAR_X0_PX + CBAR_LEN_PX + CBAR_QUAL_GAP_PX + CBAR_QUAL_W_PX + 2.0 <= B_BOX_PX[0], \
        "colour-bar qualifiers run into panel B's box"

    fig.update_layout(
        width=PANEL_W_PX, height=PANEL_H_PX,
        # frozen: the canvas -> plot-area mapping is then exactly MARGIN, which
        # build_hybrid() relies on (the colour bars sit inside the plot area)
        margin=dict(**MARGIN, autoexpand=False),
        paper_bgcolor="white", plot_bgcolor="white",
        font=dict(family=PLOTLY_FONT, color=COL_TEXT),
        showlegend=False,
        annotations=annotations,
        # where build_assembled_pdf.py drops panel B (layout px, from the top left)
        meta=dict(panel_b_box_px=list(B_BOX_PX), order=order, factor_order=list(factors),
                  factor_order_display=[display_name(f) for f in factors], grid=dict(n_cols=N_COLS, n_rows=N_ROWS,
                                                           polar_d_px=POLAR_D_PX)),
        **layout,
    )
    return fig, factors, dict(dens_vmax=float(dens_vmax), de_vmax=de_vmax,
                              acc_vmax=acc_vmax), (gF, gK)


# ===========================================================================
# hybrid export: dense data layers as raster images, everything else vector
# ===========================================================================
# The all-vector SVG is ~19 MB / ~86k <path>s: ~83k of those are the KD-cell
# markers (one <path> each) and ~1.7k the Barpolar ring / phase-band sectors.
# By default the SVG and PDF are therefore written from a *hybrid* figure
# (`build_hybrid`):
#
#   1. `_data_only_figure` -- the same figure with only one raster group
#      visible ("sectors": every Barpolar; "markers": every Scatterpolar marker
#      cloud) on a transparent background, no text / grid / shapes / bars,
#      exported by kaleido as an RGBA PNG of the whole canvas.
#   2. the vector skeleton -- the same figure with those traces removed and the
#      two PNGs laid over the whole canvas as layout images (layer="above";
#      sectors first, as in the trace order -- the two groups never overlap).
#      Polar backgrounds, angular gridlines, the RH reference-band fills and
#      the centre labels stay vector *under* the images, which is exactly where
#      the original stacking had them (below the sectors / cells); the images'
#      transparent pixels let them through.  The RH band *edges* were drawn
#      over the cells, so they are re-emitted as layout path shapes, which
#      plotly draws above layer="above" images.  The key's schematic DE and
#      accumulation rings and its phase bands (tagged KEEP_VECTOR) stay vector,
#      because the phase names are drawn over / next to them.  Colour bars, annotations and all text are
#      untouched vector.
#
# The figure's margin is frozen at MARGIN (autoexpand=False; the colour bars
# sit inside the plot area), so the canvas -> plot-area mapping is known
# exactly; that is what lets the rasters land on the canvas pixel-for-pixel.
#
# Resolution / size trade-off (measured 2026-10-01): the sectors are flat
# colours with hard edges, so they get 614 dpi (0.42 MB of PNG).  The marker
# clouds are what costs bytes: at 614 dpi they alone are ~3 MB of PNG and push
# the PDF (Chrome re-encodes every image as un-predicted Flate RGB + alpha) to
# ~4.5 MB, larger than the all-vector PDF.  They are therefore rasterised at
# 307 dpi, the resolution of the panel PNG that the assembled figure places
# (~1 MB of PNG); `--marker-scale` overrides it.  Both rasters are lossless
# RGBA: 256-colour palettes would roughly halve the SVG/PDF again, but both
# PIL's octree and a k-means palette shift a few percent of the encoded colours
# by > 8/255 (and remap some pale DE-ring sectors to a visibly wrong colour),
# so they were not used.
#
# The PNG is still written from the all-vector figure (bit-identical to the
# --full-vector output, and what build_assembled_pdf.py places); so are the
# HTML and JSON, which keep the per-cell hover data.  `--full-vector` writes
# the SVG and PDF from the all-vector figure too.
RASTER_SCALES = dict(sectors=6.4,         # 96 * 6.4 = 614 dpi, exactly 2x IMG_SCALE
                     markers=IMG_SCALE)   # 307 dpi, = the panel PNG
_TRANSPARENT = "rgba(0,0,0,0)"


def _raster_group(tr):
    """'sectors' (Barpolar), 'markers' (Scatterpolar marker clouds) or None (vector)."""
    if not _is_raster_trace(tr):
        return None
    return "sectors" if tr.type == "barpolar" else "markers"


def _is_raster_trace(tr):
    """Dense data layers: every Barpolar (DE rings, phase bands, phase arc) and
    every Scatterpolar marker cloud, unless the trace is tagged KEEP_VECTOR."""
    if tr.meta == KEEP_VECTOR:
        return False
    return tr.type == "barpolar" or (tr.type == "scatterpolar" and tr.mode == "markers")


def _is_band_edge(tr):
    """RH reference-band edge lines: unfilled Scatterpolar lines drawn over the cells."""
    return tr.type == "scatterpolar" and tr.mode == "lines" and tr.fill in (None, "none")


def _has_colorbar(tr):
    return bool(tr.marker.showscale)


def _plot_area(fig):
    """`(l, t, w, h)` of the plot area in layout px: the frozen MARGIN."""
    m = fig.layout.margin
    assert m.autoexpand is False, "build_hybrid needs the margin frozen (autoexpand=False)"
    return m.l, m.t, PANEL_W_PX - m.l - m.r, PANEL_H_PX - m.t - m.b


def _frozen_margin(area):
    l, t, w, h = area
    return dict(l=l, r=PANEL_W_PX - l - w, t=t, b=PANEL_H_PX - t - h, autoexpand=False)


def _polar_names(fig):
    return [k for k in fig.layout.to_plotly_json() if re.fullmatch(r"polar\d*", k)]


def _data_only_figure(fig, area, group):
    """Only the raster layers of `group`, on a transparent canvas, plot area frozen."""
    d = go.Figure(fig)
    for tr in d.data:
        if _raster_group(tr) == group:
            tr.marker.showscale = False
        else:
            tr.visible = False
    lay = d.layout
    lay.update(paper_bgcolor=_TRANSPARENT, plot_bgcolor=_TRANSPARENT,
               margin=_frozen_margin(area))
    # plain assignment: update(shapes=[]) merges element-wise and clears nothing
    lay.shapes, lay.annotations = (), ()
    for name in _polar_names(d):
        lay[name].update(bgcolor=_TRANSPARENT,
                         angularaxis=dict(showgrid=False, showticklabels=False, showline=False))
    for name in lay.to_plotly_json():
        if re.fullmatch(r"[xy]axis\d*", name):
            lay[name].update(showgrid=False, showticklabels=False, ticks="", zeroline=False)
    return d


def _polar_to_paper(tr, polar, area):
    """Paper-fraction (x, y) of the points of polar trace `tr`.

    Plotly fits a full-circle polar into its domain as a circle of radius
    min(domain_w, domain_h)/2 px, centred in the domain, with the radial range
    [0, OUTER] mapped linearly onto it; 0 deg at the top, clockwise.
    """
    _, _, w, h = area
    (x0, x1), (y0, y1) = polar.domain.x, polar.domain.y
    radius_px = min((x1 - x0) * w, (y1 - y0) * h) / 2.0
    assert polar.radialaxis.range[0] == 0 and polar.angularaxis.direction == "clockwise" \
        and polar.angularaxis.rotation == 90 and polar.angularaxis.thetaunit == "degrees"
    rho = np.asarray(tr.r, float) / polar.radialaxis.range[1] * radius_px   # px from centre
    th = np.deg2rad(np.asarray(tr.theta, float))
    return ((x0 + x1) / 2.0 + rho * np.sin(th) / w,
            (y0 + y1) / 2.0 + rho * np.cos(th) / h)


def _band_edge_shape(tr, polar, area):
    """A Scatterpolar edge line as an equivalent paper-referenced path shape."""
    px, py = _polar_to_paper(tr, polar, area)
    path = "M" + "L".join(f"{a:.6f},{b:.6f}" for a, b in zip(px, py))
    return dict(type="path", xref="paper", yref="paper", path=path, layer="above",
                line=dict(width=tr.line.width, color=tr.line.color), fillcolor=_TRANSPARENT)


def _hybrid_skeleton(fig):
    """The vector part: raster traces dropped (colour-bar carriers kept, emptied),
    band-edge traces moved out into `edges` as (trace, polar name)."""
    keep, edges = [], []
    for tr in fig.data:
        if _is_raster_trace(tr):
            if _has_colorbar(tr):
                # Keep the trace for its colour bar only.  An empty trace draws
                # no colour bar, so it keeps one point, shrunk to nothing (a
                # zero-thickness sector / a size-0 marker); the bar itself only
                # depends on colorscale, cmin/cmax and the colorbar dict.
                tr = go.Figure(data=[tr]).data[0]
                tr.update(r=[0], theta=[tr.theta[0]], customdata=None, hovertemplate=None,
                          hoverinfo="skip", marker=dict(color=[tr.marker.color[0]]))
                if tr.type == "barpolar":
                    tr.update(base=[tr.base[0]], width=[0])
                else:
                    tr.marker.update(size=0, opacity=0)
                keep.append(tr)
        elif _is_band_edge(tr):
            edges.append((tr, tr.subplot or "polar"))
        else:
            keep.append(tr)
    skel = go.Figure(data=keep, layout=fig.layout)
    return skel, edges


def _render_raster(fig, area, group, scale):
    """kaleido PNG of one raster group -> (png bytes, (w, h) px, (w, h) layout px)."""
    import io
    import plotly.io as pio
    from PIL import Image

    png = pio.to_image(_data_only_figure(fig, area, group), format="png", scale=scale)
    im = Image.open(io.BytesIO(png))
    assert im.mode == "RGBA", f"{group} raster is {im.mode}, expected a transparent RGBA PNG"
    # Chrome floors a fractional device size (624 * 6.4 = 3993.6 -> 3993 px), and
    # what it keeps is the exact top-left part of the canvas, so the image is
    # laid back out at its own pixel size / scale, not at PANEL_W_PX.
    want = (PANEL_W_PX * scale, PANEL_H_PX * scale)
    assert all(0 <= a - n < 1 for n, a in zip(im.size, want)), \
        f"{group} raster is {im.size}, expected {want}"
    buf = io.BytesIO()
    im.save(buf, format="PNG", optimize=True)
    return buf.getvalue(), im.size, (im.size[0] / scale, im.size[1] / scale)


def build_hybrid(fig, scales=None):
    """Return `(hybrid_fig, info)`; see the section comment above."""
    import base64

    scales = {**RASTER_SCALES, **(scales or {})}
    t0 = _time.time()
    skel, edges = _hybrid_skeleton(fig)
    area = _plot_area(skel)
    l, t, w, h = area
    skel.update_layout(margin=_frozen_margin(area))

    info = dict(plot_area=area, rasters={})
    groups = [g for g in ("sectors", "markers") if any(_raster_group(tr) == g for tr in fig.data)]
    for group in groups:                    # sectors first: the original trace order
        png, px, (img_w, img_h) = _render_raster(fig, area, group, scales[group])
        skel.add_layout_image(dict(
            source="data:image/png;base64," + base64.b64encode(png).decode("ascii"),
            xref="paper", yref="paper", x=-l / w, y=1 + t / h,
            sizex=img_w / w, sizey=img_h / h,
            xanchor="left", yanchor="top", sizing="stretch", layer="above", name=group))
        info["rasters"][group] = dict(
            px=px, dpi=round(PX_PER_IN * scales[group]), bytes=len(png),
            traces=sum(_raster_group(tr) == group for tr in fig.data))
    skel.layout.shapes = list(skel.layout.shapes) + [
        _band_edge_shape(tr, skel.layout[n], area) for tr, n in edges]
    info.update(n_edge_shapes=len(edges), seconds=round(_time.time() - t0, 1))
    return skel, info


def build(curves, peaks, hybrid=True):
    """Fig 2A: (all-vector figure, hybrid figure, stats table, computed arrays).

    curves and peaks are the Fig 2B tables of this stage (fig2b.tsv, fig2b_rows.tsv). The hybrid
    figure needs Chrome (kaleido renders its raster layers). With hybrid=False (run.py --no-images)
    it is not made, and the second value is None.
    """
    ROW_ORDER[:] = list(peaks.sort_values("row")["raw_name"])
    data = compute()
    de = compute_de(sorted(data["panels"]))
    acc = load_accumulation(sorted(data["panels"]), curves, peaks)
    for factor, p in data["panels"].items():
        p.update(de[factor])
        p.update(acc[factor])

    fig, factors, scales, geoms = build_figure(data, order="panelb", phase_ring="key",
                                               phase_source="rh", phase_place="annulus",
                                               phase_arc=False)
    vec, hinfo = build_hybrid(fig) if hybrid else (None, None)
    stats = pd.DataFrame([
        # `factor` is the name of factors.csv (what the panel shows). `raw_name` is the name of
        # the data files.
        dict(factor=display_name(f), raw_name=f,
             n_cells=data["panels"][f]["n_cells"],
             median_x_shift=data["panels"][f]["median_shift"],
             q99_x_shift=data["panels"][f]["q99_shift"],
             frac_clipped=data["panels"][f]["frac_clipped"],
             kde_h_r=data["panels"][f]["h_r"],
             kde_density_max=data["panels"][f]["density_max"],
             de_up_total=int(data["panels"][f]["de_up"].sum()),
             de_dn_total=int(data["panels"][f]["de_dn"].sum()),
             de_up_window_max=int(data["panels"][f]["de_up"].max()),
             de_dn_window_max=int(data["panels"][f]["de_dn"].max()),
             de_up_total_padj_only=int(data["panels"][f]["de_up_padj_only"].sum()),
             de_dn_total_padj_only=int(data["panels"][f]["de_dn_padj_only"].sum()))
        for f in factors])
    if hinfo is not None:
        l, t, w, h = hinfo["plot_area"]
        print(f"   pdf: hybrid, plot area l={l:g} t={t:g} w={w:g} h={h:g} px; "
              f"{hinfo['n_edge_shapes']} band edges as shapes; built in {hinfo['seconds']:g}s")
    return fig, vec, stats, data


def print_layout_audit(gF, gK):
    """Radial layout and the print sizes it implies."""
    for name, g in (("factor", gF), ("key", gK)):
        pt = g.k * 0.75                                   # layout px -> print pt
        print(f"   {name} polar ({g.diameter_px:.0f} px, {g.k:.3f} layout px per X_shift unit "
              f"= {pt:.3f} pt, phase bands {'on' if g.phase_bands else 'off'}):")
        print(f"     TEXT={g.TEXT:.2f} HOLE={g.HOLE:.2f} DATA_OUT={g.DATA_OUT:.2f} "
              f"RING_DN={g.RING_DN:.2f} RING_UP={g.RING_UP:.2f} RING_ACC={g.RING_ACC:.2f} "
              f"OUTER={g.OUTER:.2f}")
        print(f"     centre disc radius {g.TEXT * g.k:.1f} px;  data annulus {R_DATA_MAX * pt:.1f} pt;  "
              f"DE ring {RING_W * g.k:.2f} px = {RING_W * pt:.2f} pt (gap {RING_GAP * pt:.2f} pt);  "
              f"acc. ring {ACC_W * g.k:.2f} px = {ACC_W * pt:.2f} pt (gap {ACC_GAP * pt:.2f} pt)" + (
                  f";  phase band ({g.place}) {g.BAND_W * pt:.2f} pt (gap {g.BAND_GAP * pt:.2f} pt)"
                  if g.phase_bands else ""))
    print("     text sizes (pt): " + "  ".join(
        f"{n}={v:g}" for n, v in (("centre", FS_CENTER_PT), ("hour/scale ticks", FS_TICK_PT),
                                  ("key titles", FS_KEY_PT), ("key ticks", FS_CBAR_TICK_PT),
                                  ("phase names", FS_PHASE_PT))))


if __name__ == "__main__":
    main()
