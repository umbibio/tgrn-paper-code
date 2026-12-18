"""Fig 4A (Fig 5B before the v8 manuscript): community timing with the hyperLOPIT and FA enrichment
blocks. The names in the code (build_fig5b, FIG5B_*, the meta key "fig5b") are those of the original.

A copy of the parts of tgrn-figures fig4/scripts/build_profiles.py that the placed panel uses
(the run --fig5b-only --budding-col --fa-enrich --fa-final), see NOTICE. Changes to the copy:

  * The community tables come from assets.py (made again from data/communities) and not from
    fig4/assets/. The upstream check of the hyperLOPIT block reads data/communities.
  * The FA enrichment comes from stage 17e (community_compositions_fa_enrichment.tsv). Its P and q
    values are computed again from k, n, K and N, as the original test did (load_fa_enrichment).
  * The FA variant draws no "% annotated" values, so the two tables of these values are not read.
  * The figure is written with common.export_plotly, the plotted values are returned as tables.
  * The paths in the figure metadata name the repository files.
"""
import math
import os

import pandas as pd
import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from reportlab.pdfbase.pdfmetrics import stringWidth
from scipy.stats import hypergeom

import assets as A
from common import DATA, ROOT, export_plotly
from legacy_csv import read_csv
from fig_fonts import PLOTLY_FONT, RL_FONT, register_reportlab, ttf_path  # noqa: F401  Arial
import fig4_layout as L1  # noqa: E402  one-page Figure 4 geometry (panel B = A_W x TOP_H)
register_reportlab()                     # stringWidth(..., RL_FONT / "Arial-Bold") = Arial metrics

ARM = "rea"
CYCLE = 6.0

# ---- Task: "prop"/"prop_vote" x-axis window ---------------------------------
# The prop/prop_vote family (main-panel A and its 1page/print siblings) show a
# 3h-15h continuous window instead of the legacy 0-12h ("two consecutive 6 h
# cycles") window: 3-6h (second half of a cycle), 0-6h (one full cycle), then
# 0-3h of the next (first half of a cycle) -- still a 12h-wide window, just
# shifted by half a cycle so it is centred on one complete, unbroken cycle.
# localization/go_grid keep the original [0, 2*CYCLE] window untouched (see
# `build_main_traces`'s `x_window=None` default and `build_variant`'s
# `annex_key == "prop"` gate).
PROP_WIN_LO = 3.0
PROP_WIN_HI = 15.0
# Every interval/marker is periodic with period CYCLE (6h); these are the
# candidate shifts checked when tiling a true (0-6h) time into the window
# above -- t-6, t, t+6, t+12, per the task -- which is enough to cover any
# window of width <= 2*CYCLE placed anywhere along the (indefinitely
# repeating) 6h cycle.
TILE_OFFSETS = (-6.0, 0.0, 6.0, 12.0)
REG_FDR_THRESHOLD = 1e-10    # trying a much stricter cutoff than the 0.05 significance call to de-clutter the overlay
REG_VOTE_THRESHOLD = 0.70    # "vote" regulation-marker mode: fraction of significant regulators (at REG_FDR_THRESHOLD)


def pt_px(points):
    """Plotly layout-px value that prints at `points` pt (1 px = 0.75 pt)."""
    return round(points * 4.0 / 3.0, 2)


# Task 3: compact-legend display-name overrides, used only for the "prop" annex
# variants -- the detail dropped here (e.g. "(significant timepoints)") moves to
# the caption instead. Applied via `display_trace()` below, which returns a copy
# rather than mutating the trace, because `main_traces` (Rise/Fall/Peak/
# Activation/Repression/Mixed) is a single list of trace objects shared across
# every build_variant() call for a given reg_mode, including the legacy
# localization variants, which must render byte-for-byte unchanged.
COMPACT_LEGEND_NAMES = {
    "Activation<br>(significant timepoints)": "Activation",
    "Repression<br>(significant timepoints)": "Repression",
    "Mixed / conflicting<br>regulation": "Mixed",
}


def display_trace(tr, name_map):
    """Return `tr` unchanged, or a fresh copy with its legend `name` remapped
    per `name_map` -- never mutates `tr` itself (see COMPACT_LEGEND_NAMES)."""
    new_name = name_map.get(getattr(tr, "name", None))
    if new_name is None:
        return tr
    return tr.__class__({**tr.to_plotly_json(), "name": new_name})
IMG_SCALE = 3.2              # 96 px/in * 3.2 = 307 dpi (>= the 300 dpi minimum)
ONEPAGE_SIZES = dict(edge=3.0, peak=2.6, reg_lo=1.8, reg_hi=3.4)  # markers rescaled to the ~3.4 px row pitch
FS_AXIS_TITLE_PT = 7.0
FS_TICK_PT = 7.0             # timeline hour labels
FS_ANNEX_PT = 6.0            # densest label class: 15-53 rotated annex column headers
FS_LEGEND_PT_COMPACT = 6.0   # Task 3: "prop" annex variants only, at the 6 pt / 8 px floor,
                              # so the (narrower) short-label legend packs into fewer rows

# ---- palette (dataviz skill: sequential blue ramp) ----
COL_OFF = "#f4f1ea"          # near-surface, warm neutral background ("off")
COL_ON_DIM = "#a9ded0"       # sequential teal ramp, light step - duplicate-cycle context, dimmed
COL_ON_MAIN = "#0f6e5c"      # sequential teal ramp, dark step - the single highlighted "on" block per community
COL_GRID = "#e4e0d5"
COL_TEXT = "#0b0b0b"
COL_TEXT_SEC = "#52514e"
COL_SEAM = "#8a5a00"
# Shared DE palette "P1" (ColorBrewer; chosen 2026-10-01 for all differential-expression
# visuals). LEGACY_REG_COLORS = True restores the previous violet/red markers.
LEGACY_REG_COLORS = False
COL_ACT = "#4a3aa7" if LEGACY_REG_COLORS else "#2171b5"   # top-regulator hit, activation
COL_REP = "#e34948" if LEGACY_REG_COLORS else "#cb181d"   # top-regulator hit, repression
COL_MIX = "#eda100"          # categorical slot 4 (yellow) - conflicting (both modes significant at that time); "legacy" reg_mode only
COL_PROP = "#0f6e5c"         # sequential teal (same hue as COL_ON_MAIN) - CC membership-proportion dots


def wrap_intervals(rise, fall):
    if rise <= fall:
        return [(rise, fall)]
    else:
        return [(rise, CYCLE), (0.0, fall)]


def centered_interval(rise, fall):
    """Single continuous on-interval, anchored to the first 0-6h cycle unless it
    genuinely wraps past the 0/6h boundary (rise > fall)."""
    if rise <= fall:
        return (rise, fall)
    else:
        return (rise, fall + CYCLE)


def load_row_order():
    timing = A.community_timing()
    timing = timing[timing["clustering"] == ARM].copy()
    timing = timing.sort_values(["expr_rise_time", "cluster_id"]).reset_index(drop=True)
    return timing


def compute_row_cycle(timing):
    """Row cycling: rotate the (already rise-time-sorted, cyclic) community
    rows so that the top row is the first community, walking the cyclic
    rise-time sequence, whose *peak* has wrapped past the 6h/0h seam into the
    next cycle -- i.e. the cascade should visibly restart from a fresh peak,
    not from a rise that is merely late in the old cycle.

    `timing` is already sorted ascending by expr_rise_time (`load_row_order`).
    A community's peak has wrapped when expr_peak_time < expr_rise_time: since
    both are true clock times in [0, 6) and peak always follows rise within a
    community's own cycle, peak < rise is only possible when the *stored*
    peak value has already rolled over 6h back to a small number (i.e. the
    real, continuous peak is `expr_peak_time + 6`). Walking back from the last
    row while that condition holds finds the contiguous trailing block of
    peak-wrapped communities (23 of 108 for the current REA timing -- checked:
    the condition never fires in isolation earlier in the sort, so walking
    from the end and filtering peak<rise globally agree here, but walking
    from the end is kept for robustness, matching the previous rise>fall
    approach this replaces).

    This trailing peak-wrapped block is a *subset* of the (larger) trailing
    block whose on-interval wraps the seam (expr_rise_time > expr_fall_time):
    some late risers have already-wrapped fall times but a peak that is still
    shy of 6h (e.g. rise ~5.50h, peak ~5.93h, fall ~1.50h -- its on-interval
    wraps, but its peak has not). Those rows are late risers whose cascade
    visually finishes the *old* cycle, so they stay at the bottom, right after
    the latest risers, instead of leading the new one.

    Returns cut (the rise-time threshold, hours, of the first row moved to the
    top), idx (its position in the original sort), n_moved (rows moved to the
    top) and order (the rotated cluster_id list: rows at/after the cut, in
    rise-time order, followed by the remaining rows, still in rise-time
    order) -- "ordered by rise time, just starting from the cut". `cut` is
    reported for context (it names the split point) but is NOT applied to any
    plotted time coordinate: rise/fall/peak and the regulation-overlay
    timepoints are always plotted at their true times (see
    `build_main_traces`), so only the row order changes -- the drawn cascade
    restarts from `cut` at the top row rather than continuing smoothly
    through it."""
    rise = timing["expr_rise_time"].to_numpy()
    peak = timing["expr_peak_time"].to_numpy()
    wraps = peak < rise
    n = len(rise)
    i = n - 1
    while i >= 0 and wraps[i]:
        i -= 1
    idx = i + 1
    cut = float(rise[idx])
    order = timing["cluster_id"].tolist()
    return dict(cut=cut, idx=idx, n_moved=n - idx, order=order[idx:] + order[:idx])


def load_regulation_overlay(order, fdr_threshold=REG_FDR_THRESHOLD):
    """Per community, one marker per significant time_h (collapsing across the up-to-21
    factors tested at that time): conflicting when both modes are significant at that time,
    otherwise the single mode present; sized later by that time's most significant fdr."""
    reg = A.community_regulation_timed()
    reg = reg[(reg["clustering"] == ARM) & (reg["fdr"] < fdr_threshold)].copy()
    overlay = {cid: [] for cid in order}
    for cid, sub in reg.groupby("cluster_id"):
        if cid not in overlay:
            continue
        for t, g in sub.groupby("time_h"):
            modes = set(g["mode"])
            top = g.loc[g["fdr"].idxmin()]
            overlay[cid].append(dict(time_h=float(t), mode=top["mode"], factor=top["factor"],
                                      fdr=float(top["fdr"]), conflict=len(modes) == 2))
    return overlay


def _vote_decision(n_act, n_rep, threshold):
    """Shared by `load_regulation_overlay_vote` and `reg_battery_counts` (the
    regulation-overlay preview battery) so the plotted markers and the
    reported counts always agree. Activation if `n_act` is a large-enough
    share of the total vote, Repression if `n_rep` is; otherwise dropped.
    At threshold=0.50 the comparison is strict (> 50%) so an exact 50/50
    split -- a real tie, not "either side wins" -- is dropped rather than
    arbitrarily assigned to Activation; at any other threshold >= and > agree
    (frac_act and frac_rep can't both be >= a threshold above 0.5, since
    they sum to 1)."""
    n_tot = n_act + n_rep
    if n_tot == 0:
        return None
    frac_act, frac_rep = n_act / n_tot, n_rep / n_tot
    beats = (lambda x: x > threshold) if threshold == 0.5 else (lambda x: x >= threshold)
    if beats(frac_act):
        return "activation"
    if beats(frac_rep):
        return "repression"
    return None


def load_regulation_overlay_vote(order, threshold=REG_VOTE_THRESHOLD, fdr_threshold=REG_FDR_THRESHOLD):
    """Per community, one marker per time_h with >=1 significant regulator (same
    significance cut as the legacy overlay: fdr < `fdr_threshold`), decided by a
    vote across all regulators significant for that community at that time (each
    significant (factor, mode) row counts as one vote) via `_vote_decision`:
    Activation/Repression when one mode clears `threshold` of the vote,
    otherwise dropped (no marker) instead of a "mixed" symbol."""
    reg = A.community_regulation_timed()
    reg = reg[(reg["clustering"] == ARM) & (reg["fdr"] < fdr_threshold)].copy()
    overlay = {cid: [] for cid in order}
    for cid, sub in reg.groupby("cluster_id"):
        if cid not in overlay:
            continue
        for t, g in sub.groupby("time_h"):
            n_act = int((g["mode"] == "activation").sum())
            n_rep = int((g["mode"] == "repression").sum())
            mode = _vote_decision(n_act, n_rep, threshold)
            if mode is None:
                continue  # dropped: no marker
            agreeing = g[g["mode"] == mode]
            top = agreeing.loc[agreeing["fdr"].idxmin()]
            overlay[cid].append(dict(time_h=float(t), mode=mode, factor=top["factor"],
                                      fdr=float(top["fdr"]), n_agree=int(max(n_act, n_rep)),
                                      n_total=n_act + n_rep))
    return overlay


def regulation_marker_size(fdr, lo=2.0, hi=4.3):
    # rescaled with the row pitch (~4.7 px/row) so the overlay still fits inside one row
    nlog = min(-np.log10(max(fdr, 1e-50)), 50.0)
    return float(np.interp(nlog, [-np.log10(0.05), 50.0], [lo, hi]))


def build_main_traces(timing, order, reg_mode="legacy", sizes=None,
                       vote_threshold=REG_VOTE_THRESHOLD, fdr_threshold=REG_FDR_THRESHOLD,
                       x_window=None):
    """`sizes` (e.g. ONEPAGE_SIZES) overrides the rise/fall/peak/regulation
    marker sizes; None keeps the original ones used by every older variant.

    `vote_threshold`/`fdr_threshold` (regulation-overlay preview battery):
    override REG_VOTE_THRESHOLD/REG_FDR_THRESHOLD for this call only, so a
    battery of previews can be built without touching the module constants
    (which stay the real default, 0.70/1e-10, for every other caller).
    `vote_threshold` only affects `reg_mode="vote"`; `fdr_threshold` affects
    both reg_mode branches' significance cut.

    Row cycling (`order`, from `compute_row_cycle`) only changes which row
    each community is drawn on -- every time coordinate (rise/fall/peak and
    the regulation-overlay timepoints) is always plotted at its true value,
    never shifted by the row-cycling cut. Hover text reports the same true
    time that's drawn.

    `x_window` (prop/prop_vote only -- localization/go_grid never pass this,
    so they keep running the original `x_window=None` branch below,
    byte-for-byte unchanged): a `(lo, hi)` pair, 12h wide, that replaces the
    legacy `[0, 2*CYCLE]` ("two consecutive 6h cycles") window with an
    arbitrary 12h-wide slice of the indefinitely-repeating 6h cycle (Task:
    the panel now shows `PROP_WIN_LO`-`PROP_WIN_HI`, i.e. 3h-15h). Every
    interval/marker is tiled across `TILE_OFFSETS` (t-6, t, t+6, t+12) and
    clipped to `[lo, hi]`, so everything that falls inside the window is
    drawn and nothing outside it is. The single highlighted ("dark") on-
    interval copy is placed at whichever tiled offset puts its PEAK inside
    the central cycle [CYCLE, 2*CYCLE) = [6, 12) -- peak-anchored, not
    "nearest the window centre": the latter flips inconsistently for the
    longest-duration rows (their interval's own midpoint can sit closer to
    6 than to 9 even though their peak has already wrapped into the [6,12)
    cycle like every neighbouring row's), which broke the row-to-row cascade
    at the bottom of the order. The Peak marker (drawn once per row, unlike
    Rise/Fall and the regulation markers, which are drawn at every tiled
    copy in the window) moves with it, so it always sits on the highlighted
    block, inside [6, 12)."""
    sz = dict(edge=3.4, peak=3.0, reg_lo=2.0, reg_hi=4.3)
    sz.update(sizes or {})
    n = len(order)
    rows = []
    for cid in order:
        t = timing.loc[timing["cluster_id"] == cid].iloc[0]
        rise = t["expr_rise_time"]
        fall = t["expr_fall_time"]
        peak = t["expr_peak_time"]
        if x_window is None:
            main_iv = centered_interval(rise, fall)
            if rise <= fall:
                peak_x = peak
            else:
                peak_x = peak if peak >= rise else peak + CYCLE
            dim_ivs = wrap_intervals(rise, fall)
            dim_tiled = [(a, b, a, b) for a, b in dim_ivs] + \
                        [(a + CYCLE, b + CYCLE, a + CYCLE, b + CYCLE) for a, b in dim_ivs]
        else:
            lo, hi = x_window
            base_a, base_b = centered_interval(rise, fall)   # single continuous (a, b), b - a = on-duration
            peak_canonical = peak if (rise <= fall or peak >= rise) else peak + CYCLE
            # Peak-anchored placement: choose the tile offset that puts the PEAK's copy
            # inside the central cycle [CYCLE, 2*CYCLE) = [6, 12), and highlight the
            # on-interval containing that peak copy. `peak_canonical` is always within
            # [base_a, base_b) subset [0, 2*CYCLE), so exactly one of k=0/k=CYCLE lands
            # it in [CYCLE, 2*CYCLE) -- this replaces the old "nearest window centre"
            # rule, which flipped inconsistently for the longest-duration bottom rows
            # (their midpoint could sit closer to 6 than to 9 even though their peak,
            # like every other bottom row's, had already wrapped into the [6,12) cycle),
            # breaking the row-to-row cascade right at the bottom of the order.
            k_main = 0.0 if peak_canonical >= CYCLE else CYCLE
            main_iv = (base_a + k_main, base_b + k_main)
            peak_x = peak_canonical + k_main
            assert lo <= main_iv[0] and main_iv[1] <= hi, (
                f"{cid}: peak-anchored on-interval ({main_iv[0]:.3f}, {main_iv[1]:.3f}) "
                f"is not fully inside window {x_window}")
            dim_tiled = []
            for k in TILE_OFFSETS:
                true_a, true_b = base_a + k, base_b + k
                draw_a, draw_b = max(true_a, lo), min(true_b, hi)
                if draw_b > draw_a:
                    dim_tiled.append((draw_a, draw_b, true_a, true_b))
        rows.append(dict(cluster_id=cid, rise=rise, fall=fall, peak=peak,
                          main_iv=main_iv, peak_x=peak_x, dim_tiled=dim_tiled))

    x_lo, x_hi = x_window if x_window is not None else (0.0, 2 * CYCLE)

    traces = []
    traces.append(go.Bar(
        x=[x_hi - x_lo] * n, y=list(range(n)), base=[x_lo] * n, orientation="h", width=0.9,
        marker=dict(color=COL_OFF, line=dict(width=0)), hoverinfo="skip", showlegend=False,
    ))

    dim_base, dim_w, dim_y, dim_hover = [], [], [], []
    for i, r in enumerate(rows):
        for draw_a, draw_b, true_a, true_b in r["dim_tiled"]:
            dim_base.append(draw_a); dim_w.append(draw_b - draw_a); dim_y.append(i)
            dim_hover.append(f"{r['cluster_id']} (duplicate cycle)<br>on {true_a % CYCLE:.2f}–{true_b % CYCLE if true_b % CYCLE else CYCLE:.2f} h")
    traces.append(go.Bar(
        x=dim_w, y=dim_y, base=dim_base, orientation="h", width=0.9,
        marker=dict(color=COL_ON_DIM, line=dict(width=0)), opacity=0.9,
        hovertext=dim_hover, hoverinfo="text", showlegend=False,
    ))

    main_base = [r["main_iv"][0] for r in rows]
    main_w = [r["main_iv"][1] - r["main_iv"][0] for r in rows]
    main_hover = [
        f"{r['cluster_id']}<br>rise t = {r['rise']:.2f} h<br>peak t = {r['peak']:.2f} h"
        f"<br>fall t = {r['fall']:.2f} h<br>on-duration = {(r['main_iv'][1]-r['main_iv'][0]):.2f} h"
        for r in rows
    ]
    traces.append(go.Bar(
        x=main_w, y=list(range(n)), base=main_base, orientation="h", width=0.9,
        marker=dict(color=COL_ON_MAIN, line=dict(width=0.5, color=COL_ON_MAIN)),
        hovertext=main_hover, hoverinfo="text", showlegend=False,
    ))

    rise_x, rise_y, fall_x, fall_y, peak_x, peak_y = [], [], [], [], [], []
    hover_rise, hover_fall, hover_peak = [], [], []

    if x_window is None:
        dual = lambda v: v + CYCLE if v < CYCLE else v - CYCLE  # the same clock time's occurrence in the other 6h cycle
        for i, r in enumerate(rows):
            a, b = r["main_iv"]
            rise_x += [a, dual(a)]; rise_y += [i, i]
            fall_x += [b, dual(b)]; fall_y += [i, i]
            peak_x.append(r["peak_x"]); peak_y.append(i)
            hover_rise += [f"{r['cluster_id']}<br>rise t = {r['rise']:.2f} h"] * 2
            hover_fall += [f"{r['cluster_id']}<br>fall t = {r['fall']:.2f} h"] * 2
            hover_peak.append(f"{r['cluster_id']}<br>peak t = {r['peak']:.2f} h")
    else:
        lo, hi = x_window
        tile_pts = lambda v: [v + k for k in TILE_OFFSETS if lo <= v + k <= hi]
        for i, r in enumerate(rows):
            for x in tile_pts(r["rise"]):
                rise_x.append(x); rise_y.append(i)
                hover_rise.append(f"{r['cluster_id']}<br>rise t = {r['rise']:.2f} h")
            for x in tile_pts(r["fall"]):
                fall_x.append(x); fall_y.append(i)
                hover_fall.append(f"{r['cluster_id']}<br>fall t = {r['fall']:.2f} h")
            peak_x.append(r["peak_x"]); peak_y.append(i)   # single copy, on the highlighted block -- see docstring
            hover_peak.append(f"{r['cluster_id']}<br>peak t = {r['peak']:.2f} h")

    traces.append(go.Scatter(x=rise_x, y=rise_y, mode="markers", name="Rise",
                              marker=dict(symbol="triangle-right", size=sz["edge"], color=COL_ON_MAIN,
                                          line=dict(width=0.4, color="white")),
                              hovertext=hover_rise, hoverinfo="text"))
    traces.append(go.Scatter(x=fall_x, y=fall_y, mode="markers", name="Fall",
                              marker=dict(symbol="triangle-left", size=sz["edge"], color=COL_ON_MAIN,
                                          line=dict(width=0.4, color="white")),
                              hovertext=hover_fall, hoverinfo="text"))
    traces.append(go.Scatter(x=peak_x, y=peak_y, mode="markers", name="Peak",
                              marker=dict(symbol="circle", size=sz["peak"], color="#0b0b0b",
                                          line=dict(width=0.4, color="white")),
                              hovertext=hover_peak, hoverinfo="text"))

    act_x, act_y, act_s, act_hover = [], [], [], []
    rep_x, rep_y, rep_s, rep_hover = [], [], [], []

    if x_window is None:
        dual = lambda v: v + CYCLE if v < CYCLE else v - CYCLE
        reg_xs_for = lambda t_x: [t_x, dual(t_x)]
    else:
        lo, hi = x_window
        reg_xs_for = lambda t_x: [t_x + k for k in TILE_OFFSETS if lo <= t_x + k <= hi]

    if reg_mode == "legacy":
        reg = load_regulation_overlay(order, fdr_threshold=fdr_threshold)
        mix_x, mix_y, mix_s, mix_hover = [], [], [], []
        for i, r in enumerate(rows):
            wrapped = r["rise"] > r["fall"]
            for hit in reg.get(r["cluster_id"], []):
                t = hit["time_h"]
                t_x = (t if t >= r["rise"] else t + CYCLE) if wrapped else t
                size = regulation_marker_size(hit["fdr"], sz["reg_lo"], sz["reg_hi"])
                hover = (f"{r['cluster_id']}<br>top regulator: {hit['factor']}<br>mode: {hit['mode']}"
                         f"<br>t = {t:.2f} h<br>fdr = {hit['fdr']:.2e}"
                         + ("<br>(conflicting: opposite mode also significant at this time)" if hit["conflict"] else ""))
                xs = reg_xs_for(t_x)
                if hit["conflict"]:
                    mix_x += xs; mix_y += [i] * len(xs); mix_s += [size] * len(xs); mix_hover += [hover] * len(xs)
                elif hit["mode"] == "activation":
                    act_x += xs; act_y += [i] * len(xs); act_s += [size] * len(xs); act_hover += [hover] * len(xs)
                else:
                    rep_x += xs; rep_y += [i] * len(xs); rep_s += [size] * len(xs); rep_hover += [hover] * len(xs)
    elif reg_mode == "vote":
        reg = load_regulation_overlay_vote(order, threshold=vote_threshold, fdr_threshold=fdr_threshold)
        cmp_word = ">" if vote_threshold == 0.5 else "≥"  # strict at 0.50 -- see `_vote_decision`
        for i, r in enumerate(rows):
            wrapped = r["rise"] > r["fall"]
            for hit in reg.get(r["cluster_id"], []):
                t = hit["time_h"]
                t_x = (t if t >= r["rise"] else t + CYCLE) if wrapped else t
                size = regulation_marker_size(hit["fdr"], sz["reg_lo"], sz["reg_hi"])
                hover = (f"{r['cluster_id']}<br>top regulator: {hit['factor']}<br>mode: {hit['mode']}"
                         f"<br>t = {t:.2f} h<br>fdr = {hit['fdr']:.2e}"
                         f"<br>vote: {hit['n_agree']}/{hit['n_total']} significant regulators agree"
                         f" ({cmp_word}{vote_threshold:.0%} required)")
                xs = reg_xs_for(t_x)
                if hit["mode"] == "activation":
                    act_x += xs; act_y += [i] * len(xs); act_s += [size] * len(xs); act_hover += [hover] * len(xs)
                else:
                    rep_x += xs; rep_y += [i] * len(xs); rep_s += [size] * len(xs); rep_hover += [hover] * len(xs)
    else:
        raise ValueError(f"unknown reg_mode {reg_mode!r}")

    traces.append(go.Scatter(x=act_x, y=act_y, mode="markers", name="Activation<br>(significant timepoints)",
                              marker=dict(symbol="triangle-up", size=act_s, color=COL_ACT,
                                          line=dict(width=0.4, color="white")),
                              hovertext=act_hover, hoverinfo="text"))
    traces.append(go.Scatter(x=rep_x, y=rep_y, mode="markers", name="Repression<br>(significant timepoints)",
                              marker=dict(symbol="triangle-down", size=rep_s, color=COL_REP,
                                          line=dict(width=0.4, color="white")),
                              hovertext=rep_hover, hoverinfo="text"))
    if reg_mode == "legacy":
        traces.append(go.Scatter(x=mix_x, y=mix_y, mode="markers", name="Mixed / conflicting<br>regulation",
                                  marker=dict(symbol="diamond", size=mix_s, color=COL_MIX,
                                              line=dict(width=0.4, color=COL_TEXT)),
                                  hovertext=mix_hover, hoverinfo="text"))
    return traces, rows


# CC column cascade -- see `cc_column_order()`.
EDGE_FRAC = 0.15        # "top"/"bottom" window, as a fraction of the 108 rows, used to detect
                         # columns split across both ends of the row-cycled order
EDGE_SPLIT_MIN = 0.20   # a column counts as "split" when at least this fraction of its total


# ===========================================================================
# Figure 5 B (2026-10-22; Figure 4 renumbered as Figure 5, folder kept as fig4/):
# the one-page timeline (same rows, markers and 3-15 h window as build_onepage),
# with
#   * a cell-cycle phase strip along the TOP of the timeline (house phase colors
#     and RH boundaries, tiled over the 3-15 h window), and
#   * a hyperLOPIT compartment-ENRICHMENT heat map on the RIGHT of the timeline
#     (replacing the left cellular-component membership annex): gray ramp of
#     -log10 q, capped at FIG5B_Q_CAP, blank where q >= 0.05, followed by a
#     functional-annotation block (teal; see build_fig5b below).
# Written as fig4_community_profiles_enrich_1page.*; the prop_vote_1page files
# (still read by supp/community-composition-tightness) are not touched.
# ===========================================================================
FIG5B_BASE = f"fig4_community_profiles_enrich{L1.SUFFIX}"
# house phase palette and RH phase boundaries (h) -- fig1/scripts/build_panels.py
# PHASE_COL / PHASES5, also fig3/scripts/build_cnr_de_overlap.py PHASE_SETS["5"]
PHASE_COL = {"G1a": "#4a3aa7", "G1b": "#2a78d6", "S": "#1baf7a", "M": "#eda100", "C": "#e34948"}
PHASES5 = [("G1a", 0.0, 1.6), ("G1b", 1.6, 3.7), ("S", 3.7, 4.9), ("M", 4.9, 5.6), ("C", 5.6, 6.0)]
FIG5B_STRIP_GAP_PX = 3.0      # timeline top -> strip bottom
FIG5B_STRIP_H_PX = 5.0
FIG5B_STRIP_LABEL_PX = 6.5    # strip top -> label centre
# enrichment heat map
FIG5B_Q_ALPHA = 0.05
FIG5B_Q_CAP = 10.0            # -log10 q capped at 10 (q <= 1e-10 all draw darkest)
FIG5B_L_LIGHT, FIG5B_L_DARK = 84.0, 12.0   # CIE L* of the gray ramp at -log10(0.05) and at the cap
FIG5B_MARGIN_B = 58           # tick labels / axis title + heat key (2 rows) + marker key
SOURCE_LOC_FULL = DATA / "communities" / "communities_localization.csv"


def gray_from_lstar(L):
    """sRGB hex of the neutral gray with CIE lightness L* (D65)."""
    Y = ((L + 16.0) / 116.0) ** 3 if L > 8.0 else L / 903.3
    c = 12.92 * Y if Y <= 0.0031308 else 1.055 * Y ** (1 / 2.4) - 0.055
    v = int(round(255 * min(max(c, 0.0), 1.0)))
    return f"#{v:02x}{v:02x}{v:02x}"


def heat_color(score):
    """Gray ramp for a -log10 q score >= -log10(alpha); linear in L*."""
    lo = -math.log10(FIG5B_Q_ALPHA)
    t = (min(score, FIG5B_Q_CAP) - lo) / (FIG5B_Q_CAP - lo)
    return gray_from_lstar(FIG5B_L_LIGHT + (FIG5B_L_DARK - FIG5B_L_LIGHT) * max(0.0, min(1.0, t)))


def load_enrichment_matrix(order):
    """Significant compartment enrichment of the REA communities
    (fig4/assets/community_compartment_enrichment.csv, clustering == "rea";
    hypergeometric vs the 4,713 network genes, TAGM probability >= 0.5, BH q
    within the compartment level).  The asset holds only q < 0.05 rows, so it is
    checked against the full upstream table (all 108 communities x 17
    compartments tested) when that is readable: same 38 significant cells, same
    k / fold / q.  Columns = compartments with >= 1 significant community,
    ordered like the old annex cascade (see `enrich_column_order`)."""
    a = A.community_compartment_enrichment()
    a = a[a["clustering"] == ARM].copy()
    assert a["q"].lt(FIG5B_Q_ALPHA).all() and set(a["cluster_id"]) <= set(order)
    if os.path.exists(SOURCE_LOC_FULL):
        s = read_csv(SOURCE_LOC_FULL)
        s = s[s["level"] == "compartment"]
        assert s["cluster_id"].nunique() == len(order) == 108 and set(s["cluster_id"]) == set(order)
        assert s.groupby("cluster_id").size().eq(s["category"].nunique()).all()   # every community x compartment tested
        sig = s[s["q_level"] < FIG5B_Q_ALPHA].set_index(["cluster_id", "category"]).sort_index()
        aa = a.set_index(["cluster_id", "compartment"]).sort_index()
        assert list(sig.index) == list(aa.index), "asset != upstream significant set"
        assert np.allclose(sig["q_level"], aa["q"]) and (sig["k"].values == aa["k"].values).all()
        print(f"  [fig5b] enrichment asset == upstream q<0.05 set ({len(aa)} heatmap tiles; "
              f"{s['category'].nunique()} compartments x {s['cluster_id'].nunique()} communities tested)")
    a["score"] = -np.log10(a["q"])
    columns, split_cols = enrich_column_order(order, a)
    return a, columns, split_cols


def enrich_column_order(order, a):
    """Columns cascade with the rows: score = mean row index of a compartment's
    significant communities weighted by capped -log10 q; compartments split
    across the two open ends of the row-cycled order (>= EDGE_SPLIT_MIN of their
    weight in both the top and bottom EDGE_FRAC rows -- microneme, rea013 at the
    top and rea006 at the bottom) are appended last, as in `cc_column_order`."""
    n = len(order)
    rank = {cid: i for i, cid in enumerate(order)}
    d = a.assign(row=a["cluster_id"].map(rank), w=np.minimum(a["score"], FIG5B_Q_CAP))
    score = d.groupby("compartment").apply(lambda g: np.average(g["row"], weights=g["w"]), include_groups=False)
    edge = n * EDGE_FRAC

    def split_frac(g):
        return min(g.loc[g["row"] < edge, "w"].sum(), g.loc[g["row"] >= n - edge, "w"].sum()) / g["w"].sum()
    split = d.groupby("compartment").apply(split_frac, include_groups=False)
    split_cols = sorted(split[split >= EDGE_SPLIT_MIN].index)
    main = score.drop(index=split_cols).reset_index(name="s").sort_values(["s", "compartment"])
    tail = score.loc[split_cols].reset_index(name="s").sort_values(["s", "compartment"])
    return list(main["compartment"]) + list(tail["compartment"]), split_cols


def phase_segments(lo, hi):
    """(phase, x0, x1) tiles of the 6 h phase cycle over the window [lo, hi]."""
    segs = []
    for k in np.arange(math.floor(lo / CYCLE) * CYCLE, hi, CYCLE):
        for p, a, b in PHASES5:
            x0, x1 = max(a + k, lo), min(b + k, hi)
            if x1 > x0:
                segs.append((p, x0, x1))
    segs.sort(key=lambda s: s[1])
    assert abs(segs[0][1] - lo) < 1e-9 and abs(segs[-1][2] - hi) < 1e-9
    assert all(abs(s[2] - t[1]) < 1e-9 for s, t in zip(segs, segs[1:])), "phase strip has gaps"
    return segs


# ===========================================================================
# Figure 5 B, "V3 two blocks" (adopted 2026-10-22 from the _trial8 page, which
# took it from planning/fig5b_annotation_overlay_2026-10-22, mockups.py V3):
# the gray hyperLOPIT enrichment block plus, right of a thin divider, a teal
# block with the functional-annotation proportions
# (fig4/assets/community_cc_membership_proportions.csv, percent_resolved,
# clustering "rea") for the 8 hyperLOPIT compartments whose GO cellular-
# component term maps cleanly or partially (mapping in
# planning/.../mapping_compartment_go_terms.csv), in the gray block's column
# order.  Panel = fig4_layout.A_W x B5_H; the timeline is 8 px/h
# (fig4_layout.B5_V3_*), column headers are 5 pt, the phase labels 5 pt (so
# "M" fits next to "G1a" at 8 px/h).  Written as FIG5B_BASE.*
# (fig4_community_profiles_enrich_1page).
# ===========================================================================
# hyperLOPIT compartment -> annotation bucket (GO CC term) drawn in its column
FIG5B_ANN_BUCKET = {
    "dense granule": "dense granule",          # GO:0020026
    "ribosome": "ribosome",                    # GO:0005840
    "proteasome": "proteasome",                # GO:0019773 -> GO:0005839 (partial)
    "rhoptry": "rhoptry",                      # GO:0020008
    "apical complex": "conoid",                # GO:0020010, part of the apical complex (partial)
    "tubulin cytoskeleton": "tubulin cytoskeleton",   # GO:0005874 microtubule
    "IMC": "IMC",                              # GO:0070258
    "microneme": "microneme",                  # GO:0020009
}
FIG5B_ANN_CAP = 40.0          # % ; REA max 40.7 (microneme); key "0 ... >=40%"
FIG5B_COL_ANN = COL_PROP      # teal #0f6e5c
FIG5B_COL_DIV = "#52514e"
FIG5B_FS_HEAD_PT = 5.0     # column headers, block labels and phase labels
FIG5B_FORBIDDEN = {"#2171b5", "#cb181d", "#c4501a"}   # activation blue, repression red, Pareto orange


def _srgb_to_lin(c):
    return c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4


def _lin_to_srgb(c):
    c = min(max(c, 0.0), 1.0)
    return 12.92 * c if c <= 0.0031308 else 1.055 * c ** (1 / 2.4) - 0.055


def _hex_to_lab(h):
    r, g, b = (_srgb_to_lin(int(h[i:i + 2], 16) / 255) for i in (1, 3, 5))
    X = (0.4124 * r + 0.3576 * g + 0.1805 * b) / 0.95047
    Y = 0.2126 * r + 0.7152 * g + 0.0722 * b
    Z = (0.0193 * r + 0.1192 * g + 0.9505 * b) / 1.08883
    f = lambda t: t ** (1 / 3) if t > 216 / 24389 else (24389 / 27 * t + 16) / 116
    fx, fy, fz = f(X), f(Y), f(Z)
    return 116 * fy - 16, 500 * (fx - fy), 200 * (fy - fz)


def _lab_to_hex(L, a, b):
    fy = (L + 16) / 116
    fx, fz = fy + a / 500, fy - b / 200
    finv = lambda t: t ** 3 if t ** 3 > 216 / 24389 else (116 * t - 16) / (24389 / 27)
    X, Y, Z = finv(fx) * 0.95047, finv(fy), finv(fz) * 1.08883
    r = 3.2406 * X - 1.5372 * Y - 0.4986 * Z
    g = -0.9689 * X + 1.8758 * Y + 0.0415 * Z
    bb = 0.0557 * X - 0.2040 * Y + 1.0570 * Z
    return "#" + "".join(f"{int(round(255 * _lin_to_srgb(v))):02x}" for v in (r, g, bb))


_ANN_LAB = _hex_to_lab(FIG5B_COL_ANN)


def ann_color(pct):
    """Teal ramp of the mockup (V3): L* 88 -> 30 with chroma growing toward the dark
    end, sqrt in % (small shares stay visible), capped at FIG5B_ANN_CAP."""
    t = math.sqrt(min(max(pct, 0.0), FIG5B_ANN_CAP) / FIG5B_ANN_CAP)
    k = 0.25 + 0.75 * t
    return _lab_to_hex(88 + (30 - 88) * t, _ANN_LAB[1] * k, _ANN_LAB[2] * k)


def annotation_columns(columns):
    """The teal columns (FIG5B_ANN_BUCKET), in the hyperLOPIT block's order. (The original
    load_annotation_matrix also read the "% annotated" table, which the FA variant does not draw.)"""
    assert set(FIG5B_ANN_BUCKET) <= set(columns), set(FIG5B_ANN_BUCKET) - set(columns)
    return [c for c in columns if c in FIG5B_ANN_BUCKET]


def build_fig5b(timing, cyc, budding=False, fa_enrich=False):
    """budding=True (PROVISIONAL, --budding-col): one more teal column, "budding
    (curated)", after a FIG5B_BUD_GAP_PX gap at the right end of the teal block
    (own subplot, xaxis4); all heat columns share the narrower pitch.  Written as
    FIG5B_BUD_BASE; the default (budding=False) is unchanged.
    fa_enrich=True (PROVISIONAL, --fa-enrich, needs --budding-col): the teal block
    and the budding column show ENRICHMENT of the functional annotator's calls
    (-log10 q, capped and blanked like the gray block; FIG5B_FAE_CSV) instead of
    "% annotated"; budding on its own olive ramp.  Written as FIG5B_FAE_BASE."""
    assert not fa_enrich or budding, "--fa-enrich is built on --budding-col"
    order = cyc["order"]
    n = len(order)
    traces, rows = build_main_traces(timing, order, reg_mode="vote", sizes=ONEPAGE_SIZES,
                                     x_window=(PROP_WIN_LO, PROP_WIN_HI))
    traces = [display_trace(tr, COMPACT_LEGEND_NAMES) for tr in traces]
    enr, columns, split_cols = load_enrichment_matrix(order)
    assert budding and fa_enrich, "this copy makes the FA variant only (--budding-col --fa-enrich)"
    ann_cols = annotation_columns(columns)
    m, ma = len(columns), len(ann_cols)
    fae = load_fa_enrichment(order, ann_cols) if fa_enrich else None
    col_index = {c: j for j, c in enumerate(columns)}
    acol_index = {c: j for j, c in enumerate(ann_cols)}
    row_index = {cid: i for i, cid in enumerate(order)}

    fs_annex, fs_tick = pt_px(FS_ANNEX_PT), pt_px(FS_TICK_PT)
    fs_axis_title, fs_legend = pt_px(FS_AXIS_TITLE_PT), pt_px(FS_LEGEND_PT_COMPACT)
    fs_head = pt_px(FIG5B_FS_HEAD_PT)
    width, height = L1.A_W, L1.B5_H
    tl_px, gap_px, heat_px, div_px = L1.B5_V3_TIMELINE_PX, L1.B5_HEAT_GAP_PX, L1.B5_V3_HEAT_PX, L1.B5_V3_DIV_PX
    ml, mr = L1.B5_MARGIN_L, L1.B5_MARGIN_R
    interior = width - ml - mr
    assert abs(tl_px + gap_px + heat_px - interior) < 1e-9
    if budding:
        pitch = (heat_px - div_px - FIG5B_BUD_GAP_PX) / (m + ma + 1)
    else:
        pitch = (heat_px - div_px) / (m + ma)
    g0 = tl_px + gap_px                       # gray block, px from the plot's left edge
    g1 = g0 + m * pitch
    a0 = g1 + div_px                          # teal block
    a1 = a0 + ma * pitch
    if budding:
        bb0 = a1 + FIG5B_BUD_GAP_PX            # budding column (xaxis4)
        bb1 = bb0 + pitch
        assert abs(bb1 - interior) < 1e-9
    else:
        assert abs(a1 - interior) < 1e-9
    # top margin sized for 6 pt headers (as the earlier single-block B), so the 108 rows keep their y
    header_pub = max(stringWidth(c, RL_FONT, fs_annex) for c in columns)
    strip_top_px = FIG5B_STRIP_GAP_PX + FIG5B_STRIP_H_PX + FIG5B_STRIP_LABEL_PX + fs_annex * 0.6
    top_margin = math.ceil(max(header_pub + 5, strip_top_px + 2)) + FIG5B_TOP_EXTRA_PX
    margin_b = FIG5B_MARGIN_B - FIG5B_TOP_EXTRA_PX
    plot_h = height - top_margin - margin_b
    header_px = max(stringWidth(c, RL_FONT, fs_head) for c in columns)

    if budding:
        fig = make_subplots(rows=1, cols=4, shared_yaxes=True, column_widths=[tl_px, m * pitch, ma * pitch, pitch],
                            horizontal_spacing=0.01)
        fig.update_layout(xaxis=dict(domain=[0.0, tl_px / interior]),
                          xaxis2=dict(domain=[g0 / interior, g1 / interior]),
                          xaxis3=dict(domain=[a0 / interior, a1 / interior]),
                          xaxis4=dict(domain=[bb0 / interior, 1.0]))
    else:
        fig = make_subplots(rows=1, cols=3, shared_yaxes=True, column_widths=[tl_px, m * pitch, ma * pitch],
                            horizontal_spacing=0.01)
        fig.update_layout(xaxis=dict(domain=[0.0, tl_px / interior]),
                          xaxis2=dict(domain=[g0 / interior, g1 / interior]),
                          xaxis3=dict(domain=[a0 / interior, 1.0]))
    for tr in traces:
        fig.add_trace(tr, row=1, col=1)
    heat_hover, ann_hover = [], []
    for cid in order:
        sub = enr[enr["cluster_id"] == cid].sort_values("q")
        txt = "<br>".join(f"{r.compartment}: q = {r.q:.1e}, k = {r.k}, fold {r.fold:.1f}" for r in sub.itertuples())
        heat_hover.append(f"{cid}<br>{txt or 'no compartment with q < 0.05'}")
        if fa_enrich:
            atxt = "<br>".join(f"{c} ({FIG5B_ANN_BUCKET[c]}): q = {fae[(cid, c)]['q']:.1e}, k = {fae[(cid, c)]['k']}"
                               f"/{fae[(cid, c)]['n']}, fold {fae[(cid, c)]['fold']:.1f}"
                               for c in ann_cols if fae[(cid, c)]["q"] < FIG5B_Q_ALPHA)
            ann_hover.append(f"{cid}<br>annotation enrichment: {atxt or 'no mapped compartment with q < 0.05'}")
            continue
    fig.add_trace(go.Scatter(x=[(m - 1) / 2.0] * n, y=list(range(n)), mode="markers", name="Heat rows",
                             marker=dict(size=4, opacity=0), hovertext=heat_hover, hoverinfo="text",
                             showlegend=False), row=1, col=2)
    fig.add_trace(go.Scatter(x=[(ma - 1) / 2.0] * n, y=list(range(n)), mode="markers", name="Annotation rows",
                             marker=dict(size=4, opacity=0), hovertext=ann_hover, hoverinfo="text",
                             showlegend=False), row=1, col=3)
    if budding:
        if fa_enrich:
            bud_hover = [f"{cid}<br>budding (curated, BUD set) enrichment: q = {fae[(cid, FIG5B_BUD_LABEL)]['q']:.1e}, "
                         f"k = {fae[(cid, FIG5B_BUD_LABEL)]['k']}/{fae[(cid, FIG5B_BUD_LABEL)]['n']}, "
                         f"fold {fae[(cid, FIG5B_BUD_LABEL)]['fold']:.1f}" for cid in order]
        fig.add_trace(go.Scatter(x=[0.0] * n, y=list(range(n)), mode="markers", name="Budding rows",
                                 marker=dict(size=4, opacity=0), hovertext=bud_hover, hoverinfo="text",
                                 showlegend=False), row=1, col=4)

    x_lo, x_hi = PROP_WIN_LO, PROP_WIN_HI
    xticks = [3, 6, 9, 12, 15]
    fig.update_xaxes(range=[x_lo, x_hi], tickmode="array", tickvals=xticks,
                     ticktext=[str(int(v) % int(CYCLE)) for v in xticks], showgrid=False, zeroline=False,
                     linecolor=COL_GRID, tickangle=0, tickfont=dict(size=fs_tick, color=COL_TEXT_SEC),
                     row=1, col=1)
    # -90: headers read bottom-to-top (letter bottoms face right), starting at the axis
    ann_ticktext = [FIG5B_FAE_ANN_HEADER.get(c, c) for c in ann_cols] if fa_enrich else ann_cols
    for col_, labels, color in (((2, columns, COL_TEXT_SEC), (3, ann_ticktext, FIG5B_COL_ANN))
                                + (((4, [FIG5B_FAE_BUD_HEADER if fa_enrich else FIG5B_BUD_LABEL],
                                     FIG5B_BUD_TXT if fa_enrich else FIG5B_COL_ANN),)
                                   if budding else ())):
        fig.update_xaxes(range=[-0.5, len(labels) - 0.5], tickmode="array", tickvals=list(range(len(labels))),
                         ticktext=list(labels), tickangle=-90, tickfont=dict(size=fs_head, color=color),
                         showgrid=False, zeroline=False, linecolor=COL_GRID, side="top", ticks="",
                         ticklabelstandoff=FIG5B_HDR_STANDOFF_SHIFT_PX, row=1, col=col_)
    fig.update_yaxes(range=[n - 0.5, -0.5], autorange=False, showticklabels=False, showgrid=False,
                     zeroline=False, linecolor=COL_GRID,
                     title=dict(text="community (row order)", font=dict(size=fs_axis_title, color=COL_TEXT_SEC)),
                     row=1, col=1)
    for col_ in ((2, 3, 4) if budding else (2, 3)):
        fig.update_yaxes(showticklabels=False, showgrid=False, zeroline=False, linecolor=COL_GRID, row=1, col=col_)

    shapes = []
    for i in range(n + 1):        # row guides: timeline and both blocks
        for xr, e0, e1 in (("x", x_lo, x_hi), ("x2", -0.5, m - 0.5), ("x3", -0.5, ma - 0.5)) \
                + ((("x4", -0.5, 0.5),) if budding else ()):
            shapes.append(dict(type="line", xref=xr, yref="y", x0=e0, x1=e1, y0=i - 0.5, y1=i - 0.5,
                               line=dict(width=0.4, color=COL_GRID), layer="below"))
    for xr, mm in (("x2", m), ("x3", ma)) + ((("x4", 1),) if budding else ()):
        for j in range(mm + 1):
            shapes.append(dict(type="line", xref=xr, yref="y", x0=j - 0.5, x1=j - 0.5, y0=-0.5, y1=n - 0.5,
                               line=dict(width=0.4, color=COL_GRID), layer="below"))
    for sx in (CYCLE, 2 * CYCLE):
        shapes.append(dict(type="line", xref="x", yref="y", x0=sx, x1=sx, y0=-0.5, y1=n - 0.5,
                           line=dict(width=1.4, color=COL_SEAM, dash="dash")))
    heat_rows = [None] * n
    for r in enr.itertuples():
        i, j = row_index[r.cluster_id], col_index[r.compartment]
        heat_rows[i] = r.cluster_id
        shapes.append(dict(type="rect", xref="x2", yref="y", x0=j - 0.5, x1=j + 0.5, y0=i - 0.5, y1=i + 0.5,
                           fillcolor=heat_color(r.score), line=dict(width=0), layer="above"))
    ann_cells = []
    for i, cid in enumerate(order):
        for c in ann_cols:
            if fa_enrich:
                p = fae[(cid, c)]["score"]
                draw = fae[(cid, c)]["q"] < FIG5B_Q_ALPHA
                fill = ann_enrich_color(p) if draw else None
            if draw:
                j = acol_index[c]
                ann_cells.append((i, cid, c, p))
                shapes.append(dict(type="rect", xref="x3", yref="y", x0=j - 0.5, x1=j + 0.5, y0=i - 0.5,
                                   y1=i + 0.5, fillcolor=fill, line=dict(width=0), layer="above"))
    bud_cells = []
    if fa_enrich:
        for i, cid in enumerate(order):
            r = fae[(cid, FIG5B_BUD_LABEL)]
            if r["q"] < FIG5B_Q_ALPHA:
                bud_cells.append((i, cid, r["score"]))
                shapes.append(dict(type="rect", xref="x4", yref="y", x0=-0.5, x1=0.5, y0=i - 0.5, y1=i + 0.5,
                                   fillcolor=bud_enrich_color(r["score"]), line=dict(width=0), layer="above"))
    xd = (g1 + div_px / 2.0) / interior               # divider, centred in the gap between the blocks
    shapes.append(dict(type="line", xref="paper", yref="y", x0=xd, x1=xd, y0=-0.5, y1=n - 0.5,
                       line=dict(width=1.0, color=FIG5B_COL_DIV), layer="above"))

    # ---- row alignment: row i of the timeline, the gray block and the teal block is one community
    on_bar = traces[2]                     # dark on-interval bars, one per row (build_main_traces)
    assert list(on_bar.y) == list(range(n)) and len(rows) == n
    for i, cid in enumerate(order):
        assert rows[i]["cluster_id"] == cid and on_bar.hovertext[i].startswith(cid + "<br>")
        assert heat_hover[i].startswith(cid + "<br>") and ann_hover[i].startswith(cid + "<br>")
        assert heat_rows[i] in (None, cid)
    assert sum(h is not None for h in heat_rows) == enr["cluster_id"].nunique()
    if fa_enrich:
        for i, cid, c, s in ann_cells:
            assert order[i] == cid and fae[(cid, c)]["score"] == s
        want = {(cid, c) for (cid, c), r in fae.items() if c in ann_cols and r["q"] < FIG5B_Q_ALPHA}
    assert {(cid, c) for _, cid, c, _ in ann_cells} == want and len(ann_cells) == len(want)
    if budding:
        assert all(bud_hover[i].startswith(cid + "<br>") for i, cid in enumerate(order))
        if fa_enrich:
            assert {cid for _, cid, _ in bud_cells} == {cid for cid in order
                                                         if fae[(cid, FIG5B_BUD_LABEL)]["q"] < FIG5B_Q_ALPHA}

    # ---- phase strip along the top of the timeline (paper coords, px offsets)
    tl_frac = tl_px / interior
    px_y = lambda px: 1.0 + px / plot_h
    t2x = lambda t: (t - x_lo) / (x_hi - x_lo) * tl_frac
    segs = phase_segments(x_lo, x_hi)
    y0s, y1s = px_y(FIG5B_STRIP_GAP_PX), px_y(FIG5B_STRIP_GAP_PX + FIG5B_STRIP_H_PX)
    for p, e0, e1 in segs:
        shapes.append(dict(type="rect", xref="paper", yref="paper", x0=t2x(e0), x1=t2x(e1), y0=y0s, y1=y1s,
                           fillcolor=PHASE_COL[p], line=dict(width=0)))
    annotations = []
    # 5 pt labels at 8 px/h; M on the copy of its segment left of the first seam (4.9-5.6 h),
    # G1a/G1b/S/C over the central cycle; every pair >= 3 px apart (asserted)
    label_at = {"M": 5.15, "G1a": 6.8, "G1b": 8.8, "S": 10.3, "C": 11.8}
    px_per_h = tl_px / (x_hi - x_lo)
    ext = sorted((x * px_per_h - stringWidth(p, RL_FONT, fs_head) / 2,
                  x * px_per_h + stringWidth(p, RL_FONT, fs_head) / 2, p) for p, x in label_at.items())
    for (l0, r0, p0), (l1, r1, p1) in zip(ext, ext[1:]):
        assert l1 - r0 >= 3.0, f"phase labels {p0}/{p1} only {l1 - r0:.1f} px apart"
    for p, x in label_at.items():
        seg = [s for s in segs if s[0] == p and s[1] <= x <= s[2]]
        assert seg, f"phase label {p} not over a {p} segment"
        annotations.append(dict(text=p, xref="paper", yref="paper", x=t2x(x),
                                y=px_y(FIG5B_STRIP_GAP_PX + FIG5B_STRIP_H_PX + FIG5B_STRIP_LABEL_PX),
                                xanchor="center", yanchor="middle", showarrow=False,
                                font=dict(size=fs_head, color=COL_TEXT_SEC)))

    # ---- block labels above the headers (two 5 pt lines each, centred on the block)
    px_x = lambda px: px / interior
    hdr_top = header_px + FIG5B_HDR_STANDOFF_PX              # px above the plot top
    lab_l2 = hdr_top + FIG5B_LABEL_GAP_PX + 0.21 * fs_head     # baseline of the lower line
    lab_l1 = lab_l2 + FIG5B_LABEL_PITCH_PX
    assert lab_l1 + 0.72 * fs_head <= top_margin - 0.5, (lab_l1, top_margin)
    block_labels = []
    for (b0, b1), lines, color in (((g0, g1), ("hyperLOPIT", "enrichment"), COL_TEXT_SEC),
                                   ((a0, bb1 if budding else a1),
                                    FIG5B_FAE_BLOCK_LABEL if fa_enrich else ("functional", "annotation"), FIG5B_COL_ANN)):
        for txt, base in zip(lines, (lab_l1, lab_l2)):
            w = stringWidth(txt, RL_FONT, fs_head)
            assert w <= b1 - b0, f"block label {txt!r} wider than its block"
            # baseline -> centre of the x-height band (plotly centres the line box on y)
            annotations.append(dict(text=txt, xref="paper", yref="paper", x=px_x((b0 + b1) / 2.0),
                                    y=px_y(base + 0.36 * fs_head), xanchor="center", yanchor="middle",
                                    showarrow=False, font=dict(size=fs_head, color=color)))
            block_labels.append(dict(text=txt, x0=b0, x1=b1, baseline_above_plot=base))
    if fa_enrich:     # labels v2: the budding header is taller than the gray headers (which size the label rows),
        # so it must stay inside the top margin and clear the teal block labels sideways
        bud_top = FIG5B_HDR_STANDOFF_PX + stringWidth(FIG5B_FAE_BUD_HEADER, RL_FONT, fs_head)
        assert bud_top <= top_margin - 0.5, (bud_top, top_margin)
        if bud_top > hdr_top:
            bud_left = (bb0 + bb1) / 2.0 - 0.5 * fs_head          # rotated text: about one em wide
            for bl in block_labels[2:]:
                right = (bl["x0"] + bl["x1"]) / 2.0 + stringWidth(bl["text"], RL_FONT, fs_head) / 2.0
                assert right <= bud_left - 1.0, (bl["text"], right, bud_left)

    # ---- bottom block: tick labels / time title under the timeline; one key under each
    # block; Rise ... Repression key on the last row, full width
    py = lambda px: -px / plot_h
    row1, row2, row3, row4 = 9.0, 22.0, 31.0, 49.0 - FIG5B_TOP_EXTRA_PX
    if fa_enrich:
        row4 += FIG5B_FAE_ROW4_SHIFT_PX       # room for the two-line teal/budding key title
        assert row4 + 0.5 * pt_px(FS_LEGEND_PT_COMPACT) <= margin_b - 1.0
    annotations.append(dict(text="time (h)", xref="paper", yref="paper", x=px_x(tl_px / 2.0), y=py(row2),
                            xanchor="center", yanchor="middle", showarrow=False,
                            font=dict(size=fs_axis_title, color=COL_TEXT_SEC)))
    nstep = 24
    lo_s = -math.log10(FIG5B_Q_ALPHA)
    for k in range(nstep):
        s = lo_s + (FIG5B_Q_CAP - lo_s) * (k + 0.5) / nstep
        shapes.append(dict(type="rect", xref="paper", yref="paper",
                           x0=px_x(g0 + (g1 - g0) * k / nstep), x1=px_x(g0 + (g1 - g0) * (k + 1) / nstep),
                           y0=py(row1 - 2.5), y1=py(row1 + 2.5), fillcolor=heat_color(s), line=dict(width=0)))
    for val, txt, anchor in ((lo_s, "1.3", "left"), (5.0, "5", "center"), (FIG5B_Q_CAP, "≥10", "right")):
        xx = g0 + (g1 - g0) * (val - lo_s) / (FIG5B_Q_CAP - lo_s)
        annotations.append(dict(text=txt, xref="paper", yref="paper", x=px_x(xx), y=py(row2 - 3), xanchor=anchor,
                                yanchor="middle", showarrow=False, font=dict(size=fs_legend, color=COL_TEXT_SEC)))
    gtitle_w = stringWidth("−log10 q (blank: q ≥ 0.05)", RL_FONT, fs_legend)
    annotations.append(dict(text="−log<sub>10</sub> <i>q</i> (blank: <i>q</i> ≥ 0.05)", xref="paper", yref="paper",
                            x=px_x((g0 + g1) / 2.0), y=py(row3), xanchor="center", yanchor="middle",
                            showarrow=False, font=dict(size=fs_legend, color=COL_TEXT_SEC)))
    if fa_enrich:
        # two stacked bars under the teal block + budding column (teal over olive), on the gray key's
        # scale (1.3 ... >=10); title in two lines: "-log10 q" / "FA (teal) . budding (olive)"
        ka0, ka1 = a0, bb1
        for k in range(nstep):
            s = lo_s + (FIG5B_Q_CAP - lo_s) * (k + 0.5) / nstep
            xk0, xk1 = px_x(ka0 + (ka1 - ka0) * k / nstep), px_x(ka0 + (ka1 - ka0) * (k + 1) / nstep)
            shapes.append(dict(type="rect", xref="paper", yref="paper", x0=xk0, x1=xk1,
                               y0=py(row1 - 3.5), y1=py(row1 - 0.25), fillcolor=ann_enrich_color(s), line=dict(width=0)))
            shapes.append(dict(type="rect", xref="paper", yref="paper", x0=xk0, x1=xk1,
                               y0=py(row1 + 0.25), y1=py(row1 + 3.5), fillcolor=bud_enrich_color(s), line=dict(width=0)))
        for xx, txt, anchor in ((ka0, "1.3", "left"), (ka1, "≥10", "right")):
            annotations.append(dict(text=txt, xref="paper", yref="paper", x=px_x(xx), y=py(row2 - 3), xanchor=anchor,
                                    yanchor="middle", showarrow=False, font=dict(size=fs_legend, color=COL_TEXT_SEC)))
        l1_txt, l2_txt = "−log10 q", "FA · budding"
        atitle_w = max(stringWidth(l1_txt, RL_FONT, fs_legend), stringWidth(l2_txt, RL_FONT, fs_legend))
        ax_c = (ka0 + ka1) / 2.0
        gap_titles = (ax_c - atitle_w / 2.0) - ((g0 + g1) / 2.0 + gtitle_w / 2.0)
        shift = max(0.0, FIG5B_KEY_TITLE_GAP_PX - gap_titles)
        ax_c += shift
        assert ax_c + atitle_w / 2.0 <= interior + mr - 1.0, "teal/budding key title runs off the panel"
        annotations.append(dict(text="−log<sub>10</sub> <i>q</i>", xref="paper", yref="paper", x=px_x(ax_c),
                                y=py(row3), xanchor="center", yanchor="middle", showarrow=False,
                                font=dict(size=fs_legend, color=COL_TEXT_SEC)))
        annotations.append(dict(text=f'<span style="color:{FIG5B_COL_ANN}">FA</span> · '
                                     f'<span style="color:{FIG5B_BUD_TXT}">budding</span>',
                                xref="paper", yref="paper", x=px_x(ax_c), y=py(row3 + FIG5B_FAE_KEY_L2_PX),
                                xanchor="center", yanchor="middle", showarrow=False,
                                font=dict(size=fs_legend, color=COL_TEXT_SEC)))
        assert row3 + FIG5B_FAE_KEY_L2_PX + fs_legend * 0.5 <= row4 - fs_legend * 0.5, "key lines touch"
    else:
        nst = 20
        ka0, ka1 = a0, (bb1 if budding else a1)
        for k in range(nst):
            p_ = FIG5B_ANN_CAP * (k + 0.5) / nst
            shapes.append(dict(type="rect", xref="paper", yref="paper",
                               x0=px_x(ka0 + (ka1 - ka0) * k / nst), x1=px_x(ka0 + (ka1 - ka0) * (k + 1) / nst),
                               y0=py(row1 - 2.5), y1=py(row1 + 2.5), fillcolor=ann_color(p_), line=dict(width=0)))
        for xx, txt, anchor in ((ka0, "0", "left"), (ka1, f"≥{FIG5B_ANN_CAP:.0f}%", "right")):
            annotations.append(dict(text=txt, xref="paper", yref="paper", x=px_x(xx), y=py(row2 - 3), xanchor=anchor,
                                    yanchor="middle", showarrow=False, font=dict(size=fs_legend, color=COL_TEXT_SEC)))
        atitle = "% annotated"
        atitle_w = stringWidth(atitle, RL_FONT, fs_legend)
        ax_c = (a0 + (bb1 if budding else a1)) / 2.0
        gap_titles = (ax_c - atitle_w / 2.0) - ((g0 + g1) / 2.0 + gtitle_w / 2.0)
        shift = max(0.0, FIG5B_KEY_TITLE_GAP_PX - gap_titles)      # nudge the teal title right if they would touch
        ax_c += shift
        assert ax_c + atitle_w / 2.0 <= interior + mr - 1.0, "teal key title runs off the panel"
        annotations.append(dict(text=atitle, xref="paper", yref="paper", x=px_x(ax_c), y=py(row3),
                                xanchor="center", yanchor="middle", showarrow=False,
                                font=dict(size=fs_legend, color=FIG5B_COL_ANN)))
    sep = "&nbsp;&nbsp;&nbsp;"
    key = sep.join([
        f'<span style="color:{COL_ON_MAIN}">▶</span> Rise',
        f'<span style="color:{COL_ON_MAIN}">◀</span> Fall',
        '<span style="color:#0b0b0b">●</span> Peak',
        f'<span style="color:{COL_ACT}">▲</span> Activation',
        f'<span style="color:{COL_REP}">▼</span> Repression',
    ])
    annotations.append(dict(text=key, xref="paper", yref="paper", x=0.5, y=py(row4), xanchor="center",
                            yanchor="middle", showarrow=False, font=dict(size=fs_legend, color=COL_TEXT_SEC)))

    fig.update_layout(
        shapes=shapes, annotations=annotations, barmode="overlay", bargap=0.1,
        plot_bgcolor="white", paper_bgcolor="white", showlegend=False,
        margin=dict(l=ml, r=mr, t=top_margin, b=margin_b), width=width, height=height,
        font=dict(family=PLOTLY_FONT),
        meta=dict(fig5b=dict(rows=order, heat_columns=columns, split_columns=split_cols,
                             timeline_xaxis="xaxis", heat_xaxis="xaxis2", q_cap=FIG5B_Q_CAP,
                             q_alpha=FIG5B_Q_ALPHA, phase_segments=segs, variant="two_blocks",
                             annotation_xaxis="xaxis3", annotation_columns=ann_cols,
                             annotation_buckets=FIG5B_ANN_BUCKET, annotation_cap_pct=FIG5B_ANN_CAP,
                             annotation_source="fig4/assets/community_cc_membership_proportions.csv "
                                               "(clustering rea, percent_resolved)",
                             geometry=dict(timeline_px=tl_px, px_per_h=px_per_h, gap_px=gap_px,
                                           column_pitch_px=pitch, gray_block_px=[g0, g1],
                                           teal_block_px=[a0, a1], divider_px=div_px,
                                           header_pt=FIG5B_FS_HEAD_PT, top_margin=top_margin,
                                           margin_b=margin_b, row_pitch_px=plot_h / n),
                             block_labels=block_labels)),
    )
    fig.update_xaxes(automargin=False)
    fig.update_yaxes(automargin=False)
    if budding:
        meta = fig.layout.meta
        meta["fig5b"].update(variant="two_blocks_budding_provisional", budding_xaxis="xaxis4",
                             budding_column=FIG5B_BUD_LABEL, budding_set="BUD (curated daughter-cell budding)",
                             budding_gap_px=FIG5B_BUD_GAP_PX, budding_block_px=[bb0, bb1],
                             budding_source="fig4/out/community_budding_membership_proportions_provisional.csv "
                                            "(export_budding_membership_proportions.py, percent_resolved)",
                             budding_pct={})
        if fa_enrich:
            meta["fig5b"].update(variant="two_blocks_budding_faenrich_provisional",
                                 annotation_measure="-log10 q of the FA-call enrichment (cap FIG5B_Q_CAP, blank q >= 0.05)",
                                 annotation_source=str(FIG5B_FAE_CSV.relative_to(ROOT)),
                                 budding_source=str(FIG5B_FAE_CSV.relative_to(ROOT)),
                                 budding_header=FIG5B_FAE_BUD_HEADER, block_label=" ".join(FIG5B_FAE_BLOCK_LABEL),
                                 annotation_headers=ann_ticktext,
                                 budding_ramp=dict(oklch_h=FIG5B_BUD_H, L=[FIG5B_BUD_L0, FIG5B_BUD_L1],
                                                   C=[FIG5B_BUD_C0, FIG5B_BUD_C1]),
                                 annotation_neglog10q={f"{cid}|{c}": fae[(cid, c)]["score"] for cid in order
                                                       for c in ann_cols + [FIG5B_BUD_LABEL]})
            del meta["fig5b"]["budding_pct"]
        fig.update_layout(meta=meta)
        assert fig.layout.yaxis4.matches == "y"
    lay = fig.layout
    assert lay.yaxis2.matches == "y" and lay.yaxis3.matches == "y"
    used = {s.get("fillcolor", "").lower() for s in shapes if isinstance(s.get("fillcolor"), str)}
    used |= {FIG5B_COL_ANN.lower(), FIG5B_COL_DIV.lower()}
    assert not used & FIG5B_FORBIDDEN, used & FIG5B_FORBIDDEN
    if fa_enrich:
        used |= {FIG5B_BUD_TXT.lower()}
        assert not used & FIG5B_FAE_FORBIDDEN, used & FIG5B_FAE_FORBIDDEN

    base = FIG5B_FAE_BASE
    export_plotly(fig, base)
    heat = pd.DataFrame([dict(row=i + 1, cluster_id=cid,
                              **{c: (float(enr.loc[(enr.cluster_id == cid) & (enr.compartment == c), "score"].iloc[0])
                                     if ((enr.cluster_id == cid) & (enr.compartment == c)).any() else np.nan)
                                 for c in columns}) for i, cid in enumerate(order)])
    # drawn values: -log10 q where q < 0.05 (uncapped), blank otherwise
    annot = pd.DataFrame([dict(row=i + 1, cluster_id=cid,
                               **{(f"{c} ({FIG5B_ANN_BUCKET[c]})" if c != FIG5B_BUD_LABEL else c):
                                  (fae[(cid, c)]["score"] if fae[(cid, c)]["q"] < FIG5B_Q_ALPHA else np.nan)
                                  for c in ann_cols + [FIG5B_BUD_LABEL]})
                          for i, cid in enumerate(order)])
    print(f"  [fig5b] -> {os.path.basename(base)} {width}x{height} px, top {top_margin} px, bottom {margin_b} px, "
          f"row pitch {plot_h / n:.3f} px; timeline {tl_px} px ({px_per_h:g} px/h); column pitch {pitch:.3f} px: "
          f"gray {m} cols {g1 - g0:.1f} px | divider {div_px} px | teal {ma} cols {a1 - a0:.1f} px; headers "
          f"{FIG5B_FS_HEAD_PT:g} pt ({header_px:.1f} px tall); {len(ann_cells)} annotation cells; "
          f"teal key title shift {shift:.1f} px")
    r28 = fae[("rea028", FIG5B_BUD_LABEL)]
    print(f"  [fig5b] FA enrichment: {len(ann_cells)} teal tiles + {len(bud_cells)} budding tiles with q < "
          f"{FIG5B_Q_ALPHA}; rea028 budding q = {r28['q']:.2g} -> {FIG5B_FAE_BASE}")
    return dict(heat=heat, annotation=annot, fig=fig)


# PROVISIONAL (2026-10-24) --budding-col: "budding (curated)" teal column, last, after a small gap
FIG5B_BUD_BASE = "fig4_community_profiles_budding_provisional"
FIG5B_BUD_LABEL = "budding (curated)"
FIG5B_BUD_GAP_PX = 2.0
FIG5B_TOP_EXTRA_PX = 0           # px moved from the bottom margin to the top margin (0 = rows as sized above)
FIG5B_HDR_STANDOFF_SHIFT_PX = -1  # plotly ticklabelstandoff: headers 1 px closer to the grid than the default 2.6 px
FIG5B_HDR_STANDOFF_PX = 1.6      # plot top -> start of the rotated headers (measured on the export)
FIG5B_LABEL_GAP_PX = 0.5         # header tops -> block-label descender line (the four label words have no descenders: ~2.5 px of ink gap)
FIG5B_LABEL_PITCH_PX = 7.8       # baseline pitch of the two block-label lines
FIG5B_KEY_TITLE_GAP_PX = 4.0     # min gap between the gray and teal key titles

# PROVISIONAL (2026-10-26) --fa-enrich (with --budding-col): the teal block and the budding column show
# ENRICHMENT of the functional annotator's (FA) calls instead of "% annotated": -log10 q, capped at
# FIG5B_Q_CAP and blank where q >= 0.05, exactly as the gray block.  Test (one-sided hypergeometric over the
# 4,614 analysis genes, top-3 gated calls, BH over all 108 x 9 cells; = the stored 5C FA test, extended to the
# 9 columns): planning/fig5b_fa_enrichment_2026-10-26/fa_enrichment_test.py.  Teal = the same teal ramp
# (L* 88 -> 30) on the gray block's linear t; budding = its own olive ramp (OKLCH hue FIG5B_BUD_H, L
# FIG5B_BUD_L0 -> FIG5B_BUD_L1, C FIG5B_BUD_C0 -> FIG5B_BUD_C1, gamut-clipped), validated against the teal
# (planning README).  Written as FIG5B_FAE_BASE.*
FIG5B_FAE_BASE = "fig4_community_profiles_faenrich_fa4619_provisional"   # --fa-final
FIG5B_FAE_CSV = ROOT / "outputs" / "17e_tables_annotation" / "community_compositions_fa_enrichment.tsv"   # --fa-final
FIG5B_BUD_H, FIG5B_BUD_L0, FIG5B_BUD_L1, FIG5B_BUD_C0, FIG5B_BUD_C1 = 105.0, 0.91, 0.52, 0.08, 0.125
FIG5B_FAE_KEY_L2_PX = 8.0        # second line of the teal/budding key title, px below the first
FIG5B_FAE_ROW4_SHIFT_PX = 2.5    # Rise ... Repression key moved down by this much (still inside margin_b)
# labels v2 (2026-10-26, --fa-enrich only): teal block title and budding column header as drawn; the data key
# (FAE_CSV column, meta budding_column) stays FIG5B_BUD_LABEL
FIG5B_FAE_BLOCK_LABEL = ("FA", "enrichment")      # two lines, as "hyperLOPIT" / "enrichment"
FIG5B_FAE_BUD_HEADER = "budding (curated set)"
# labels v3 (2026-10-26, --fa-enrich only): teal column header as drawn (its GO term, GO:0020010); the data key
# (ann_cols, FAE_CSV column, FIG5B_ANN_BUCKET) and the gray hyperLOPIT header stay "apical complex"
FIG5B_FAE_ANN_HEADER = {"apical complex": "conoid"}
# not to be used by this variant: + rea002/rea009/rea028 link colors and the Fig 3E pair colors
FIG5B_FAE_FORBIDDEN = FIG5B_FORBIDDEN | {"#e69f00", "#6a3d9a", "#cc79a7", "#c2185b", "#7a4800", "#827fed"}


def _t_enrich(score):
    lo = -math.log10(FIG5B_Q_ALPHA)
    return max(0.0, min(1.0, (min(score, FIG5B_Q_CAP) - lo) / (FIG5B_Q_CAP - lo)))


def ann_enrich_color(score):
    """--fa-enrich teal: ann_color's teal ramp (L* 88 -> 30, chroma growing), at the gray block's linear t."""
    t = _t_enrich(score)
    k = 0.25 + 0.75 * t
    return _lab_to_hex(88 + (30 - 88) * t, _ANN_LAB[1] * k, _ANN_LAB[2] * k)


def _oklch_hex(L, C, h):
    """sRGB hex of OKLCH (L, C, h deg); chroma reduced in 0.002 steps until in gamut."""
    while True:
        a, b = C * math.cos(math.radians(h)), C * math.sin(math.radians(h))
        l_, m_, s_ = (L + 0.3963377774 * a + 0.2158037573 * b, L - 0.1055613458 * a - 0.0638541728 * b,
                      L - 0.0894841775 * a - 1.2914855480 * b)
        l3, m3, s3 = l_ ** 3, m_ ** 3, s_ ** 3
        rgb = (4.0767416621 * l3 - 3.3077115913 * m3 + 0.2309699292 * s3,
               -1.2684380046 * l3 + 2.6097574011 * m3 - 0.3413193965 * s3,
               -0.0041960863 * l3 - 0.7034186147 * m3 + 1.7076147010 * s3)
        if all(-1e-6 <= v <= 1 + 1e-6 for v in rgb) or C <= 0:
            return "#" + "".join(f"{int(round(255 * _lin_to_srgb(v))):02x}" for v in rgb)
        C -= 0.002


def bud_enrich_color(score):
    """--fa-enrich budding: olive ramp, linear in OKLCH L and C over the gray block's t."""
    t = _t_enrich(score)
    return _oklch_hex(FIG5B_BUD_L0 + (FIG5B_BUD_L1 - FIG5B_BUD_L0) * t,
                      FIG5B_BUD_C0 + (FIG5B_BUD_C1 - FIG5B_BUD_C0) * t, FIG5B_BUD_H)


FIG5B_BUD_TXT = bud_enrich_color(FIG5B_Q_CAP)   # dark end (#736c04): budding header and key word


FAE_TERMS = {"conoid": "apical complex"}   # 17e names the conoid column by its term, Fig 4A by its compartment


def fa_enrichment_table():
    """The FA enrichment of stage 17e (108 communities x 9 columns) in the columns of the original
    fa_enrichment_108x9.csv. The 17e table gives P, q and Fold to 6 significant digits, so they are
    computed again from k, n, K and N as in fa_enrichment_test.py (P = hypergeom.sf(k - 1, N, K, n),
    q = BH over the 972 tests) and checked against the 17e values."""
    t = pd.read_csv(FIG5B_FAE_CSV, sep="\t", comment="#")
    t = t.rename(columns={"Community": "cluster_id", "Fold": "fold17e", "P": "p17e", "q": "q17e"})
    t["column"] = t["Term"].replace(FAE_TERMS)
    t["bucket"] = t["column"].map(FIG5B_ANN_BUCKET).fillna(t["column"])
    t["p"] = [float(hypergeom.sf(k - 1, N, K, n)) for k, n, K, N in zip(t["k"], t["n"], t["K"], t["N"])]
    t["fold"] = (t["k"] / t["n"]) / (t["K"] / t["N"])
    p = t["p"].to_numpy(float)
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum(np.minimum.accumulate(q[::-1])[::-1], 1.0)
    t["q"] = np.empty(len(p))
    t.loc[t.index[o], "q"] = q
    for a, b in (("p", "p17e"), ("q", "q17e"), ("fold", "fold17e")):     # 17e writes 6 significant digits
        assert np.allclose(t[a], t[b], rtol=1e-5, atol=0), f"{a}: 17e table and recomputed values differ"
    assert ((t["q"] < FIG5B_Q_ALPHA) == (t["Significant"] == "yes")).all()
    return t[["cluster_id", "column", "bucket", "Term ID", "k", "n", "K", "N", "fold", "p", "q"]]


def load_fa_enrichment(order, ann_cols):
    """{(cluster_id, column): dict(q, score=-log10 q, k, n, fold)} for the 8 teal columns + budding, from
    FIG5B_FAE_CSV; checks: 108 x 9 cells, buckets = FIG5B_ANN_BUCKET, q = BH over all 972 p values."""
    t = fa_enrichment_table()
    cols = ann_cols + [FIG5B_BUD_LABEL]
    assert len(t) == 108 * 9 and set(t["column"]) == set(cols) and sorted(t["cluster_id"].unique()) == sorted(order)
    assert not t.duplicated(["cluster_id", "column"]).any()
    for c in ann_cols:
        assert set(t.loc[t["column"] == c, "bucket"]) == {FIG5B_ANN_BUCKET[c]}, c
    p = t["p"].to_numpy(float)
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum(np.minimum.accumulate(q[::-1])[::-1], 1.0)
    qq = np.empty(len(p))
    qq[o] = q
    assert np.allclose(qq, t["q"], rtol=1e-12, atol=0), "q is not BH over the 972 cells"
    return {(r.cluster_id, r.column): dict(q=float(r.q), score=float(-np.log10(r.q)), k=int(r.k), n=int(r.n),
                                           fold=float(r.fold)) for r in t.itertuples()}
