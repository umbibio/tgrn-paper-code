"""Fig 2B: where along the cell cycle the knockdown cells accumulate, compared with the wild type.

Code from the figure scripts of the paper: fig2/scripts/build_cc_accumulation.py (the analysis
and the assembled-figure panel), fig2/scripts/load_shared_data.py and fig2/scripts/factor_names.py
(the samples and the factor names). See src/tgrn_paper/NOTICE. Only the panel of the assembled
figure is kept (annotation version nodupsPureCCA, 85% band). The exploratory strip and grid plots
of the original are not made.

Per sample: a periodic (von Mises, kappa = (T / (2 pi bw))**2) KDE of the per-cell time (0 to 6 h)
on a 2**9 + 1 point grid, with an analytic covariance. W[i, g] is the kernel of cell i at grid
point g, mu[g] = mean_i W[i, g] (the KDE) and Sigma is the covariance over cells of the columns of
W. The band half-width is s = sqrt(diag(Sigma) / 2000) * z. The fixed sample size of 2000 gives
every sample a band of the same nominal size. z = norm.ppf(0.5 + ci / 200) (85% gives 1.4395).

KD against the control: diff = mu_kd - mu_RH, band = s_kd + s_RH.
  accumulation  where diff - band > 0   (green)
  depletion     where diff + band < 0   (purple)
A factor has a peak if argmax(diff) is inside an accumulation region, and a trough if argmin(diff)
is inside a depletion region. The panel marks both with a tick in the row.

The phase bar comes from the control cells: the most frequent RH cc_phase in each 0.1 h time bin,
with consecutive bins of the same phase merged.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from scipy.stats import norm

from tgrn_paper.figures import kaleido_compat  # noqa: F401
from tgrn_paper.figures.fonts import PLOTLY_FONT as FONT

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
ANNOT = DATA / "scrna" / "annotations"
DOUBLETS = DATA / "scrna" / "doublets"
FACTORS_CSV = DATA / "common" / "factors.csv"

WT_SAMPLE = "RH_221220.WT"
WT_NAME = "RH"
# The 21 knockdown factors under the raw names of the data files. HP1, MYBX and MYBY are aliases:
# display_name() gives the factor names of factors.csv (EPL1, Cdc5, DMAP1).
KD_FACTORS = [
    "AAF1", "AP2III-2", "AP2IX-5", "AP2IX-7", "AP2VIII-7", "AP2VIIa-6",
    "AP2X-7", "AP2XI-4", "AP2XI-5", "AP2XII-2", "AP2XII-8", "AP2XII-9",
    "ASF1", "HDAC3", "HDAC5", "HP1", "MORC", "MYB3", "MYBX", "MYBY", "SNIP1",
]
CC_PHASES = ["G1a", "G1b", "S", "M", "C"]

# ---------------------------------------------------------------- analysis constants
T_RANGE = (0.0, 6.0)
PERIOD = T_RANGE[1] - T_RANGE[0]
N_GRID = 2**9 + 1
BANDWIDTH = 0.5                  # hours
OPERATIONAL_SAMPLE_SIZE = 2000
TIME_ERROR_MAX = 0.25


def z_from_ci(ci: float) -> float:
    """Two-sided normal quantile for a confidence level in percent."""
    if not 0 < ci < 100:
        raise ValueError(f"confidence level must be in (0, 100) %, got {ci}")
    return float(norm.ppf(0.5 + ci / 200))


PANEL_VERSION = "nodupsPureCCA"
PANEL_CI = 85.0                  # percent, two-sided -> z = 1.4395
CONF_LEVEL = z_from_ci(PANEL_CI)
PHASE_BIN_H = 0.1                # RH time-bin width of the phase bar

# ---------------------------------------------------------------- print geometry
# 1 layout px = 1/96 in = 0.75 pt
FS_LABEL_PT = 6.0
FS_TICK_PT = 6.0
# The panel is 374 x 248 px, the space that the polar grid of Fig 2A leaves at its lower right.
# 248 px gives 21 rows of about 9.7 px: the factors with a peak, then the factors with no peak as
# empty labeled rows. margin.l keeps the panel-letter box clear. margin.t holds the two-line color
# key and margin.b the hour labels.
PANEL_W_PX = 374                 # 3.896 in
PANEL_H_PX = 248                 # 2.583 in
PANEL_MARGIN = dict(l=20, r=4, t=22, b=14)
PANEL_XRANGE = (-0.42, 6.42)     # h; wide enough for every unwrapped interval
PANEL_BAR_ROWS = 0.78            # phase-bar thickness, in row units
PANEL_BAR_GAP = 0.20             # gap between the last factor row and the bar
PANEL_MIN_ROW_PX = 9.5
FS_PHASE_PT = 6.0
CC_COLORS = {"G1a": "#4a3aa7", "G1b": "#2a78d6", "S": "#1baf7a",
             "M": "#eda100", "C": "#e34948"}
CC_TEXT = {"G1a": "#ffffff", "G1b": "#ffffff", "S": "#ffffff",
           "M": "#1a1a1a", "C": "#ffffff"}

COL_TEXT = "#1a1a1a"
COL_ACC = "rgba(0,128,0,0.30)"       # accumulation (green)
COL_DEP = "rgba(128,0,128,0.30)"     # depletion    (purple)
COL_ACC_TICK = "rgb(0,128,0)"        # peak   (max of KD - RH, in an accumulation run)
COL_DEP_TICK = "rgb(128,0,128)"      # trough (min of KD - RH, in a depletion run)
COL_GUIDE = "rgba(0,0,0,0.18)"


def pt_px(pt):
    return round(pt * 4 / 3, 2)


# ---------------------------------------------------------------- names and samples
def _aliases() -> dict[str, str]:
    fac = pd.read_csv(FACTORS_CSV, dtype=str).fillna("")
    return {a.strip(): f for f, al in zip(fac["factor"], fac["aliases"]) for a in filter(None, al.split(";"))}


ALIAS = _aliases()


def display_name(raw: str) -> str:
    """The factor name of factors.csv for a raw file name (HP1 -> EPL1, MYBX -> Cdc5, MYBY -> DMAP1)."""
    return ALIAS.get(raw, raw)


def discover_samples() -> dict[str, str]:
    """Short name -> sample prefix of the 22 samples, from the annotation files."""
    suffix = f".filtered10.annotations.{PANEL_VERSION}.csv.gz"
    prefixes = sorted(p.name[: -len(suffix)] for p in ANNOT.glob(f"*{suffix}"))
    by_factor = {p.split("_", 1)[0]: p for p in prefixes}
    missing = [f for f in KD_FACTORS if f not in by_factor]
    if missing or WT_SAMPLE not in prefixes:
        raise FileNotFoundError(f"no annotations for: {missing + ([] if WT_SAMPLE in prefixes else [WT_SAMPLE])}")
    return {WT_NAME: WT_SAMPLE} | {f: by_factor[f] for f in KD_FACTORS}


# ---------------------------------------------------------------- data
def load_annotations(prefix: str, version: str) -> pd.DataFrame | None:
    """Per-cell annotations of the singlets with a time error below 0.25."""
    fp = ANNOT / f"{prefix}.filtered10.annotations.{version}.csv.gz"
    if not fp.exists():
        return None
    ann = pd.read_csv(fp, index_col=0)
    dbl = pd.read_csv(DOUBLETS / f"{prefix}.filtered10.doublets.csv.gz", index_col=0)
    df = ann.join(dbl[["singlet"]], how="left")
    return df[df["singlet"].fillna(False).astype(bool) & (df["time_error"] < TIME_ERROR_MAX)]


def load_times(prefix: str, version: str) -> np.ndarray | None:
    df = load_annotations(prefix, version)
    return None if df is None else df["time"].to_numpy(float)


def phase_bounds(version: str, bin_h: float = PHASE_BIN_H) -> list[tuple[str, float, float]]:
    """Cell-cycle phase intervals along time, from the control (RH) cells.

    Each bin_h-wide time bin gets the cc_phase of most RH cells in it. Consecutive bins with the
    same phase are merged into (phase, t0, t1).
    """
    df = load_annotations(discover_samples()[WT_NAME], version)
    if df is None:
        raise FileNotFoundError(f"{WT_SAMPLE}: no annotations.{version}")
    df = df[df["cc_phase"].isin(CC_PHASES)]
    n_bins = int(round(PERIOD / bin_h))
    idx = np.clip(((df["time"].to_numpy(float) - T_RANGE[0]) / bin_h).astype(int), 0, n_bins - 1)
    counts = np.stack([np.bincount(idx[df["cc_phase"].to_numpy() == p], minlength=n_bins)
                       for p in CC_PHASES], axis=1)
    if (counts.sum(axis=1) == 0).any():
        raise ValueError(f"empty {bin_h} h time bin in {WT_NAME}; widen PHASE_BIN_H")
    runs = []
    for i, k in enumerate(counts.argmax(axis=1)):
        t0, t1 = T_RANGE[0] + i * bin_h, T_RANGE[0] + (i + 1) * bin_h
        if runs and runs[-1][0] == CC_PHASES[k]:
            runs[-1][2] = t1
        else:
            runs.append([CC_PHASES[k], t0, t1])
    return [(p, round(a, 6), round(b, 6)) for p, a, b in runs]


# ---------------------------------------------------------------- KDE with analytic covariance
def kde_analytic_covariance(data, t_range=T_RANGE, periodic=True,
                            bandwidth=BANDWIDTH, n_grid=N_GRID):
    """KDE on a grid plus the per-observation covariance of its terms.

    Returns (grid, W, mu, Sigma): W is (n_cells, n_grid) kernel values, mu the
    density (column mean of W) and Sigma the (n_grid, n_grid) covariance of W's
    columns, so that Cov(mu_hat) = Sigma / n.
    """
    from scipy.special import i0

    values = np.asarray(data, float)
    T = t_range[1] - t_range[0]
    grid = np.linspace(t_range[0], t_range[1], n_grid)
    diff = grid[None, :] - values[:, None]
    if periodic:
        kappa = (T / (2 * np.pi * bandwidth)) ** 2
        W = np.exp(kappa * np.cos(2 * np.pi * diff / T)) / (T * i0(kappa))
    else:
        W = np.exp(-0.5 * (diff / bandwidth) ** 2) / (bandwidth * np.sqrt(2 * np.pi))
    mu = W.mean(axis=0)
    Sigma = np.cov(W, rowvar=False)
    return grid, W, mu, Sigma


def band_halfwidth(Sigma, z=None):
    """Band half-width at z standard errors (default: module CONF_LEVEL)."""
    z = CONF_LEVEL if z is None else z
    return np.sqrt(np.diag(Sigma) / OPERATIONAL_SAMPLE_SIZE) * z


def compare(kd, ctrl, z=None):
    """diff, band, masks and peak for one KD against the control."""
    grid, _, mu_kd, S_kd = kd
    _, _, mu_c, S_c = ctrl
    diff = mu_kd - mu_c
    band = band_halfwidth(S_kd, z) + band_halfwidth(S_c, z)
    above = (diff - band) > 0
    below = (diff + band) < 0
    i_pk = int(np.argmax(diff))
    has_peak = bool(above[i_pk])
    i_tr = int(np.argmin(diff))
    has_trough = bool(below[i_tr])
    dx = grid[1] - grid[0]
    # grid is closed [0, 6]: drop the duplicate 6 h point when summing durations
    return dict(grid=grid, diff=diff, band=band, above=above, below=below,
                has_peak=has_peak, peak_time=float(grid[i_pk]) if has_peak else np.nan,
                argmax_time=float(grid[i_pk]),
                has_trough=has_trough,
                trough_time=float(grid[i_tr]) if has_trough else np.nan,
                argmin_time=float(grid[i_tr]),
                acc_h=float(above[:-1].sum() * dx), dep_h=float(below[:-1].sum() * dx))


def segments(mask, grid):
    """Contiguous True runs as (t_start, t_end), merging the 6 h -> 0 h wrap.

    A wrapping run is returned with t_start > t_end.
    """
    m = mask[:-1]                       # periodic grid: last point == first
    n = len(m)
    dx = grid[1] - grid[0]
    runs, i = [], 0
    while i < n:
        if m[i]:
            j = i
            while j + 1 < n and m[j + 1]:
                j += 1
            runs.append([i, j])
            i = j + 1
        else:
            i += 1
    if len(runs) >= 2 and runs[0][0] == 0 and runs[-1][1] == n - 1:
        runs = [[runs[-1][0], runs[0][1]]] + runs[1:-1]
    elif len(runs) == 1 and runs[0] == [0, n - 1]:
        return [(grid[0], grid[-1])]
    return [(grid[a], grid[b] + dx) for a, b in runs]


def short_name(raw):
    return display_name(raw).replace("AP2", "")


def compute(version, z=None):
    samples = discover_samples()
    missing, counts, kdes = [], {}, {}
    for name in [WT_NAME] + KD_FACTORS:
        t = load_times(samples[name], version)
        if t is None:
            missing.append(name)
            continue
        counts[name] = len(t)
        kdes[name] = kde_analytic_covariance(t)
    if WT_NAME not in kdes:
        raise FileNotFoundError(f"{WT_SAMPLE}: no annotations.{version}")
    res = {f: compare(kdes[f], kdes[WT_NAME], z) for f in KD_FACTORS if f in kdes}
    return res, counts, missing


def curves_table(res, version, ci, z):
    """Long table of what the strip draws, one row per factor x grid point:
    diff = KD - RH density (1/h), band = s_KD + s_RH, and the accumulation
    (diff - band > 0) / depletion (diff + band < 0) masks.  The grid is the
    closed [0, 6] h KDE grid (N_GRID points; the last point repeats the first)."""
    rows = []
    for f, r in res.items():
        rows.append(pd.DataFrame(dict(
            version=version, ci_percent=ci, z=round(z, 6),
            factor=display_name(f), raw_name=f, time_h=r["grid"], diff=r["diff"], band=r["band"],
            accumulation=r["above"], depletion=r["below"])))
    return pd.concat(rows, ignore_index=True)


def peaks_table(res, counts):
    rows = []
    for f, r in res.items():
        rows.append(dict(factor=display_name(f), raw_name=f, n_cells=counts[f],
                         n_cells_control=counts[WT_NAME], has_peak=r["has_peak"],
                         peak_time=round(r["peak_time"], 3) if r["has_peak"] else np.nan,
                         argmax_time=round(r["argmax_time"], 3),
                         has_trough=r["has_trough"],
                         trough_time=round(r["trough_time"], 3) if r["has_trough"] else np.nan,
                         argmin_time=round(r["argmin_time"], 3),
                         accumulation_h=round(r["acc_h"], 3),
                         depletion_h=round(r["dep_h"], 3)))
    return pd.DataFrame(rows)



# ---------------------------------------------------------------- figure
def _unwrap(seg, peak):
    """Place a (possibly wrapping) segment on a -1..7 h axis near the peak."""
    a, b = seg
    if a <= b:
        return [(a, b)]
    # wraps through 6/0 h: draw contiguous on the side the peak sits
    return [(a - PERIOD, b)] if peak < PERIOD / 2 else [(a, b + PERIOD)]


def peak_order(res):
    """Factors with a peak, earliest peak first."""
    return sorted([f for f, r in res.items() if r["has_peak"]],
                  key=lambda f: res[f]["peak_time"])


def panel_order(res):
    """Panel B's row order, top to bottom: the factors with a peak (earliest
    peak first), then the factors without one (alphabetical by display name),
    which are drawn as empty labeled rows.  Returns (rows, empty)."""
    hits = peak_order(res)
    empty = sorted((f for f in res if f not in hits), key=display_name)
    return hits + empty, empty


def _strip_rows(res, hits, half=0.42, directional=False, empty=()):
    """Shapes + name annotations for the strip rows (earliest peak on top).

    `empty` (assembled panel): factors without a peak, appended as the bottom
    rows -- the baseline and the name, no bars or ticks.

    directional=True (assembled panel): the peak tick takes the accumulation
    colour and a matching trough tick, in the depletion colour, is added for
    each factor whose density difference bottoms out inside a depletion run."""
    n = len(hits) + len(empty)
    shapes, annos = [], []
    for j, f in enumerate(empty):
        y = len(empty) - 1 - j              # below every row that has a peak
        shapes.append(dict(type="line", x0=0, x1=PERIOD, y0=y, y1=y, xref="x", yref="y",
                           line=dict(color=COL_GUIDE, width=0.5), layer="below"))
        annos.append(dict(x=0.08, y=y, xref="x", yref="y", text=short_name(f), showarrow=False,
                          xanchor="left", yanchor="middle",
                          font=dict(size=pt_px(FS_LABEL_PT), color=COL_TEXT, family=FONT)))
    for i, f in enumerate(hits):
        r = res[f]
        y = n - 1 - i                       # earliest peak on top
        pk = r["peak_time"]
        shapes.append(dict(type="line", x0=0, x1=PERIOD, y0=y, y1=y, xref="x", yref="y",
                           line=dict(color=COL_GUIDE, width=0.5), layer="below"))
        for seg in segments(r["below"], r["grid"]):
            a, b = seg
            parts = [(a, b)] if a <= b else [(a, PERIOD), (0.0, b)]
            for x0, x1 in parts:
                shapes.append(dict(type="rect", x0=x0, x1=x1, y0=y - half, y1=y + half,
                                   xref="x", yref="y", fillcolor=COL_DEP, line_width=0,
                                   layer="below"))
        for seg in segments(r["above"], r["grid"]):
            for x0, x1 in _unwrap(seg, pk):
                shapes.append(dict(type="rect", x0=x0, x1=x1, y0=y - half, y1=y + half,
                                   xref="x", yref="y", fillcolor=COL_ACC, line_width=0,
                                   layer="below"))
        shapes.append(dict(type="line", x0=pk, x1=pk, y0=y - half, y1=y + half,
                           xref="x", yref="y",
                           line=dict(color=COL_ACC_TICK if directional else COL_TEXT,
                                     width=0.8, dash="2px,1.5px")))
        if directional and r["has_trough"]:
            tr = r["trough_time"]
            shapes.append(dict(type="line", x0=tr, x1=tr, y0=y - half, y1=y + half,
                               xref="x", yref="y",
                               line=dict(color=COL_DEP_TICK, width=0.8, dash="2px,1.5px")))
        left = pk > 5.3
        annos.append(dict(x=pk + (-0.08 if left else 0.08), y=y, xref="x", yref="y",
                          text=short_name(f), showarrow=False,
                          xanchor="right" if left else "left", yanchor="middle",
                          font=dict(size=pt_px(FS_LABEL_PT), color=COL_TEXT, family=FONT)))
    return shapes, annos


def panel_figure(res, bounds, version, ci, z):
    """Assembled-figure panel B: the strip at PANEL_W_PX x PANEL_H_PX with an RH
    cell-cycle phase bar along the time axis and a two-line colour key."""
    hits = peak_order(res)
    rows, empty = panel_order(res)
    n = len(rows)
    half = 0.42
    shapes, annos = _strip_rows(res, hits, half, directional=True, empty=empty)

    bar_top = -half - PANEL_BAR_GAP
    bar_bot = bar_top - PANEL_BAR_ROWS
    y_top = n - 1 + half + 0.06
    plot_h = PANEL_H_PX - PANEL_MARGIN["t"] - PANEL_MARGIN["b"]
    plot_w = PANEL_W_PX - PANEL_MARGIN["l"] - PANEL_MARGIN["r"]
    row_px = plot_h / (y_top - bar_bot)
    px_per_h = plot_w / (PANEL_XRANGE[1] - PANEL_XRANGE[0])
    assert row_px >= PANEL_MIN_ROW_PX, f"{n} rows -> {row_px:.1f} px per row, too tight"

    # every drawn interval must fall inside the x range (nothing clipped)
    xs = [v for s in shapes if s["type"] == "rect" for v in (s["x0"], s["x1"])]
    assert min(xs) >= PANEL_XRANGE[0] and max(xs) <= PANEL_XRANGE[1], (min(xs), max(xs))

    for t in (0, PERIOD):
        shapes.append(dict(type="line", x0=t, x1=t, y0=bar_top, y1=y_top, xref="x", yref="y",
                           line=dict(color=COL_GUIDE, width=0.5), layer="below"))

    # RH phase bar: dominant cc_phase per time bin, labelled where it fits
    fs_ph = pt_px(FS_PHASE_PT)
    for ph, t0, t1 in bounds:
        shapes.append(dict(type="rect", x0=t0, x1=t1, y0=bar_bot, y1=bar_top, xref="x", yref="y",
                           fillcolor=CC_COLORS[ph], line_width=0))
        if (t1 - t0) * px_per_h >= 0.62 * fs_ph * len(ph) + 2:
            annos.append(dict(x=(t0 + t1) / 2, y=(bar_bot + bar_top) / 2, xref="x", yref="y",
                              text=f"<b>{ph}</b>", showarrow=False, xanchor="center",
                              yanchor="middle", font=dict(size=fs_ph, color=CC_TEXT[ph], family=FONT)))

    # colour key, in the top margin above the first row, left-aligned with 0 h
    # (which sits right of the panel-letter box in the top-left corner).
    # Line 1 (6 px from the panel top): the two fills.  Line 2 (15 px): the two
    # ticks, drawn as the same dashed 6 px stub they are in the rows.
    fs_key = pt_px(FS_LABEL_PT)
    x_0h = (0.0 - PANEL_XRANGE[0]) / (PANEL_XRANGE[1] - PANEL_XRANGE[0])
    for key_px, entries in (
            (6.0, ((None, None, "KD vs RH:"), ("fill", COL_ACC, "accumulation"),
                   ("fill", COL_DEP, "depletion"))),
            (15.0, ((None, None, "Ticks:"), ("tick", COL_ACC_TICK, "peak (max)"),
                    ("tick", COL_DEP_TICK, "trough (min)")))):
        key_y = 1.0 + (PANEL_MARGIN["t"] - key_px) / plot_h   # paper units above the plot
        x = x_0h - 2.0 / plot_w          # annotation text pads ~2 px: glyphs start at 0 h
        for kind, col, txt in entries:
            if kind == "fill":
                shapes.append(dict(type="rect", xref="paper", yref="paper", x0=x, x1=x + 6.0 / plot_w,
                                   y0=key_y - 3.0 / plot_h, y1=key_y + 3.0 / plot_h,
                                   fillcolor=col, line_width=0))
                x += 8.0 / plot_w
            elif kind == "tick":
                xt = x + 3.0 / plot_w
                shapes.append(dict(type="line", xref="paper", yref="paper", x0=xt, x1=xt,
                                   y0=key_y - 3.5 / plot_h, y1=key_y + 3.5 / plot_h,
                                   line=dict(color=col, width=0.8, dash="2px,1.5px")))
                x += 8.0 / plot_w
            annos.append(dict(xref="paper", yref="paper", x=x, y=key_y, xanchor="left",
                              yanchor="middle", showarrow=False, text=txt,
                              font=dict(size=fs_key, color=COL_TEXT, family=FONT)))
            x += (0.5 * fs_key * len(txt) + 6.0) / plot_w
        # the key line must end inside the panel (its estimated text width)
        assert x * plot_w - 6.0 <= plot_w + PANEL_MARGIN["r"] - 1, \
            f"colour key line at {key_px:g} px runs past the panel's right edge"

    fig = go.Figure(go.Scatter(x=[None], y=[None], showlegend=False))
    fig.update_layout(
        width=PANEL_W_PX, height=PANEL_H_PX, margin=dict(**PANEL_MARGIN, autoexpand=False),
        paper_bgcolor="white", plot_bgcolor="white",
        font=dict(family=FONT, color=COL_TEXT, size=pt_px(FS_TICK_PT)),
        shapes=shapes, annotations=annos, showlegend=False,
        xaxis=dict(range=list(PANEL_XRANGE), tickmode="array", tickvals=list(range(7)),
                   ticktext=[f"{k} h" for k in range(7)], ticks="outside", ticklen=2,
                   tickwidth=0.5, tickcolor="#888", tickfont=dict(size=pt_px(FS_TICK_PT)),
                   showgrid=False, zeroline=False, showline=False, fixedrange=True),
        yaxis=dict(range=[bar_bot, y_top], visible=False, fixedrange=True),
        meta=dict(version=version, ci=ci, z=round(z, 6), factors_with_peak=hits,
                  row_order=rows, empty_rows=empty, phase_bounds=[list(b) for b in bounds], row_px=round(row_px, 2)),
    )
    return fig, row_px


def build(version=PANEL_VERSION, ci=PANEL_CI):
    """The panel and its tables: (figure, curves, rows, phase bar)."""
    z = z_from_ci(ci)
    res, counts, missing = compute(version, z)
    if missing:
        raise FileNotFoundError(f"the panel needs annotations.{version} for {missing}")
    bounds = phase_bounds(version)
    rows, empty = panel_order(res)
    peaks = peaks_table(res, counts)
    peaks.insert(0, "version", version)
    peaks["ci_percent"] = ci
    peaks["z"] = round(z, 6)
    order = {f: i + 1 for i, f in enumerate(rows)}
    peaks.insert(1, "row", peaks["raw_name"].map(order))
    peaks = peaks.sort_values("row").reset_index(drop=True)
    curves = curves_table(res, version, ci, z)
    bar = pd.DataFrame(bounds, columns=["phase", "start_h", "end_h"])
    fig, row_px = panel_figure(res, bounds, version, ci, z)
    return fig, curves, peaks, bar, row_px
