"""Cell-cycle density of the Fig 2B cell set: von Mises KDE, band and KD - WT calls (figure supp_density).

Code from the figure scripts of the paper: supp/scripts/ccdens_core.py (see src/tgrn_paper/NOTICE).
That file copies the density method of Fig 2B (the Fig2D panel of the figure build):

  * periodic von Mises KDE of the per-cell `time` (0-6 h), bandwidth 0.5 h,
    kappa = (T / (2 pi bw))**2, on a 2**9 + 1 point closed grid.
  * band half-width s = z * sqrt(var / 2000), with a FIXED nominal n = 2000, not the real cell
    count. z = norm.ppf(0.5 + ci/200), 85 % -> 1.4395.
  * KD vs WT: diff = mu_KD - mu_WT, band = s_KD + s_WT. Accumulation where diff - band > 0,
    depletion where diff + band < 0.

Cells: singlets (Scrublet AND scDblFinder) with time_error < 0.25 h under the `nodupsPureCCA`
annotation (the Fig 2B and network set). qc_score is joined per barcode.

Changes to the original:
  * Inputs: data/scrna/annotations and data/scrna/doublets of this repository (the same files as
    the original). The original took qc_score from the per-cell supplementary tables (7
    significant digits). This module takes qc_score from data/scrna/h5ad_extract/filtered10_obs.tsv.gz
    and writes it with 7 significant digits, which gives the same text as those tables for all
    249,877 cells. The CSV files are read with legacy_csv (pandas 3.0 number parser), because
    pandas 3.1 reads about 37,000 `time` values 1 ulp differently.
  * factor_of() uses the fixed names (_CANON). The original first looked in a member table of the
    figure folder, which has the same names.
  * The font name comes from tgrn_paper.figures.fonts. The kaleido shim is not imported here
    (common.export_plotly does that).
  * Removed, because no panel of this stage uses them: kde_bootstrap, short_name, export and the
    path constants of other figure builds. load_cells keeps its tables in a cache for one run.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.special import i0
from scipy.stats import norm

import common
import legacy_csv
from tgrn_paper.figures.fonts import PLOTLY_FONT as FONT

ANNOT = common.DATA / "scrna" / "annotations"
DOUBLETS = common.DATA / "scrna" / "doublets"
OBS = common.DATA / "scrna" / "h5ad_extract" / "filtered10_obs.tsv.gz"

ANNOT_VERSION = "nodupsPureCCA"
WT_DATASET = "RH_221220.WT"
# KD datasets in the Fig2D script's KD_FACTORS order (raw on-disk prefixes).
# The order matters only for breaking ties in peak time (stable sort), as in Fig2D.
KD_DATASETS = [
    "AAF1_RH.KD.2h", "AP2III-2_RH.KD.2h.260110", "AP2IX-5_RH.KD.2h", "AP2IX-7_RH.KD.2h",
    "AP2VIII-7_RH.KD.2h.260110", "AP2VIIa-6_RH.KD.2h.260110", "AP2X-7_RH.KD.2h.260110",
    "AP2XI-4_RH.KD.2h.260110", "AP2XI-5_RH.KD.2h", "AP2XII-2_RH.KD.2h", "AP2XII-8_RH.KD.2h",
    "AP2XII-9_RH.KD.2h.250630", "ASF1_RH.KD.2h", "HDAC3_RH.KD.2h", "HDAC5_RH.KD.2h",
    "HP1_RH.KD.2h", "MORC_RH.KD.2h", "MYB3_RH.KD.2h", "MYBX_RH.KD.2h.260110",
    "MYBY_RH.KD.2h.260110", "SNIP1_RH.KD.2h",
]
_CANON = {"HP1": "EPL1", "MYBX": "Cdc5", "MYBY": "DMAP1"}

T_RANGE = (0.0, 6.0)
PERIOD = 6.0
N_GRID = 2**9 + 1
BANDWIDTH = 0.5
OPERATIONAL_SAMPLE_SIZE = 2000
TIME_ERROR_MAX = 0.25
PANEL_CI = 85.0
PHASE_BIN_H = 0.1
CC_PHASES = ["G1a", "G1b", "S", "M", "C"]

# ---- style (Fig2D) --------------------------------------------------------
COL_TEXT = "#1a1a1a"
COL_MUTED = "#555555"
COL_ACC = "rgba(0,128,0,0.30)"
COL_DEP = "rgba(128,0,128,0.30)"
COL_ACC_TICK = "rgb(0,128,0)"
COL_DEP_TICK = "rgb(128,0,128)"
COL_KD = "#2a6fb0"                      # Fig2D line colour
COL_KD_BAND = "rgba(42,111,176,0.30)"
COL_WT = "#3a3a3a"
COL_WT_BAND = "rgba(60,60,60,0.22)"
COL_GUIDE = "rgba(0,0,0,0.18)"
CC_COLORS = {"G1a": "#4a3aa7", "G1b": "#2a78d6", "S": "#1baf7a",
             "M": "#eda100", "C": "#e34948"}
CC_TEXT = {"G1a": "#ffffff", "G1b": "#ffffff", "S": "#ffffff",
           "M": "#1a1a1a", "C": "#ffffff"}
IMG_SCALE = 3.2

_CACHE: dict = {}


def pt_px(pt):
    return round(pt * 4 / 3, 2)


def z_from_ci(ci: float) -> float:
    return float(norm.ppf(0.5 + ci / 200))


# ===========================================================================
# names
# ===========================================================================
def factor_of(dataset: str) -> str:
    if dataset == WT_DATASET:
        return "WT"
    raw = dataset.split("_", 1)[0]
    return _CANON.get(raw, raw)


# ===========================================================================
# data
# ===========================================================================
def _read_indexed(path) -> pd.DataFrame:
    """read_csv(path, index_col=0) with the float columns parsed as pandas 3.0 parsed them."""
    df = legacy_csv.read_csv(path)
    return df.set_index(df.columns[0])


def _qc_scores() -> pd.DataFrame:
    """library, barcode, qc_score with 7 significant digits (the text of the per-cell tables)."""
    if "obs" not in _CACHE:
        o = pd.read_csv(OBS, sep="\t", usecols=["library", "barcode", "qc_score"])
        o["qc_score"] = [legacy_csv.legacy_float(f"{q:.7g}") for q in o["qc_score"].to_numpy(float)]
        _CACHE["obs"] = o
    return _CACHE["obs"]


def load_cells(dataset: str) -> pd.DataFrame:
    """Fig2D cell set (singlet, time_error < 0.25, nodupsPureCCA) + qc_score."""
    if ("cells", dataset) in _CACHE:
        return _CACHE[("cells", dataset)]
    ann = _read_indexed(ANNOT / f"{dataset}.filtered10.annotations.{ANNOT_VERSION}.csv.gz")
    dbl = _read_indexed(DOUBLETS / f"{dataset}.filtered10.doublets.csv.gz")
    df = ann.join(dbl[["singlet"]], how="left")
    df = df[df["singlet"].fillna(False).astype(bool) & (df["time_error"] < TIME_ERROR_MAX)]
    o = _qc_scores()
    pc = o.loc[o["library"] == dataset, ["barcode", "qc_score"]].set_index("barcode")
    df = df.join(pc, how="left")
    if df["qc_score"].isna().any():
        raise ValueError(f"{dataset}: {df['qc_score'].isna().sum()} cells without qc_score")
    out = df[["cc_phase", "time", "time_error", "qc_score"]]
    _CACHE[("cells", dataset)] = out
    return out


def phase_bounds(wt_cells: pd.DataFrame, bin_h: float = PHASE_BIN_H):
    """Fig2D phase bar: dominant WT cc_phase per bin_h time bin, merged into runs."""
    df = wt_cells[wt_cells["cc_phase"].isin(CC_PHASES)]
    n_bins = int(round(PERIOD / bin_h))
    idx = np.clip(((df["time"].to_numpy(float) - T_RANGE[0]) / bin_h).astype(int), 0, n_bins - 1)
    counts = np.stack([np.bincount(idx[df["cc_phase"].to_numpy() == p], minlength=n_bins)
                       for p in CC_PHASES], axis=1)
    runs = []
    for i, k in enumerate(counts.argmax(axis=1)):
        t0, t1 = T_RANGE[0] + i * bin_h, T_RANGE[0] + (i + 1) * bin_h
        if runs and runs[-1][0] == CC_PHASES[k]:
            runs[-1][2] = t1
        else:
            runs.append([CC_PHASES[k], t0, t1])
    return [(p, round(a, 6), round(b, 6)) for p, a, b in runs]


# ===========================================================================
# KDE
# ===========================================================================
def kernel_matrix(times, bandwidth=BANDWIDTH, n_grid=N_GRID):
    values = np.asarray(times, float)
    grid = np.linspace(T_RANGE[0], T_RANGE[1], n_grid)
    kappa = (PERIOD / (2 * np.pi * bandwidth)) ** 2
    W = np.exp(kappa * np.cos(2 * np.pi * (grid[None, :] - values[:, None]) / PERIOD)) / (PERIOD * i0(kappa))
    return grid, W


def kde_nominal(times, ci=PANEL_CI):
    """(grid, mu, halfwidth) with Fig2D's analytic band at nominal n = 2000."""
    grid, W = kernel_matrix(times)
    mu = W.mean(axis=0)
    var = W.var(axis=0, ddof=1)              # == diag(np.cov(W, rowvar=False))
    s = np.sqrt(var / OPERATIONAL_SAMPLE_SIZE) * z_from_ci(ci)
    return grid, mu, s


# ===========================================================================
# calls
# ===========================================================================
def calls_from_bands(mu_kd, lo_kd, hi_kd, mu_wt, lo_wt, hi_wt):
    """Accumulation where KD band lies wholly above the WT band, depletion below.

    For symmetric bands (lo = mu - s) this is exactly Fig2D's
    diff - (s_KD + s_WT) > 0 / diff + (s_KD + s_WT) < 0."""
    above = lo_kd > hi_wt
    below = hi_kd < lo_wt
    return above, below


def compare(grid, mu_kd, lo_kd, hi_kd, mu_wt, lo_wt, hi_wt):
    above, below = calls_from_bands(mu_kd, lo_kd, hi_kd, mu_wt, lo_wt, hi_wt)
    diff = mu_kd - mu_wt
    i_pk, i_tr = int(np.argmax(diff)), int(np.argmin(diff))
    dx = grid[1] - grid[0]
    return dict(grid=grid, diff=diff, above=above, below=below,
                has_peak=bool(above[i_pk]), argmax_time=float(grid[i_pk]),
                peak_time=float(grid[i_pk]) if above[i_pk] else np.nan,
                has_trough=bool(below[i_tr]), argmin_time=float(grid[i_tr]),
                trough_time=float(grid[i_tr]) if below[i_tr] else np.nan,
                acc_h=float(above[:-1].sum() * dx), dep_h=float(below[:-1].sum() * dx))


def call_vector(r):
    """Per grid point (open grid, 512 points): +1 accumulation, -1 depletion, 0 none."""
    return r["above"][:-1].astype(int) - r["below"][:-1].astype(int)


def segments(mask, grid):
    """Contiguous True runs as (t_start, t_end), merging the 6 h -> 0 h wrap
    (a wrapping run has t_start > t_end).  Copied from Fig2D."""
    m = mask[:-1]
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


def split_wrap(seg):
    a, b = seg
    return [(a, b)] if a <= b else [(a, PERIOD), (0.0, b)]


def fig2d_order(res: dict) -> list[str]:
    """Fig2D strip order: factors with a peak, earliest peak first (stable on
    KD_DATASETS order); the factors without a peak (not in Fig2D) follow,
    alphabetically by display name."""
    hits = sorted([d for d in KD_DATASETS if res[d]["has_peak"]], key=lambda d: res[d]["peak_time"])
    rest = sorted([d for d in KD_DATASETS if not res[d]["has_peak"]], key=lambda d: factor_of(d).lower())
    return hits + rest


# ===========================================================================
# plotting helpers
# ===========================================================================
def call_shapes(r, xref, yref_domain, y0=0.0, y1=1.0):
    shapes = []
    for mask, col in ((r["above"], COL_ACC), (r["below"], COL_DEP)):
        for seg in segments(mask, r["grid"]):
            for x0, x1 in split_wrap(seg):
                shapes.append(dict(type="rect", x0=x0, x1=x1, y0=y0, y1=y1, xref=xref,
                                   yref=yref_domain, fillcolor=col, line_width=0, layer="below"))
    return shapes


def tick_shapes(r, xref, yref_domain, y0=0.0, y1=1.0, width=0.8):
    shapes = []
    if r["has_peak"]:
        shapes.append(dict(type="line", x0=r["peak_time"], x1=r["peak_time"], y0=y0, y1=y1,
                           xref=xref, yref=yref_domain,
                           line=dict(color=COL_ACC_TICK, width=width, dash="2px,1.5px")))
    if r["has_trough"]:
        shapes.append(dict(type="line", x0=r["trough_time"], x1=r["trough_time"], y0=y0, y1=y1,
                           xref=xref, yref=yref_domain,
                           line=dict(color=COL_DEP_TICK, width=width, dash="2px,1.5px")))
    return shapes


def phase_bar_shapes(bounds, xref, yref, y0, y1):
    return [dict(type="rect", x0=t0, x1=t1, y0=y0, y1=y1, xref=xref, yref=yref,
                 fillcolor=CC_COLORS[ph], line_width=0) for ph, t0, t1 in bounds]


def phase_bar_labels(bounds, xref, yref, y, px_per_h, fs_pt=6.0):
    fs = pt_px(fs_pt)
    out = []
    for ph, t0, t1 in bounds:
        if (t1 - t0) * px_per_h >= 0.62 * fs * len(ph) + 2:
            out.append(dict(x=(t0 + t1) / 2, y=y, xref=xref, yref=yref, text=f"<b>{ph}</b>",
                            showarrow=False, xanchor="center", yanchor="middle",
                            font=dict(size=fs, color=CC_TEXT[ph], family=FONT)))
    return out


def band_trace(grid, lo, hi, fill, name=None, legendgroup=None):
    import plotly.graph_objects as go
    return go.Scatter(x=np.r_[grid, grid[::-1]], y=np.r_[hi, lo[::-1]], fill="toself",
                      fillcolor=fill, line_width=0, hoverinfo="skip", showlegend=False,
                      line_simplify=False, name=name, legendgroup=legendgroup)
