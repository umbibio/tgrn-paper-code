"""Deviation from WT at equal time, delta_i, on the shared embedding (figure supp_density, panel C).

Code from the figure scripts of the paper (see src/tgrn_paper/NOTICE):
  supp/scripts/ccdev_core.py (copied there from Fig 2A, build_polar_deviation.py, also ported in
  stage 18c, fig2a_polar_deviation.py) and supp/scripts/build_cc_deviation_definition.py (item
  cc-deviation-definition).

  * cells      `annotations.nodupsPureCCA` JOIN `doublets` (singlet) JOIN `shared_embedding`
               (10-d scVI), time_error < 0.25 h. This is the shared-embedding cell set. It is not
               the Fig 2B set: the stored embedding lacks some cells of the final set.
  * reference  RH_221220.WT trajectory f_WT(t): embedding repeated at t-6 / t / t+6, 0.5 h
               centered rolling mean, 120-point grid, periodic cubic spline per scVI dimension
  * delta_i    || z_i - f_WT(t_i) ||, per cell, at the cell's own time
  * histogram  bins of 0.1 from 0 to 6.5, density=True (unit area), WT and HDAC3

Changes to the original:
  * Inputs: data/scrna/annotations, doublets and embedding of this repository (the same files as
    the original), read with legacy_csv (pandas 3.0 number parser).
  * Only the WT reference, the WT cells and the HDAC3 cells are computed (the cells of panel B of
    the item). The original computed all 21 KD libraries for a check against Fig 2A, the AAF1 row
    of its summary, the band fractions and the PCA of panel A of the item (scikit-learn). Panel C
    of the page does not show them. verify.py compares the HDAC3 values with the stored Fig 2A
    statistics.
  * The original assertion that delta_i equals the x_shift of Fig 2A (ccdev_core.x_shift) is kept.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline

import common
import density_ccdens

ANNOT = common.DATA / "scrna" / "annotations"
DOUBLETS = common.DATA / "scrna" / "doublets"
EMBEDDING = common.DATA / "scrna" / "embedding"

VERSION = "nodupsPureCCA"
WT_SAMPLE = "RH_221220.WT"
PERIOD = 6.0
EMB_COLS = [f"X_scVI_{i}" for i in range(1, 11)]
TIME_ERROR_MAX = 0.25
SMOOTH_HALF_WIDTH = 0.25
SPLINE_GRID = 120

KD = "HDAC3"
KD_DATASET = "HDAC3_RH.KD.2h"
BINS = np.linspace(0, 6.5, 66)


# ===========================================================================
# loading (ccdev_core.load_sample)
# ===========================================================================
def load_sample(sample):
    rd = density_ccdens._read_indexed
    ann = rd(ANNOT / f"{sample}.filtered10.annotations.{VERSION}.csv.gz")
    dbl = rd(DOUBLETS / f"{sample}.filtered10.doublets.csv.gz")
    emb = rd(EMBEDDING / f"{sample}.filtered10.shared_embedding.csv.gz")
    df = ann.join(dbl[["singlet"]], how="inner").join(emb, how="inner")
    df = df[df["singlet"].astype(bool) & (df["time_error"] < TIME_ERROR_MAX)]
    return df


# ===========================================================================
# reference trajectory, X_shift (ccdev_core, copied verbatim in logic)
# ===========================================================================
def periodic_reference_spline(df, half=SMOOTH_HALF_WIDTH, n_grid=SPLINE_GRID):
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
    assert (hi > lo).all()
    X_smooth = (cumsum[hi] - cumsum[lo]) / (hi - lo)[:, None]
    grid_closed = np.append(grid, PERIOD)
    X_closed = np.vstack([X_smooth, X_smooth[:1]])
    return CubicSpline(grid_closed, X_closed, bc_type="periodic", axis=0)


def x_shift(df, spline):
    t = df["time"].to_numpy(float) % PERIOD
    return np.linalg.norm(spline(t) - df[EMB_COLS].to_numpy(float), axis=1)


# ===========================================================================
# build_cc_deviation_definition
# ===========================================================================
def latent(df, spline):
    t = df["time"].to_numpy(float) % PERIOD
    Z = df[EMB_COLS].to_numpy(float)
    F = spline(t)
    return df.index.astype(str).to_numpy(), t, Z, F


def compute():
    """(histogram, summary): the tables of the item that panel C reads, at full precision."""
    ref = load_sample(WT_SAMPLE)
    spline = periodic_reference_spline(ref)
    assert np.linalg.norm(spline(0.0) - spline(PERIOD)) < 1e-9
    kd = load_sample(KD_DATASET)
    bw, tw, Zw, Fw = latent(ref, spline)
    bk, tk, Zk, Fk = latent(kd, spline)
    dw = np.linalg.norm(Zw - Fw, axis=1)
    dk = np.linalg.norm(Zk - Fk, axis=1)
    # identical to the values of Fig 2A (ccdev_core.x_shift)
    assert np.abs(x_shift(ref, spline) - dw).max() < 1e-12 and np.abs(x_shift(kd, spline) - dk).max() < 1e-12
    med_k, med_w = float(np.median(dk)), float(np.median(dw))
    hw, _ = np.histogram(dw, bins=BINS, density=True)
    hk, _ = np.histogram(dk, bins=BINS, density=True)
    hist = pd.DataFrame(dict(bin_lo=BINS[:-1], bin_hi=BINS[1:], density_wt=hw, density_kd=hk))
    summ = pd.DataFrame([dict(library="WT", n_cells=len(dw), median_delta=med_w),
                         dict(library=KD, n_cells=len(dk), median_delta=med_k)])
    return hist, summ
