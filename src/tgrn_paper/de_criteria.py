"""The DE gene rule of the paper (see src/tgrn_paper/NOTICE).

A gene in one contrast (a time window or the bulk test of one knockdown) is differentially
expressed (a DEG) when, with strict inequalities:

    p_adj (BH FDR)                            < FDR_MAX  (0.05)
    |Qbar| (pooled log2 fold change)          > LFC_MIN  (1)
    max(pct_expr_cnd, pct_expr_ref)           > PCT_MIN  (0.05, the detection fraction)

Up in the knockdown is Qbar > 0. Down in the knockdown is Qbar < 0.

This is not the DE gate of the network edges (adj_p <= fdr, |logFC| >= L, pct >= P, |t| >= 2).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

FDR_MAX = 0.05
LFC_MIN = 1.0
PCT_MIN = 0.05
LOGFC_COL = "Qbar"


def detection(d: pd.DataFrame) -> pd.Series:
    """The detection fraction: the higher of the KD and WT fractions of expressing cells (NaN is 0)."""
    return np.maximum(d["pct_expr_cnd"].fillna(0.0), d["pct_expr_ref"].fillna(0.0))


def de_mask(d: pd.DataFrame, fdr_max: float = FDR_MAX, lfc_min: float = LFC_MIN,
            pct_min: float = PCT_MIN) -> pd.Series:
    """True for the DEG rows of a pooled DE table (columns p_adj, Qbar, pct_expr_cnd, pct_expr_ref)."""
    return (d["p_adj"] < fdr_max) & (d[LOGFC_COL].abs() > lfc_min) & (detection(d) > pct_min)
