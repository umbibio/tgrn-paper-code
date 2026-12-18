"""The WT self-mapping: the stored transferred time and phase of each WT cell against the stored WT clock.

Code from the figure scripts of the paper: supp/scripts/build_cc_clock_transfer.py (build_tables(),
see src/tgrn_paper/NOTICE). Only the code of wt_self_mapping.csv.gz is kept. The calculation is
unchanged. The changes:

- Inputs: the WT annotation of data/scrna/annotations/ (transferred time, phase and time error) and
  the stored reference table (fixed input in data/supp_figures/supp_clock/).
- table() returns the table as the original wrote it (6 significant digits) and read again, which
  is what the panels of the page layout read. compute() also returns the statistics with full
  precision.
- Removed: the UMAP of the transfer rerun (scikit-learn, sclab), the time-error summary of AP2XII-8,
  the worked example, the reproduction check and the drawing of the item figure (not placed).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

import clock_common as C
import legacy_csv


def compute():
    ref = C.ref_table()
    swt = C.read_csv(C.annot_path(C.WT), index_col=0)
    j = swt.join(ref, rsuffix="_ref", how="inner")
    dt = C.cdiff(j["time"], j["time_ref"])
    sm = pd.DataFrame({"barcode": j.index, "time_h_reference": j["time_ref"], "time_h_transferred": j["time"],
                       "circular_difference_h": dt, "phase_reference": j["cc_phase_ref"].astype(str),
                       "phase_transferred": j["cc_phase"].astype(str), "time_error_h": j["time_error"]})
    self_stats = dict(n=len(j), mean_abs_circular_h=float(np.abs(dt).mean()),
                      q95_abs_circular_h=float(np.quantile(np.abs(dt), 0.95)),
                      mean_abs_noncircular_h=float(np.abs(j["time"] - j["time_ref"]).mean()),
                      phase_agreement_pct=float(100 * (j["cc_phase"].astype(str) == j["cc_phase_ref"].astype(str))
                                                .mean()))
    return sm, self_stats


def table():
    """wt_self_mapping.csv.gz as the panels of the page layout read it."""
    sm, _ = compute()
    return legacy_csv.roundtrip(sm, float_format="%.6g")
