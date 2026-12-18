"""Constants and the outcome rule of the cell quality-control panels (figure supp_scrna_qc).

Origin: supp/scripts/sm1qc_common.py of the figure scripts of the paper (see src/tgrn_paper/NOTICE).
Changes:
- Only the constants, outcome() and fmt_n() are kept. They are unchanged.
- Removed: the paths of the figure workspace, mpl_setup(), save(), panel_letter() and the readers
  cell_scores(), nb00(), stage_counts() and thresholds(). The stage reads the data of the repository
  with scrna_qc_data.py.
"""
from __future__ import annotations

import numpy as np

# the three example libraries, always in this order
LIBS = [("WT", "RH_221220.WT"), ("AP2IX-5", "AP2IX-5_RH.KD.2h"), ("AP2X-7", "AP2X-7_RH.KD.2h.260110")]
LABELS = [lab for lab, _ in LIBS]
DS = dict(LIBS)

Q_LINES = (0.8, 0.9, 0.95)
Q_FINAL = 0.9
N_MIN = 100

# colors (as in scrna-qc-filtering)
C_KEEP = "#2a78d6"      # retained, q > 0.9
C_MID = "#eb6834"       # candidate cell, q <= 0.9
C_BG = "#a3a19b"        # background component
C_FLOOR = "#5b2a86"     # cell component removed by the UMI floor
C_TEXT = "#1a1a1a"
C_MUTED = "#5f5e5a"
C_THR = "#c62828"
LS_FINAL = (0, (3, 2))   # q = 0.9, n_min
LS_AUX = (0, (1, 1.5))   # q = 0.8, 0.95, N_min

MM = 1 / 25.4


def fmt_n(x):
    return f"{int(round(x)):,}"


def outcome(df):
    """background (mixture background component), floor (cell component but <= N_MIN UMIs),
    candidate_below (candidate, q <= 0.9), retained (candidate, q > 0.9)."""
    cellc = df["gmm_label"].to_numpy() == 0
    pre = df["passed_prefilter"].to_numpy(bool)
    keep = df["passed_qc"].to_numpy(bool)
    out = np.where(~cellc, "background", np.where(~pre, "floor", np.where(keep, "retained", "candidate_below")))
    assert ((df["qc_score"].to_numpy() > Q_FINAL) == keep)[pre].all()
    return out
