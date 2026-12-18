"""The tables of the clock reference trajectory that the placed clock panels read.

Code from the figure scripts of the paper: supp/scripts/build_cc_clock_reference_trajectory.py
(build_tables(), see src/tgrn_paper/NOTICE). Only the code of the tables that the panels of supp_clock
read is kept: the cells on PC1 to PC4 (cells_pc_time.csv.gz) and the whole hours on the clock curve
(hour_marks.csv). The changes:

- The inputs are the fixed inputs of data/supp_figures/supp_clock/ (extract_clock.py): the cells
  (barcode, PC1 to PC3, time) of the clock rerun, and the clock curve of the item table
  (clock_curve.csv.gz, written with 6 significant digits). The clock rerun (sclab 0.4.2) and the map
  from pseudotime to hours are not in this repository, so the time_h column of the curve is a fixed
  input.
- hour_marks() finds the whole hours on the item curve table. The original found them on the curve
  before it wrote the table. The item table holds the same values with 6 significant digits, so the
  result is the same (the check of verify.py compares it with the item hour_marks.csv).
- The original assertion on the clock (PCs 1 to 4, 6,985 cells) is kept in load_clock().
- Removed: snr.csv, cells_initial_order.csv.gz, the reproduction check against the seminar caches
  and the drawing of the item figure (not placed).
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd

import clock_common as C
import legacy_csv


def load_clock():
    """The cells (index barcode, columns PC1, PC2, PC3, time) and the settings of the clock rerun."""
    cells = C.read_csv(C.INPUTS / "clock_cells.csv.gz", index_col=0)
    misc = json.loads((C.INPUTS / "clock_misc.json").read_text())
    assert misc["pcs_used"] == [1, 2, 3, 4] and len(cells) == 6985
    return cells, misc


def load_curve():
    """The clock curve of the item table: time_h, PC1 to PC4 at 2,001 points."""
    return C.read_csv(C.INPUTS / "clock_curve.csv.gz")


def hour_marks(cu):
    marks = []
    for k in range(6):
        i = int(np.argmin(np.abs(C.cdiff(cu["time_h"], k))))
        marks.append(dict(hour=k, curve_index=i, time_h=cu["time_h"][i], **{f"PC{p}": cu[f"PC{p}"][i]
                                                                             for p in range(1, 5)}))
    return pd.DataFrame(marks)


def hour_marks_table(cu):
    """hour_marks.csv as the overview build read it (written with 6 significant digits)."""
    return legacy_csv.roundtrip(hour_marks(cu), float_format="%.6g")


def cells_pc_time(cells):
    """PC1, PC2 and time of the WT cells, as the item table cells_pc_time.csv.gz has them (6 significant
    digits). Only the columns that the panels read: the item table also has PC3, PC4, pseudotime and
    residual."""
    pc = cells[["PC1", "PC2", "time"]].rename(columns={"time": "time_h"})
    pc.insert(0, "library", "WT")
    pc = pc.reset_index()
    return legacy_csv.roundtrip(pc, float_format="%.6g")
