"""The phase composition along assigned time and the median time of each phase label (WT reference).

Code from the figure scripts of the paper: supp/scripts/build_cc_clock_hours_phase.py (build_tables(),
see src/tgrn_paper/NOTICE). Only the code of phase_composition.csv and phase_summary.csv is kept. The
calculation is unchanged. The changes:

- The stored reference table (time and phase label of the 6,985 WT cells) is a fixed input in
  data/supp_figures/supp_clock/.
- tables() returns the two tables as the original wrote them (5 and 4 significant digits) and read
  again, which is what the panel of the page layout read.
- Removed: the pseudotime density, the map from pseudotime to hours (sclab), the marker genes, the
  reproduction check and the drawing of the item figure (not placed).
"""
from __future__ import annotations

import io

import numpy as np
import pandas as pd

import clock_common as C
import legacy_csv


def compute():
    ref = C.ref_table()
    edges = np.arange(0, 6.0001, 0.25)
    b = np.clip(np.digitize(ref["time"], edges) - 1, 0, 23)
    comp = pd.crosstab(b, ref["cc_phase"]).reindex(columns=C.PHASES, fill_value=0)
    comp.index = pd.Index(0.5 * (edges[1:] + edges[:-1]), name="bin_center_h")
    frac = comp.div(comp.sum(axis=1), axis=0)
    out = comp.add_prefix("n_").join(frac.add_prefix("fraction_"))
    ps = pd.DataFrame({"phase": C.PHASES,
                       "n_cells": [int((ref["cc_phase"] == p).sum()) for p in C.PHASES],
                       "median_time_h": [ref.loc[ref["cc_phase"] == p, "time"].median() for p in C.PHASES]})
    return out, ps


def _written(df, index, fmt):
    buf = io.StringIO()
    df.to_csv(buf, index=index, float_format=fmt)
    buf.seek(0)
    return legacy_csv.read_csv(buf)


def tables():
    """(phase_composition, phase_summary) as the files phase_composition.csv and phase_summary.csv."""
    out, ps = compute()
    return _written(out, True, "%.5g"), _written(ps, False, "%.4g")
