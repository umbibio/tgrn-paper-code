"""Fig 2B densities at stricter qc_score cutoffs (figure supp_density, panel B).

Code from the figure scripts of the paper: supp/scripts/build_qc_threshold_occupancy.py (item
qc-threshold-occupancy, see src/tgrn_paper/NOTICE).

Cell set: the Fig 2B and network cells (singlet, time_error < 0.25 h, `nodupsPureCCA`), all of
which have qc_score > 0.9. For each cutoff in QC_CUTS the cells with qc_score > cutoff are kept,
with their stored per-cell `time` (no new transfer, no new calibration), and the Fig 2B density
is computed again: von Mises KDE (bw 0.5 h, 513-point grid) with the analytic band at nominal
n = 2000, 85 %. KD - WT differences are formed at MATCHED cutoffs (KD and WT both subset) and,
for the tables only, against the WT baseline (WT at 0.90). Accumulation and depletion use the
Fig 2B rule diff -/+ (s_KD + s_WT), 0 excluded.

Changes to the original:
  * compute() is that of the original. tables() is write_tables() of the original without the
    density table (no panel uses it). It returns the tables instead of writing CSV files.
  * The figures of the item build (member figures, grids, summary) are not made. The page layout
    draws panel B from the tables (density_render.threshold_grid).
  * The original checked the 0.90 calls against the Fig 2B peak table. verify.py of this stage
    keeps that check (checks_density.py).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

import density_ccdens as C

ID = "qc-threshold-occupancy"
QC_CUTS = [0.90, 0.925, 0.95, 0.975]
BASE = QC_CUTS[0]


# ===========================================================================
# compute
# ===========================================================================
def compute():
    datasets = [C.WT_DATASET] + C.KD_DATASETS
    cells = {d: C.load_cells(d) for d in datasets}
    dens = {}
    for d in datasets:
        for c in QC_CUTS:
            t = cells[d].loc[cells[d]["qc_score"] > c, "time"].to_numpy(float)
            grid, mu, s = C.kde_nominal(t, C.PANEL_CI)
            dens[(d, c)] = dict(mu=mu, s=s, n=len(t))
    res = {}
    for d in C.KD_DATASETS:
        for c in QC_CUTS:
            k = dens[(d, c)]
            for comp, cw in (("matched", c), ("wt_baseline", BASE)):
                w = dens[(C.WT_DATASET, cw)]
                res[(d, c, comp)] = C.compare(grid, k["mu"], k["mu"] - k["s"], k["mu"] + k["s"],
                                              w["mu"], w["mu"] - w["s"], w["mu"] + w["s"])
    bounds = C.phase_bounds(cells[C.WT_DATASET])
    return grid, cells, dens, res, bounds


def order_of(res):
    """The panel order: Fig 2B order of the 0.90 matched calls (main() of the original)."""
    return C.fig2d_order({d: res[(d, BASE, "matched")] for d in C.KD_DATASETS})


# ===========================================================================
# tables
# ===========================================================================
def tables(grid, cells, dens, res, bounds, order):
    """n_cells, diff, regions, summary and phase_bar tables, with the rounding of the original."""
    datasets = [C.WT_DATASET] + order
    n_rows, df_rows, rg_rows, sm_rows = [], [], [], []
    for d in datasets:
        f = C.factor_of(d)
        for c in QC_CUTS:
            v = dens[(d, c)]
            n_rows.append(dict(dataset=d, factor=f, qc_min=c, n_cells=v["n"],
                               frac_of_baseline=round(v["n"] / dens[(d, BASE)]["n"], 4)))
            delta = np.abs(v["mu"] - dens[(d, BASE)]["mu"]).max()
            row = dict(dataset=d, factor=f, qc_min=c, n_cells=v["n"],
                       frac_of_baseline=round(v["n"] / dens[(d, BASE)]["n"], 4),
                       max_abs_delta_density_per_h=round(float(delta), 5),
                       max_abs_delta_pct_of_uniform=round(float(delta * C.PERIOD * 100), 2))
            if d != C.WT_DATASET:
                for comp in ("matched", "wt_baseline"):
                    r = res[(d, c, comp)]
                    ch = (C.call_vector(r) != C.call_vector(res[(d, BASE, "matched")]))
                    row[f"pct_cycle_call_changed_{comp}"] = round(100 * float(ch.mean()), 2)
                    wc = c if comp == "matched" else BASE
                    call = np.where(r["above"], "accumulation", np.where(r["below"], "depletion", "none"))
                    df_rows.append(pd.DataFrame(dict(
                        dataset=d, factor=f, comparison=comp, qc_min=c, wt_qc_min=wc,
                        time_h=np.round(grid, 6), diff_per_h=np.round(r["diff"], 7),
                        band_per_h=np.round(dens[(d, c)]["s"] + dens[(C.WT_DATASET, wc)]["s"], 7),
                        call=call)))
                    for kind, mask in (("accumulation", r["above"]), ("depletion", r["below"])):
                        for a, b in C.segments(mask, grid):
                            rg_rows.append(dict(dataset=d, factor=f, comparison=comp, qc_min=c,
                                                wt_qc_min=wc, call=kind, start_h=round(a, 4),
                                                end_h=round(b, 4), wraps=bool(a > b)))
                r = res[(d, c, "matched")]
                row.update(accumulation_h=round(r["acc_h"], 3), depletion_h=round(r["dep_h"], 3),
                           has_peak=r["has_peak"], peak_time_h=round(r["peak_time"], 3),
                           has_trough=r["has_trough"], trough_time_h=round(r["trough_time"], 3))
            sm_rows.append(row)
    phases = pd.DataFrame(bounds, columns=["phase", "start_h", "end_h"])
    return (pd.DataFrame(n_rows), pd.concat(df_rows, ignore_index=True), pd.DataFrame(rg_rows),
            pd.DataFrame(sm_rows), phases)
