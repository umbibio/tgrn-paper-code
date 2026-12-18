"""Figure supp_density, "Cell-cycle density and deviation from WT": panels A, B and C.

  A  Cell-cycle density of HDAC3 and AAF1 against WT, with the 85 % bands at nominal n = 2,000 and
     the accumulation and depletion intervals (plotly, item cc-density-vs-wt-examples, whole).
  B  KD - WT density of the 21 factors at matched qc_score cutoffs (0.90, 0.925, 0.95, 0.975),
     with the calls per cutoff (matplotlib, page-layout drawing density_threshold).
  C  delta_i of WT and HDAC3 cells against the WT reference trajectory in the shared embedding
     (matplotlib, page-layout drawing density_delta).

All values are computed again from data/scrna (annotations, doublets, shared embedding and the
qc_score of h5ad_extract). B and C are drawn from the tables as the original build wrote them
(rounded), read back with the pandas 3.0 number parser, because the original drawings read
those CSV files.
"""
from __future__ import annotations

import common
import legacy_csv

KEY = "supp_density"
TITLE = "Cell-cycle density and deviation from WT"
PANELS = {
    "supp_density_A": ("cc-density-vs-wt-examples", "plotly", 3.2, None),
    "supp_density_B": ("density_threshold", None, 600, 600),
    "supp_density_C": ("density_delta", None, 600, 600),
}
ITEM_DPI = {"density_threshold": (600, 600), "density_delta": (600, 600)}

FIG = f"{KEY} ({TITLE})"


def panel_a() -> None:
    import density_examples as E
    E.LETTERS = bool(common.RUN["items"])     # the item figure has its letters, the panel has none
    grid, dens, res, bounds = E.compute()
    dtab, dif, intervals, pk, phases = E.tables(grid, dens, res, bounds)
    common.export_plotly(E.figure(grid, dens, res, bounds), "supp_density_A")
    p = f"{FIG}, panel A"
    common.write_tsv(dtab, "supp_density_A.tsv", [
        f"{p}: cell-cycle density along the transferred time, WT (both plots), HDAC3 (top) and AAF1 (bottom).",
        "Cells: singlets (Scrublet and scDblFinder) with time_error < 0.25 h, nodupsPureCCA annotation (the Fig 2B cell set).",
        "Density: periodic von Mises KDE of the time, bandwidth 0.5 h, 513 grid points from 0 to 6 h. The band is mu +/- s, "
        "s = 1.4395 sqrt(var / 2000): the 85% band at a nominal n of 2,000 cells, not the real cell count.",
        "dataset, factor, condition (KD or WT). time_h: grid time (h, 6 decimals). density_per_h: mu (1/h). band_lo_per_h, "
        "band_hi_per_h: mu - s, mu + s. band_halfwidth_per_h: s (7 decimals). n_cells: cells of the library.",
        "The plotted values are in supp_density_A.json at full precision.",
    ])
    common.write_tsv(dif, "supp_density_A_difference.tsv", [
        f"{p}: KD - WT density and the call at each grid time, HDAC3 and AAF1.",
        "diff_per_h: mu_KD - mu_WT (1/h). summed_band_per_h: s_KD + s_WT (7 decimals).",
        "call: accumulation where diff > s_KD + s_WT (green), depletion where diff < -(s_KD + s_WT) (purple), else none.",
    ])
    common.write_tsv(intervals, "supp_density_A_intervals.tsv", [
        f"{p}: the shaded intervals (accumulation green, depletion purple). AAF1 has none.",
        "start_h, end_h, duration_h: the interval in h (4 decimals). wraps: True if the interval runs over 6 h to 0 h.",
    ])
    common.write_tsv(pk, "supp_density_A_peaks.tsv", [
        f"{p}: peak and trough of KD - WT, and summary values, per KD library.",
        "n_cells, n_cells_wt: cells of the KD and of WT (the labels above each plot).",
        "has_peak, peak_time_h: the time of the largest KD - WT if it is in an accumulation interval (the green dashed tick). "
        "has_trough, trough_time_h: the same for the smallest KD - WT and depletion.",
        "The other columns: the largest and smallest differences and densities (1/h), with their times (h), and "
        "accumulation_h, depletion_h: the total length of the intervals (h).",
    ])
    common.write_tsv(phases, "supp_density_A_phases.tsv", [
        f"{p}: the phase strip under each plot. The most frequent cc_phase of the WT cells per 0.1 h bin, joined into runs.",
        "phase, start_h, end_h (h).",
    ])
    print(f"supp_density_A: WT {dens['RH_221220.WT']['n']:,} cells, "
          + ", ".join(f"{E.C.factor_of(d)} {dens[d]['n']:,} cells" for _, d in E.EXAMPLES))


def panel_b() -> None:
    import density_render as R
    import density_threshold as T
    grid, cells, dens, res, bounds = T.compute()
    order = T.order_of(res)
    ncell, diff, reg, summ, phases = T.tables(grid, cells, dens, res, bounds, order)
    # the drawing read diff_by_threshold.csv.gz, regions_by_threshold.csv and phase_bar.csv
    diff, reg, phases = (legacy_csv.roundtrip(diff), legacy_csv.roundtrip(reg), legacy_csv.roundtrip(phases))
    summ = legacy_csv.roundtrip(summ)
    common.emit("density_threshold", R.threshold_grid(diff, reg, phases))
    m = diff[diff["comparison"] == "matched"].drop(columns="comparison")
    r = reg[reg["comparison"] == "matched"].drop(columns="comparison")
    p = f"{FIG}, panel B"
    common.write_tsv(m, "supp_density_B.tsv", [
        f"{p}: KD - WT density of the 21 factors when the KD and the WT cells are both subset at qc_score > qc_min.",
        "Cells: the Fig 2B cell set (singlet, time_error < 0.25 h), all with qc_score > 0.90. qc_min: 0.90, 0.925, 0.95, 0.975 "
        "(line colors light to dark orange). wt_qc_min: the cutoff of the WT cells (equal to qc_min).",
        "Density: as Fig 2B (von Mises KDE, bandwidth 0.5 h, 513 grid points, 85% band at a nominal n of 2,000).",
        "time_h: grid time (h). diff_per_h: mu_KD - mu_WT (1/h). band_per_h: s_KD + s_WT (1/h). Both with 7 decimals. "
        "call: accumulation where diff > band, depletion where diff < -band, else none.",
        "The factors are in the order of the plots (row by row, 3 columns): factors with a 0.90 peak, earliest peak first, "
        "then the others in alphabetical order.",
    ])
    common.write_tsv(r, "supp_density_B_regions.tsv", [
        f"{p}: the call strips under each plot, one row per interval. The strips show qc_min 0.90 (top) to 0.975 (bottom).",
        "call: accumulation (green) or depletion (purple). start_h, end_h: the interval (h, 4 decimals). wraps: True if "
        "the interval runs over 6 h to 0 h.",
    ])
    common.write_tsv(phases, "supp_density_B_phases.tsv", [
        f"{p}: the phase strip under each plot. The most frequent cc_phase of the WT cells per 0.1 h bin, joined into runs.",
        "phase, start_h, end_h (h).",
    ])
    common.write_tsv(summ, "supp_density_B_summary.tsv", [
        f"{p}: cells and calls per library and cutoff (not drawn).",
        "n_cells: cells with qc_score > qc_min. frac_of_baseline: n_cells / n_cells at 0.90.",
        "max_abs_delta_density_per_h, max_abs_delta_pct_of_uniform: largest change of the density against the 0.90 density.",
        "pct_cycle_call_changed_matched, pct_cycle_call_changed_wt_baseline: % of the cycle where the call differs from the "
        "0.90 call (KD and WT subset, or only KD subset).",
        "accumulation_h, depletion_h, has_peak, peak_time_h, has_trough, trough_time_h: the matched calls. WT rows: empty.",
    ])
    print(f"supp_density_B: {len(order)} factors x {len(T.QC_CUTS)} cutoffs")


def panel_c() -> None:
    import density_ccdev as D
    import density_render as R
    hist, summ = D.compute()
    # the drawing read histogram.csv and summary.csv (float_format %.6g)
    h6 = legacy_csv.roundtrip(hist, float_format="%.6g")
    s6 = legacy_csv.roundtrip(summ, float_format="%.6g")
    common.emit("density_delta", R.delta(h6, s6.set_index("library")))
    p = f"{FIG}, panel C"
    common.write_tsv(h6, "supp_density_C.tsv", [
        f"{p}: histograms of delta_i, the deviation from WT at equal time, of WT cells and HDAC3 cells.",
        "delta_i = || z_i - f_WT(t_i) ||: the distance in the 10-dimensional shared scVI latent space between cell i and the "
        "WT reference trajectory at the cell's own transferred time t_i.",
        "f_WT: WT embedding repeated at t - 6, t, t + 6 h, 0.5 h centered rolling mean on 120 grid points, periodic cubic spline.",
        "Cells: singlets with time_error < 0.25 h that are in the stored shared embedding (fewer cells than the Fig 2B set).",
        "bin_lo, bin_hi: the bin (0.1 wide, 0 to 6.5). density_wt (gray), density_kd (HDAC3, blue): histogram with unit area. "
        "6 significant digits, as drawn.",
    ])
    out = s6.copy()
    out["median_delta_full"] = summ["median_delta"].to_numpy()
    common.write_tsv(out, "supp_density_C_summary.tsv", [
        f"{p}: cells and median delta_i per library (the dashed lines and the text in the plot).",
        "n_cells: cells. median_delta: median of delta_i, 6 significant digits as drawn. median_delta_full: full precision.",
    ])
    print("supp_density_C: " + ", ".join(f"{r.library} {r.n_cells:,} cells, median {r.median_delta:.4f}"
                                         for r in summ.itertuples()))


def make(names) -> None:
    if "supp_density_A" in names:
        panel_a()
    if "supp_density_B" in names:
        panel_b()
    if "supp_density_C" in names:
        panel_c()
