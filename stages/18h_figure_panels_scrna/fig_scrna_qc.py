"""Figure supp_scrna_qc (Single-cell RNA-seq processing): the panels A to D, with their plotted data.

The page layout of the paper drew the four panels in one matplotlib figure, the condensed page
(scrna_qc_reused.build_scrna_qc). The stage draws this figure again and writes each panel as a
region of it. Panel C has two parts: the mixture planes of the three libraries (C_plane) and the key
under panels B and C (C_key). The key explains the colors and lines of C only (panel B has its own
color bar). It is as wide as the page, so it is a part of its own.

The data:
- A, the barcodes that remain after each filter step: the tables of stage 17c.
- B and C, the gated barcodes: the extract data/supp_figures/supp_scrna_qc/nb00_gated_barcodes.csv.gz
  (q, mixture label, UMI count), the BAM-QC tables (features), filtered10_obs.tsv.gz of stage 17c
  (the stored q of the cells with q > 0.9) and the fixed mixture components
  (data/supp_figures/supp_scrna_qc/mixture_components.csv, fitted with scikit-learn by the original).
- D, the doublet scores: data/scrna/doublets/.

The original panels read the item tables of the figure build, which hold rounded values (6
significant digits, q with 10 digits first). The stage draws from the same rounded values
(scrna_qc_cell_scores.as_written and legacy_csv.roundtrip), so that the image is the same. The TSV
files hold the full values. One exception: the histogram of D. The original binned the doublet
scores after the rounding to 6 digits, and this changes the bin of some Scrublet scores (ratios such
as 0.3 that are stored as 0.29999...). The TSV holds the counts of the original binning.
"""
from __future__ import annotations

import pandas as pd

import legacy_csv
import scrna_qc_cell_scores as CS
import scrna_qc_doublet_removal as D
import scrna_qc_filter_overview as FO
import scrna_qc_mixture_final_cut as M
import scrna_qc_quality_score as QS
import scrna_qc_sm1qc_common as C
from common import emit, write_tsv

KEY = "supp_scrna_qc"
TITLE = "Single-cell RNA-seq processing"
ITEM = "scrna_qc_condensed"
# regions in mm of the condensed page (174 x 94.8 mm). B and C meet in the white band between the color
# bar label of B (ends at 74.5 mm) and the axis label of C (starts at 78.7 mm).
PANELS = {
    "supp_scrna_qc_A": (ITEM, (0.0, 0.0, 174.0, 29.0), 600, 600),
    "supp_scrna_qc_B": (ITEM, (0.0, 29.0, 76.6, 64.2), 600, 600),
    "supp_scrna_qc_C_plane": (ITEM, (76.6, 29.0, 174.0, 64.2), 600, 600),
    "supp_scrna_qc_C_key": (ITEM, (0.0, 64.2, 174.0, 69.2), 600, 600),
    "supp_scrna_qc_D": (ITEM, (0.0, 69.2, 174.0, 94.8), 600, 600),
}
# the original wrote the PDF with dpi 600. _build/scrna_qc_condensed.png is a 200 dpi Ghostscript render of it
ITEM_DPI = {ITEM: (200, 600)}

FIG = f"{KEY} ({TITLE})"
LIBS_TXT = "WT (RH_221220.WT), AP2IX-5 (AP2IX-5_RH.KD.2h) and AP2X-7 (AP2X-7_RH.KD.2h.260110)"
OUTCOME_TXT = ("outcome: background (background component of the mixture model, or not fitted because q = 0), "
               "floor (cell component, but at most N_min = 100 UMIs), candidate_below (candidate cell, q <= 0.9), "
               "retained (candidate cell, q > 0.9).")


def tables() -> tuple[dict, dict]:
    """(full, drawn): the tables with full values (for the TSV files), and the tables with the values
    that the original read from the item tables (for the drawing)."""
    fc = FO.build_table(FO.stage_counts())
    cs = CS.cell_scores(features_for=("WT",))
    thr = {ds: CS.doublet_thresholds(ds) for _, ds in C.LIBS}
    comp = M.read_components()
    bar, msumm = M.build_tables(cs)
    csw = CS.with_outcome(CS.as_written(cs))          # the values of cell_scores.csv.gz
    assert (csw["outcome"].to_numpy() == cs["outcome"].to_numpy()).all()
    hist, dsumm = D.build_tables(csw, thr)
    _, dsumm_full = D.build_tables(cs, thr)
    full = dict(filter_counts=fc, feature_space_wt=QS.feature_space_wt(cs), mixture_barcodes=bar,
                mixture_components=comp, mixture_summary=msumm, doublet_score_hist=hist,
                doublet_summary=dsumm_full)
    rt = legacy_csv.roundtrip
    barw, msummw = M.build_tables(csw)
    drawn = dict(filter_counts=rt(fc, float_format="%.2f"),
                 feature_space_wt=rt(QS.feature_space_wt(csw), float_format="%.6g"),
                 mixture_barcodes=rt(barw, float_format="%.6g"), mixture_components=comp,
                 mixture_summary=rt(msummw, float_format="%.4f"),
                 doublet_score_hist=rt(hist, float_format="%.6g"), doublet_summary=rt(dsumm, float_format="%.4f"))
    return full, drawn


def key_table() -> pd.DataFrame:
    Q = C
    rows = [("background", "square", Q.C_BG, "", "background component (mixture model)"),
            ("floor", "square", Q.C_FLOOR, "", "cell component, at most N_min UMIs"),
            ("candidate_below", "square", Q.C_MID, "", "candidate cell, q_i <= 0.9"),
            ("retained", "square", Q.C_KEEP, "", "retained, q_i > 0.9"),
            ("component", "line", "#111", "solid (cell) or dashed (background)",
             "cell / background component, 2 SD"),
            ("q_final", "line", Q.C_THR, "dashed", "q_i = 0.9")]
    return pd.DataFrame(rows, columns=["element", "mark", "color", "line", "label"])


def write_tables(names: list[str], t: dict) -> None:
    if "supp_scrna_qc_A" in names:
        fc = t["filter_counts"].drop(columns="stage_counts_key")
        fc["step_label"] = fc["step_label"].str.replace("\n", " ")     # one line per row in the TSV
        write_tsv(fc, "supp_scrna_qc_A.tsv", [
            f"{FIG}, panel A: the filter steps and the barcodes that remain after each step, in {LIBS_TXT}.",
            "Source: the tables of stage 17c. Raw barcodes come from scrna_qc_summary. Barcodes in density fit, "
            "Candidate cells, Cells q > 0.9 and Singlets come from scrna_filter_parameters.",
            "Columns: library, dataset. step_order, step, step_label: the box of the step (raw barcodes, read gate, "
            "quality score, mixture model, final cut q > 0.9, doublet consensus, singlets).",
            "n_remaining: barcodes after the step. It is empty for the doublet step. The quality score removes no "
            "barcode. n_removed: barcodes removed since the previous step with a count (for singlets: the doublets).",
            "pct_of_previous: 100 * n_remaining / the count of the previous step (read gate: of the raw barcodes).",
            "The box titles of the panel break 'Doublet consensus' into two lines.",
        ])
    if "supp_scrna_qc_B" in names:
        write_tsv(t["feature_space_wt"], "supp_scrna_qc_B.tsv", [
            f"{FIG}, panel B: the 20,272 gated WT barcodes (RH_221220.WT, read gate passed) in two planes of the "
            "BAM-QC features, colored by the quality score q.",
            "Left plane: mean_clip_frac (x) against std_clip_frac (y). Right plane: mean_clip_frac (x) against "
            "mean_base_qual (y). The points are drawn in the order of q (highest on top).",
            "Columns: library, dataset, barcode. mean_clip_frac, std_clip_frac: mean and SD of the soft-clipped "
            "fraction of the reads. mean_base_qual: mean base quality (Phred). These come from the BAM-QC table.",
            "qc_score: quality score q (0 to 1). The cells with q > 0.9 have the stored value, the other barcodes "
            "the regenerated value (the two agree to 1e-13).",
            OUTCOME_TXT,
        ])
    if "supp_scrna_qc_C_plane" in names:
        write_tsv(t["mixture_barcodes"], "supp_scrna_qc_C_plane.tsv", [
            f"{FIG}, panel C: the quality score q against the UMI count of the gated barcodes of {LIBS_TXT}, "
            "colored by outcome. One plane per library.",
            "Columns: library, dataset, barcode. log10_total_umi: log10 of the UMI count (x). total_umi: UMI count "
            "after the gene filter of nb00. qc_score: q (y), as in panel B.",
            "mixture_component: 0 cell component, 1 background component, -1 not fitted (q = 0).",
            OUTCOME_TXT,
            "The lines: q = 0.8, 0.9 (dashed) and 0.95, and log10(N_min) = 2.",
        ])
        write_tsv(t["mixture_components"], "supp_scrna_qc_C_plane_components.tsv", [
            f"{FIG}, panel C: the two components of the Gaussian mixture of each library (ellipses at 2 SD, "
            "cross at the mean).",
            "The original figure build fitted the mixture again with scikit-learn (GaussianMixture, 2 components, "
            "random_state 0, on log10 UMI count and q of the gated barcodes with q > 0). A fixed input, 6 digits.",
            "Columns: library, dataset, component (cell: the higher mean UMI count), weight. mean_log10_umi, mean_q: "
            "the mean. cov_log10_umi, cov_q, cov_log10_umi_q: the covariance.",
            "width_major, height_minor, angle_deg: the ellipse (2 SD). n_fit: barcodes in the fit. "
            "n_labels_agree_stored, n_labels_differ_stored: the labels of the fit against the stored labels.",
        ])
        write_tsv(t["mixture_summary"], "supp_scrna_qc_C_plane_summary.tsv", [
            f"{FIG}, panel C: the counts of each library. The plane shows 'n_retained of n_candidates "
            "(pct_retained_of_candidates)' and, for AP2X-7, 'n_floor_removed by N_min'.",
            "Columns: n_gated: gated barcodes. n_background_component: label not 0. n_floor_removed: cell "
            "component with at most 100 UMIs (of these with q > 0.8: n_floor_removed_q_gt_0p8).",
            "n_candidates: candidate cells. n_candidates_q_le_0p8, n_candidates_q_0p8_0p9: candidates with q <= 0.8 "
            "and with 0.8 < q <= 0.9. n_retained: candidates with q > 0.9.",
            "pct_retained_of_candidates, pct_candidates_q_le_0p8, pct_removed_band_of_candidates: percentages of the "
            "candidates. pct_q_gt_0p8_in_background_component: percentage of the barcodes with q > 0.8 that are in "
            "the background component. min_q_candidates: lowest q of a candidate.",
        ])
    if "supp_scrna_qc_C_key" in names:
        write_tsv(key_table(), "supp_scrna_qc_C_key.tsv", [
            f"{FIG}, panel C (key under panels B and C): the colors and lines of panel C.",
            "Columns: element (an outcome of supp_scrna_qc_C_plane.tsv, or a line), mark, color, line, label.",
        ])
    if "supp_scrna_qc_D" in names:
        write_tsv(t["doublet_score_hist"], "supp_scrna_qc_D.tsv", [
            f"{FIG}, panel D: the Scrublet and scDblFinder scores of the cells with q > 0.9 of {LIBS_TXT}, by the "
            "call of the tool. Stacked bars (singlet below, doublet on top), count axis on a log scale.",
            "Source: data/scrna/doublets/<dataset>.filtered10.doublets.csv.gz. The scores are clipped to 0 to 1 and "
            "binned after rounding to 6 significant digits, as in the original.",
            "Columns: library, dataset. tool: scrublet or scdblfinder. label: the call of the tool (singlet or "
            "doublet). bin_left, bin_right: the bin (100 bins from 0 to 1). n_cells: cells in the bin.",
        ])
        write_tsv(t["doublet_summary"], "supp_scrna_qc_D_summary.tsv", [
            f"{FIG}, panel D: the counts and thresholds of each library. Each plane shows 'n doublets (percent), "
            "threshold t' (dashed line at t), or 'no doublet called'.",
            "Columns: n_cells_q_gt_0p9: cells with q > 0.9. n_scrublet_doublets, n_scdblfinder_doublets: doublet "
            "calls of each tool. n_both, n_scrublet_only, n_scdblfinder_only: overlap of the calls.",
            "n_removed: cells called doublet by one tool or both. n_singlets: cells called singlet by both tools. "
            "pct_scrublet, pct_scdblfinder: 100 * doublet calls / n_cells_q_gt_0p9.",
            "scrublet_threshold, scdblfinder_threshold: the threshold of the tool, inferred as the midpoint between "
            "the highest singlet score and the lowest doublet score (empty: no doublet called).",
        ])


def make(names: list[str]) -> None:
    import scrna_qc_reused as R
    full, drawn = tables()
    fig, meta = R.build_scrna_qc(drawn)
    assert abs(meta["letters"]["C"][0] - 73.6) < 1e-9 and abs(meta["height_mm"] - 94.8) < 1e-9, meta
    emit(ITEM, fig)
    write_tables(names, full)
