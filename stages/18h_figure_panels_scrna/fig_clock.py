"""supp_clock (Cell-cycle clock): the panels of the reference clock of WT and of the transfer of phase and time.

Panels (outputs/18h_figure_panels_scrna/):

  supp_clock_A            the WT cells on PC1 to PC3 colored by assigned time, the clock curve and the whole hours
  supp_clock_B            the normalized signal-to-noise ratio of PC1 to PC20, threshold 0.75
  supp_clock_C            the WT cells on PC1 and PC2 colored by the phase label, the phase composition along time
  supp_clock_D_profiles   cosinor fits of five example genes along pseudotime
  supp_clock_D_heatmap    z-scored expression of the 5,377 periodic genes along assigned time
  supp_clock_E            the transfer of phase and time to the KD cells (one AP2XII-8 cell and its 20 WT neighbors)
  supp_clock_F            the WT self-mapping, and the singlets kept per library (time error < 0.25 h)

A, B and E are regions of the item figure cc-clock-overview, D_profiles is a region of the item figure
cc-clock-periodic-genes. C, D_heatmap and F are whole figures of the page layout.

Inputs: data/supp_figures/supp_clock/ (fixed inputs, extract_clock.py), data/scrna/annotations/ and
data/common/factors.csv.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

import common

KEY = "supp_clock"
TITLE = "Cell-cycle clock"
OVERVIEW = "cc-clock-overview"
PERIODIC = "cc-clock-periodic-genes"
# panel -> (item, region in mm from the top-left corner or None, PNG dpi, PDF dpi of the rasterized layers).
# The regions are those of the page layout (compose.py). The page layout places the region (0, 0, 110, 57)
# of cc-clock-overview as one piece with the letters A and B. The stage cuts it at 71.8 mm, in the blank
# column between the label of the color bar of A (to 70.5 mm) and the y label of B (from 73.6 mm): A is the
# 3D ring with its color bar, B the SNR bars.
PANELS = {
    "supp_clock_A": (OVERVIEW, (0.0, 0.0, 71.8, 57.0), 300, 600),
    "supp_clock_B": (OVERVIEW, (71.8, 0.0, 110.0, 57.0), 300, 600),
    "supp_clock_C": ("clock_phase_loop", None, 600, 600),
    "supp_clock_D_profiles": (PERIODIC, (0.0, 0.0, 180.0, 58.0), 300, 600),
    "supp_clock_D_heatmap": ("clock_heatmap", None, 600, 600),
    "supp_clock_E": (OVERVIEW, (83.4, 59.5, 179.6, 118.3), 300, 600),
    "supp_clock_F": ("clock_validation", None, 600, 600),
}
# Full figures of the original build (--items): PNG dpi, PDF dpi. The item builds wrote PNG at 300 dpi and
# PDF with dpi 600. The page-layout panels were saved as PDF with dpi 600 (their PNG files are Ghostscript
# renders at 200 dpi, see NOTES.md).
ITEM_DPI = {OVERVIEW: (300, 600), PERIODIC: (300, 600), "clock_phase_loop": (600, 600),
            "clock_heatmap": (600, 600), "clock_validation": (600, 600)}
FIG = f"{KEY} ({TITLE})"


def _cache(state, key, make):
    if key not in state:
        state[key] = make()
    return state[key]


def _overview(state):
    import clock_overview as O
    return _cache(state, "overview", O.build_tables)


def make(names: list[str]) -> None:
    import clock_common as Cc
    Cc.LETTERS = bool(common.RUN["items"])
    state: dict = {}
    want = set(names)
    if want & {"supp_clock_A", "supp_clock_B", "supp_clock_E"}:
        overview(state, want)
    if "supp_clock_C" in want:
        phase_loop(state)
    if "supp_clock_D_profiles" in want:
        profiles()
    if "supp_clock_D_heatmap" in want:
        heatmap()
    if "supp_clock_F" in want:
        validation(state)


# ---------------------------------------------------------------- A, B, E (cc-clock-overview)
def overview(state, want) -> None:
    import clock_overview as O
    cells, cu, marks, misc, lib, n_genes = _overview(state)
    common.emit(OVERVIEW, O.draw(cells, cu, marks, misc, lib, n_genes))
    if "supp_clock_A" in want:
        c = cells[["PC1", "PC2", "PC3", "time"]].rename(columns={"time": "time_h"}).reset_index()
        common.write_tsv(c, "supp_clock_A.tsv", [
            f"{FIG}, panel A: the 6,985 WT cells on PC1, PC2 and PC3 of the reference clock, colored by assigned time.",
            "barcode: the cell. PC1, PC2, PC3: principal-component coordinates. time_h: assigned time (h, 0 to 6).",
            "The values come from a rerun of the clock with sclab 0.4.2 (time within 1e-4 h of the stored time).",
            "The plot draws the cells in the order of time_h.",
        ])
        common.write_tsv(cu[["time_h", "PC1", "PC2", "PC3"]], "supp_clock_A_curve.tsv", [
            f"{FIG}, panel A: the clock curve (black line), 2,001 points.",
            "time_h: assigned time of the point (h). PC1, PC2, PC3: coordinates.",
        ])
        common.write_tsv(marks[["hour", "curve_index", "time_h", "PC1", "PC2", "PC3"]], "supp_clock_A_hours.tsv", [
            f"{FIG}, panel A: the whole hours on the clock curve (white dots). Hour 0 is the origin (red star).",
            "hour: the whole hour. curve_index: the point of the curve nearest to the hour (row of supp_clock_A_curve.tsv,"
            " from 0). time_h: time of that point. PC1, PC2, PC3: coordinates.",
        ])
    if "supp_clock_B" in want:
        b = pd.DataFrame({"pc": np.arange(1, 21), "snr_normalized": np.asarray(misc["snr"])[:20],
                          "retained": np.asarray(misc["snr_mask"], bool)[:20]})
        common.write_tsv(b, "supp_clock_B.tsv", [
            f"{FIG}, panel B: the normalized signal-to-noise ratio of the principal components 1 to 20 along the "
            "initial order of the WT cells.",
            "pc: the component. snr_normalized: the SNR divided by the largest SNR. retained: SNR > 0.75 (blue bar). "
            "PC1 to PC4 are kept for the clock.",
        ])
    if "supp_clock_E" in want:
        u, nb = O.transfer_inputs()
        e = u.copy()
        common.write_tsv(e, "supp_clock_E.tsv", [
            f"{FIG}, panel E: the joint UMAP of the WT cells and the AP2XII-8 singlets of the transfer run "
            "(a rerun of the transfer with sclab 0.4.2).",
            "barcode: the cell. library: WT or AP2XII-8. umap1, umap2: UMAP coordinates (gray: WT, orange: AP2XII-8).",
        ])
        wpos = u[u["library"] == "WT"].set_index("barcode").loc[nb["wt_cell"], ["umap1", "umap2"]].to_numpy()
        n = nb[["kd_cell", "wt_cell", "weight", "wt_time"]].copy()
        n["wt_umap1"], n["wt_umap2"] = wpos[:, 0], wpos[:, 1]
        common.write_tsv(n, "supp_clock_E_neighbors.tsv", [
            f"{FIG}, panel E: one AP2XII-8 cell (star) and its 20 WT neighbors in the BBKNN graph.",
            "kd_cell: the AP2XII-8 cell. wt_cell: the WT neighbor. weight: the edge weight (line width). "
            "wt_time: time of the neighbor (h, color). wt_umap1, wt_umap2: UMAP coordinates of the neighbor.",
        ])
        nr, ns = int(lib["n_retained"].sum()), int(lib["n_singlets"].sum())
        nums = pd.DataFrame([("transfer genes", n_genes), ("libraries", len(lib)), ("singlets", ns),
                             ("singlets kept, time error < 0.25 h", nr),
                             ("singlets kept, percent", round(100 * nr / ns, 1))], columns=["quantity", "value"])
        common.write_tsv(nums, "supp_clock_E_numbers.tsv", [
            f"{FIG}, panel E: the numbers in the text of the panel (22 libraries: WT and 21 KD libraries).",
            "transfer genes: the genes of each pairwise transfer run. singlets kept: singlets with time error < 0.25 h "
            "(data/scrna/annotations).",
        ])
    print(f"{KEY} A, B, E: {len(cells):,} WT cells, {int(lib['n_retained'].sum()):,} of "
          f"{int(lib['n_singlets'].sum()):,} singlets kept in {len(lib)} libraries")


# ---------------------------------------------------------------- C (clock_phase_loop)
def phase_loop(state) -> None:
    import clock_hours_phase as Hp
    import clock_reference_trajectory as R
    import clock_render_new as N
    import clock_transfer as Tr
    cells, cu, marks, _, _, _ = _overview(state)
    pc = R.cells_pc_time(cells)
    sm = _cache(state, "self_mapping", Tr.table)
    curve = cu
    comp, summ = Hp.tables()
    common.emit("clock_phase_loop", N.clock_phase_loop(pc, sm, curve, marks, comp, summ))
    d = pc[["barcode", "PC1", "PC2"]].merge(sm[["barcode", "phase_reference"]], on="barcode", how="left")
    common.write_tsv(d, "supp_clock_C.tsv", [
        f"{FIG}, panel C: the 6,985 WT cells on PC1 and PC2, colored by the phase label of the reference clock.",
        "barcode: the cell. PC1, PC2: coordinates (6 significant digits). phase_reference: the stored phase label "
        "(G1a, G1b, S, M or C).",
    ])
    common.write_tsv(curve[["time_h", "PC1", "PC2"]], "supp_clock_C_curve.tsv", [
        f"{FIG}, panel C: the clock curve (black line). time_h: assigned time (h). PC1, PC2: coordinates.",
    ])
    common.write_tsv(marks[["hour", "time_h", "PC1", "PC2"]], "supp_clock_C_hours.tsv", [
        f"{FIG}, panel C: the whole hours on the clock curve. Hours 1 to 5: white dots with labels. "
        "Hour 0: the origin (red star, 0 h = 6 h, between C and G1a).",
    ])
    common.write_tsv(comp, "supp_clock_C_composition.tsv", [
        f"{FIG}, panel C, strip: the phase labels of the WT cells in each 0.25 h bin of assigned time "
        "(stored reference clock).",
        "bin_center_h: the bin. n_<phase>: cells. fraction_<phase>: share of the cells of the bin (bar height).",
    ])
    common.write_tsv(summ, "supp_clock_C_phase_summary.tsv", [
        f"{FIG}, panel C, key: the WT cells and the median assigned time (h) of each phase label "
        "(stored reference clock).",
    ])
    print(f"{KEY} C: {len(d):,} WT cells, 24 bins of 0.25 h")


# ---------------------------------------------------------------- D (cc-clock-periodic-genes, clock_heatmap)
def profiles() -> None:
    import clock_periodic_genes as P
    out, ex, fits = P.build_tables()
    common.emit(PERIODIC, P.draw(out, ex, fits))
    common.write_tsv(ex, "supp_clock_D_profiles.tsv", [
        f"{FIG}, panel D, top: pooled expression of five example genes along the pseudotime of the WT clock.",
        "gene_id, label: the gene. kind: tested_bin_10 (the ten tested bins, orange dots) or fine_bin_40 (40 finer "
        "bins, gray line, not tested). pseudotime: the bin. log1p_cp10k: pooled log(1 + CP10k).",
    ])
    common.write_tsv(fits, "supp_clock_D_profiles_fits.tsv", [
        f"{FIG}, panel D, top: the fitted sinusoid of each example gene (blue line), at 401 pseudotimes.",
        "fit = mesor + amplitude x cos(2 pi (pseudotime - peak_pseudotime)), see supp_clock_D_profiles_stats.tsv.",
    ])
    st = out.loc[[g for g, _, _ in P.EX], ["mesor", "amplitude", "peak_pseudotime", "r_squared", "p_value", "fdr",
                                            "periodic"]].reset_index()
    st.insert(1, "label", [lab for _, lab, _ in P.EX])
    st.insert(2, "note", [note for _, _, note in P.EX])
    common.write_tsv(st, "supp_clock_D_profiles_stats.tsv", [
        f"{FIG}, panel D, top: the cosinor fit of each example gene on the ten tested bins (text in each plot).",
        "mesor, amplitude, peak_pseudotime: the fitted sinusoid (the dashed line is the peak, modulo 1). r_squared: "
        "R^2. p_value, fdr: P value and Benjamini-Hochberg FDR. periodic: FDR <= 0.05.",
        "The values come from a rerun of the cosinor test with sclab 0.4.2.",
    ])
    print(f"{KEY} D_profiles: {len(P.EX)} genes")


def heatmap() -> None:
    import clock_heatmap as Hm
    Z = Hm.load()
    common.emit("clock_heatmap", Hm.build_s5_heatmap(Z))
    common.write_tsv(Z.reset_index(), "supp_clock_D_heatmap.tsv", [
        f"{FIG}, panel D, bottom: z-scored pooled expression of the {Z.shape[0]:,} periodic genes (FDR < 0.05) of "
        "the WT clock, ordered by peak time (top to bottom).",
        "gene_id: the gene (row of the heatmap). The other columns: the 36 bins of 10 min of assigned time, named "
        "by the bin center (h). Values: z-score of the pooled log expression of the gene (4 significant digits).",
        "The phase strip above the heatmap: G1a 0-1.6 h, G1b 1.6-3.7 h, S 3.7-4.9 h, M 4.9-5.6 h, C 5.6-6 h.",
    ])
    print(f"{KEY} D_heatmap: {Z.shape[0]:,} genes x {Z.shape[1]} bins")


# ---------------------------------------------------------------- F (clock_validation)
def validation(state) -> None:
    import clock_overview as O
    import clock_render_new as N
    import clock_transfer as Tr
    _, _, _, _, lib, _ = _overview(state)
    ret = O.retained_table(lib)
    sm = _cache(state, "self_mapping", Tr.table)
    labels = N.library_labels(ret["sample"], common.DATA / "common" / "factors.csv")
    fig, order, (H2, xe, ye), err, agree = N.clock_validation(sm, ret, labels)
    common.emit("clock_validation", fig)
    common.write_tsv(sm, "supp_clock_F_self_mapping.tsv", [
        f"{FIG}, panel F, left: the WT self-mapping. Each WT cell is transferred to the WT reference like a KD cell, "
        "and its transferred time is compared with its reference time.",
        "barcode: the cell. time_h_reference, phase_reference: the stored WT reference clock. time_h_transferred, "
        "phase_transferred, time_error_h: the stored transfer (data/scrna/annotations).",
        "circular_difference_h: transferred - reference time, in (-3, 3] h. 6 significant digits.",
        f"Mean |circular_difference_h|: {err:.3f} h. Phase agreement: {100 * agree:.1f}%.",
    ])
    i, j = np.nonzero(H2)
    bins = pd.DataFrame({"reference_bin_left_h": xe[i], "reference_bin_right_h": xe[i + 1],
                         "transferred_bin_left_h": ye[j], "transferred_bin_right_h": ye[j + 1],
                         "n_cells": H2[i, j].astype(int)})
    common.write_tsv(bins, "supp_clock_F_self_mapping_bins.tsv", [
        f"{FIG}, panel F, left: the 2D histogram of the self-mapping (60 x 60 bins of 0.1 h, gray scale on a log scale). "
        "Only the bins with cells.",
        "reference_bin_*: the bin of the reference time (x). transferred_bin_*: the bin of the transferred time (y). "
        "n_cells: cells in the bin.",
    ])
    order = order[["sample", "label", "n_singlets", "n_unassigned", "n_retained", "pct_retained"]]
    common.write_tsv(order.rename(columns={"sample": "library", "label": "factor"}), "supp_clock_F_libraries.tsv", [
        f"{FIG}, panel F, right: the singlets kept per library (time error < 0.25 h), in the order of the bars.",
        "library: the scRNA-seq library. factor: the label of the bar (the knocked-down factor, or WT). n_singlets: "
        "singlets. n_unassigned: singlets with no time. n_retained: singlets with time error < 0.25 h.",
        "pct_retained: 100 n_retained / n_singlets (2 decimals, bar height). For WT, the transfer is the self-mapping.",
    ])
    print(f"{KEY} F: self-mapping {err:.3f} h, phase agreement {100 * agree:.1f}%, {len(order)} libraries")
