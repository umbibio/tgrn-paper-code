"""supp_profiles (Expression and accessibility profiles): the transfer of the clock to the scATAC cells,
one gene from cells to its profiles, the scaled profiles of all genes and the UMIs per cell of the factors.

Panels (outputs/18h_figure_panels_scrna/):

  supp_profiles_A   the transfer of phase and time from the WT scRNA-seq clock to the scATAC cells through
                    the WT multiome (counts of each step), the time-error distributions and the transferred
                    time of the kept scATAC cells
  supp_profiles_B   AP2XII-9 (TGME49_251740) from cells to its expression (E) and accessibility (A) profiles
  supp_profiles_C   the scaled E and A profiles of all fitted genes and promoter windows, ordered by peak time
  supp_profiles_D   UMIs per cell of the 21 factors along the cell cycle, and the total UMIs per cell

A, B and C are whole figures of the page layout (render_new.py). D is the whole item figure
factor-expr-imputed__all__umi (the page layout placed a raster copy of an earlier render of it).

Inputs: data/supp_figures/supp_profiles/ (fixed inputs, extract_profiles.py), data/profiles/
(the scaled profile tables).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

import common
import legacy_csv

KEY = "supp_profiles"
TITLE = "Expression and accessibility profiles"
FACTOR_GRID = "factor-expr-imputed__all__umi"
# panel -> (item, region or None, PNG dpi, PDF dpi of the rasterized layers). A, B and C: the page-layout
# panels, saved as PDF with dpi 600 (their PNG files in _build/ are Ghostscript renders at 200 dpi, see
# NOTES.md). D: the item build wrote PDF and PNG with dpi 600.
PANELS = {
    "supp_profiles_A": ("profiles_atac_transfer", None, 600, 600),
    "supp_profiles_B": ("profiles_one_gene", None, 600, 600),
    "supp_profiles_C": ("profiles_heatmaps", None, 600, 600),
    "supp_profiles_D": (FACTOR_GRID, None, 600, 600),
}
ITEM_DPI = {"profiles_atac_transfer": (600, 600), "profiles_one_gene": (600, 600),
            "profiles_heatmaps": (600, 600), FACTOR_GRID: (600, 600)}
FIG = f"{KEY} ({TITLE})"
INP = common.SUPP / KEY
PROFILES = common.DATA / "profiles"
PHASES = ["G1a", "G1b", "S", "M", "C"]


def read(name: str, index: bool = False) -> pd.DataFrame:
    """A fixed input, with the numbers of pandas 3.0 (as the original read them). index: the first
    column is the index (the barcodes of the label tables)."""
    df = legacy_csv.read_csv(INP / name)
    return df.set_index(df.columns[0]).rename_axis(None) if index else df


def read_profiles(name: str) -> pd.DataFrame:
    """A scaled profile table of data/profiles/ (rows: genes, columns: 257 times)."""
    return pd.read_csv(PROFILES / name, index_col=0)


def summary(name: str) -> pd.Series:
    return pd.to_numeric(read(name).set_index("quantity")["value"], errors="coerce")


def make(names: list[str]) -> None:
    want = set(names)
    if "supp_profiles_A" in want:
        atac_transfer()
    if "supp_profiles_B" in want:
        one_gene()
    if "supp_profiles_C" in want:
        heatmaps()
    if "supp_profiles_D" in want:
        factor_grid()


# ---------------------------------------------------------------- A
def time_error_bins(gex, sca):
    """The two histograms of panel A, as matplotlib draws them (np.histogram, density)."""
    bins = np.logspace(-3, np.log10(2), 50)
    out = {"bin_left_h": bins[:-1], "bin_right_h": bins[1:]}
    for k, d in (("rna", gex), ("scatac", sca)):
        x = d["time_error"].clip(1e-3, 2)
        out[f"n_{k}"] = np.histogram(x, bins=bins)[0]
        out[f"density_{k}"] = np.histogram(x, bins=bins, density=True)[0]
    return pd.DataFrame(out)


def kept_time_bins(sca):
    k = sca[sca["time_error"] < 0.25]
    b2 = np.linspace(0, 6, 25)
    out = {"bin_left_h": b2[:-1], "bin_right_h": b2[1:]}
    for ph in PHASES:
        out[f"n_{ph}"] = np.histogram(k.loc[k["cc_phase"] == ph, "time"], bins=b2)[0]
    d = pd.DataFrame(out)
    d["n_total"] = d[[f"n_{ph}" for ph in PHASES]].sum(axis=1)
    return d


def atac_transfer() -> None:
    import profiles_render_new as N
    ref = read("atac_reference_cells.csv.gz", index=True)
    gex = read("atac_multiome_rna.csv.gz", index=True)
    atm = read("atac_multiome_atac.csv.gz")
    sca = read("atac_scatac.csv.gz", index=True)
    fig, checks = N.profiles_atac_transfer(ref, gex, atm, sca)
    common.emit("profiles_atac_transfer", fig)
    nums = pd.DataFrame([
        ("WT scRNA-seq reference cells (earlier WT clock, RH_221220)", checks["ref"]),
        ("WT multiome RNA nuclei", checks["gex"]),
        ("WT multiome RNA nuclei with time error < 0.25 h", checks["gex_kept"]),
        ("WT multiome ATAC nuclei (labels copied)", checks["atac_multi"]),
        ("WT multiome ATAC nuclei with >= 5 promoter windows (reference after QC)", checks["atac_multi_qc"]),
        ("scATAC-seq cells (all labeled)", checks["scatac"]),
        ("scATAC-seq cells with time error < 0.25 h", checks["scatac_kept"]),
    ], columns=["quantity", "value"])
    common.write_tsv(nums, "supp_profiles_A_numbers.tsv", [
        f"{FIG}, panel A: the numbers of cells and nuclei in the boxes and in the text of the panel.",
        "quantity: the cells or nuclei. value: their number. The label tables are those of the transfer chain of the "
        "paper (data/supp_figures/supp_profiles/atac_*.csv.gz).",
    ])
    common.write_tsv(time_error_bins(gex, sca), "supp_profiles_A_time_error.tsv", [
        f"{FIG}, panel A, middle: the time error of the 11,897 multiome RNA nuclei (gray line) and of the 8,925 "
        "scATAC cells (blue), in 49 bins of equal width on a log scale. The red line is the cut at 0.25 h.",
        "bin_left_h, bin_right_h: the bin (h). Time errors are clipped to 0.001 to 2 h first. n_rna, n_scatac: "
        "cells in the bin. density_rna, density_scatac: the plotted height (n / (cells x bin width)).",
    ])
    common.write_tsv(kept_time_bins(sca), "supp_profiles_A_time.tsv", [
        f"{FIG}, panel A, right: the transferred time of the 3,526 kept scATAC cells (time error < 0.25 h), in 24 "
        "bins of 0.25 h, stacked by the transferred phase.",
        "bin_left_h, bin_right_h: the bin (h). n_<phase>: kept cells with that phase in the bin (bar segments, "
        "from the bottom: G1a, G1b, S, M, C). n_total: bar height.",
    ])
    print(f"{KEY} A: {checks['scatac_kept']:,} of {checks['scatac']:,} scATAC cells kept, "
          f"{checks['gex_kept']:,} of {checks['gex']:,} multiome RNA nuclei")


# ---------------------------------------------------------------- B
def one_gene() -> None:
    import profiles_render_new as N
    ec, ew, ep = read("expr_points_cells.csv.gz"), read("expr_points_window_means.csv"), read("expr_profiles.csv")
    ac, aw, ap = read("atac_points_cells.csv.gz"), read("atac_points_window_means.csv"), read("atac_profiles.csv")
    es, asu = summary("expr_summary.csv"), summary("atac_summary.csv")
    fig, jitters = N.profiles_one_gene(ec, ew, ep, ac, aw, ap, es, asu)
    common.emit("profiles_one_gene", fig)
    gene = "AP2XII-9 (TGME49_251740)"
    common.write_tsv(ec[["cell_barcode", "time_h", "expr_lognorm", "expr_imputed_level"]],
                     "supp_profiles_B_expression_cells.tsv", [
        f"{FIG}, panel B, row E (mRNA, WT scRNA-seq), columns 1 and 2: the {len(ec):,} WT cells of {gene}.",
        "cell_barcode: the cell. time_h: assigned time (h, x). expr_lognorm: normalized value ln(1 + CP10k) "
        "(column 1, y). expr_imputed_level: ALRA-imputed value x gene SD s_g, ln(1 + CP10k) scale (column 2, y).",
    ])
    common.write_tsv(ew[["window", "time_h", "expr_imputed_level", "expr_scaled"]],
                     "supp_profiles_B_expression_windows.tsv", [
        f"{FIG}, panel B, row E, columns 3 and 4: the 128 window means of the imputed values of {gene} (black dots).",
        "window: the window. time_h: its center (h). Column 3 draws each window at time_h - 6, time_h and time_h + 6 "
        "(three copies of the cycle, the outer copies light).",
        "expr_imputed_level: window mean x s_g (column 3, y). expr_scaled: window mean / max(2 sigma_g, m_g) (column 4, y).",
    ])
    common.write_tsv(ep[["time_h", "fit_imputed_level", "scaled"]], "supp_profiles_B_expression_fit.tsv", [
        f"{FIG}, panel B, row E, columns 3 and 4: the fitted profile F_g(t) of {gene} (green line), 257 times.",
        "time_h: time (h, 6 h repeats 0 h). fit_imputed_level: F_g x s_g (column 3, drawn at three copies). "
        "scaled: F_g / max(2 sigma_g, m_g) (column 4).",
    ])
    a = ac[["cell_barcode", "time_h", "y_level", "yhat_level"]].copy()
    a["jitter"] = jitters[1]
    common.write_tsv(a, "supp_profiles_B_accessibility_cells.tsv", [
        f"{FIG}, panel B, row A (promoter accessibility, scATAC-seq), columns 1 and 2: the {len(ac):,} scATAC cells "
        f"with time error < 0.25 h, promoter window of {gene}.",
        "cell_barcode: the cell. time_h: transferred time (h, x). y_level: normalized count x s_g, ln(1 + CP10k) "
        "scale (column 1). yhat_level: ALRA-imputed value x s_g (column 2).",
        "jitter: the random vertical offset added to y in both columns (uniform -0.03 to 0.03, numpy "
        "default_rng(0)), so that the cells with equal values do not hide each other.",
    ])
    common.write_tsv(aw[["window", "time_h", "n_cells", "ybar_level", "ybar_scaled"]],
                     "supp_profiles_B_accessibility_windows.tsv", [
        f"{FIG}, panel B, row A, columns 3 and 4: the 128 window means of the imputed values of the promoter window "
        f"of {gene} (black dots).",
        "window: the window. time_h: its center (h). n_cells: cells in the window (not drawn). ybar_level: window "
        "mean x s_g (column 3, at three copies of the cycle). ybar_scaled: window mean / stored divisor (column 4).",
    ])
    common.write_tsv(ap[["time_h", "fit_level", "scaled"]], "supp_profiles_B_accessibility_fit.tsv", [
        f"{FIG}, panel B, row A, columns 3 and 4: the stored accessibility profile of the promoter window of {gene} "
        "(green line), 257 times.",
        "time_h: time (h). fit_level: F_g x s_g (column 3, at three copies). scaled: F_g / max(2 sigma_g, m_g), the "
        "stored scaled profile (column 4).",
    ])
    nums = pd.DataFrame([
        ("E", "sigma_g", es["sigma_g"]), ("E", "m_g", es["m_g"]), ("E", "peak_time_h", es["peak_time_h"]),
        ("A", "n_cells", asu["n_cells"]), ("A", "sigma_g", asu["sigma_g"]), ("A", "m_g", asu["m_g"]),
        ("A", "scaled_min", asu["scaled_min"]),
    ], columns=["row", "quantity", "value"])
    common.write_tsv(nums, "supp_profiles_B_numbers.tsv", [
        f"{FIG}, panel B: the numbers in the notes of the rows (printed with 2 decimals).",
        "row: E or A. sigma_g: residual SD and m_g: peak of the fit at the cells' times (unit-variance scale). The "
        "divisor is max(2 sigma_g, m_g) = m_g in both rows. peak_time_h: peak of the E profile. scaled_min: lowest "
        "value of the scaled A profile. n_cells: scATAC cells.",
    ])
    print(f"{KEY} B: {len(ec):,} WT cells (E), {len(ac):,} scATAC cells (A)")


# ---------------------------------------------------------------- C
def heatmaps() -> None:
    import profiles_render_new as N
    E = read_profiles("rnaexpr_scaled_v2.csv.gz")
    A = read_profiles("chraccs_scaled_v2.csv.gz")
    te = read("scaling_terms_expression_genes.csv")["gene_id"]
    fig, info, heat = N.profiles_heatmaps(E, A, te)
    common.emit("profiles_heatmaps", fig)
    t = E.columns.astype(float).to_numpy()
    for (genes, peak, _), (name, what, src) in zip(heat, (
            ("expression", "gene", "rnaexpr_scaled_v2.csv.gz"),
            ("accessibility", "promoter window", "chraccs_scaled_v2.csv.gz"))):
        d = pd.DataFrame({"row": np.arange(len(genes)), "gene_id": genes, "peak_column": peak,
                          "peak_time_h": t[peak]})
        common.write_tsv(d, f"supp_profiles_C_{name}.tsv", [
            f"{FIG}, panel C ({'E: mRNA expression' if name == 'expression' else 'A: promoter accessibility'}): "
            f"the rows of the heatmap, from the top.",
            f"row: the row (0 at the top). gene_id: the {what}. The colors of the row are the values of the row of "
            f"data/profiles/{src} at the first 256 times (0 to 5.977 h, the 6 h column repeats 0 h), viridis, 0 to 1.",
            "peak_column, peak_time_h: the time of the highest value (the first if there are ties). The rows are sorted "
            "by peak_column (stable sort, ties keep the order of the file).",
        ])
    nums = pd.DataFrame([(k, int(v)) for k, v in info.items()], columns=["quantity", "value"])
    common.write_tsv(nums, "supp_profiles_C_numbers.tsv", [
        f"{FIG}, panel C: the rows of the two tables and the rows that the heatmaps draw.",
        "E_rows: rows of rnaexpr_scaled_v2. E_fitted: the rows of the genes of scaling_terms_expression_genes.csv "
        "(drawn). E_nonflat: rows with max - min > 1e-9. A_rows: rows of chraccs_scaled_v2. A_nonflat: rows with "
        "max - min > 1e-9 (drawn).",
    ])
    print(f"{KEY} C: {info['E_fitted']:,} genes (E), {info['A_nonflat']:,} promoter windows (A)")


# ---------------------------------------------------------------- D
def factor_grid() -> None:
    import profiles_factor_expr as F
    T = F.load()
    common.emit(FACTOR_GRID, F.grid(T, "umi", F.YL))
    fac = F.factors(T)
    ylim = F.YL["umi_log"]
    p = T["profile_umi_per_cell"]
    common.write_tsv(p[["factor", "gene_id", "time_h", "umi_per_cell", "umi_lo", "umi_hi", "pct_expressing"]],
                     "supp_profiles_D_fit.tsv", [
        f"{FIG}, panel D: the fit of the UMIs per cell of each factor along the cycle (colored line), with the 95% "
        "band of 200 cell bootstrap refits, 257 times.",
        "factor, gene_id: the factor. time_h: time (h). umi_per_cell: the fit (UMIs per cell, log axis 0.002 to 4. "
        "Values <= 0 are not drawn). umi_lo, umi_hi: the band (umi_lo drawn at 0.001 or more).",
        "pct_expressing: the same fit of the share of cells with UMI > 0, in % (gray line and shading of the strip).",
    ])
    w = T["points_window_means"].copy()
    y = w["umi_per_cell"].to_numpy()
    w["marker"] = np.where((y <= 0) | (y < ylim[0]), "triangle_bottom", np.where(y > ylim[1], "triangle_top", "dot"))
    common.write_tsv(w[["factor", "gene_id", "window", "time_h", "n_cells", "umi_per_cell", "pct_detected", "marker"]],
                     "supp_profiles_D_window_means.tsv", [
        f"{FIG}, panel D: the 128 window means of each factor (black dots, the input of the fit).",
        "factor, gene_id: the factor. window, time_h: the window and its center (h). n_cells: cells in the window. "
        "umi_per_cell: mean UMIs per cell. pct_detected: % of the cells with UMI > 0 (gray dots of the strip, "
        "not drawn above strip_top_pct of supp_profiles_D_factors.tsv).",
        "marker: dot, or an open triangle on the edge of the axis: triangle_bottom (mean 0 or below 0.002), "
        "triangle_top (above 4).",
    ])
    strip = []
    for f in fac["factor"]:
        pp, ww = F._sub(T, "profile_umi_per_cell", f), F._sub(T, "points_window_means", f)
        strip.append(F.nice_max(max(pp.pct_expressing.max(), ww.pct_detected.quantile(0.98)) * 1.05))
    g = fac[["factor", "gene_id", "family", "fig1_row_order"]].copy()
    g.insert(0, "grid_position", np.arange(1, len(g) + 1))
    g["strip_top_pct"] = strip
    common.write_tsv(g, "supp_profiles_D_factors.tsv", [
        f"{FIG}, panel D: the 21 factors in the order of the grid (left to right, top to bottom), as the rows of Fig 1B.",
        "grid_position: the place in the grid. family: the color of the line (AP2, EpiF, Myb or other). "
        "fig1_row_order: the row in Fig 1B. strip_top_pct: the top of the y axis of the strip (%).",
    ])
    common.write_tsv(T["profile_total_umi"], "supp_profiles_D_total_fit.tsv", [
        f"{FIG}, panel D, bottom: the fit of the total UMIs per cell (all genes), with the 95% cell bootstrap band, "
        "257 times.",
        "time_h: time (h). total_umi_per_cell: the fit (black line). total_umi_lo, total_umi_hi: the band (gray).",
    ])
    common.write_tsv(T["points_total_umi_window_means"], "supp_profiles_D_total_window_means.tsv", [
        f"{FIG}, panel D, bottom: the 128 window means of the total UMIs per cell (black dots).",
        "window, time_h: the window and its center (h). n_cells: cells in the window. total_umi_per_cell: the mean.",
    ])
    print(f"{KEY} D: {len(fac)} factors, {len(w):,} window means")
