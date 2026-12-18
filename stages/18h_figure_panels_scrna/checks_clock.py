"""Checks of supp_clock (Cell-cycle clock): the plotted values against the tables of the original build.

References (data/reference/figures/): the item tables of cc-clock-reference-trajectory (cells_pc_time,
hour_marks, snr), cc-clock-hours-phase (phase_composition, phase_summary), cc-clock-transfer
(wt_self_mapping, time_error_summary), cc-clock-overview (retained_per_library, overview_numbers),
cc-clock-periodic-genes (example_profiles, example_fits) and clock_validation/datasets.csv (the member
table of the figure build, with the label of each library). Fixed inputs: data/supp_figures/supp_clock/.
Cross-checks with the bundled data: the singlets of data/scrna/doublets/ and the counts of stage 17c.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

import common
import legacy_csv

REF = common.REF
INP = common.SUPP / "supp_clock"
FIG = "supp_clock"
SIZES = {
    "supp_clock_A": (848, 673),
    "supp_clock_B": (451, 673),
    "supp_clock_C": (1511, 1417),
    "supp_clock_D_profiles": (2125, 685),
    "supp_clock_D_heatmap": (1889, 1346),
    "supp_clock_E": (1136, 694),
    "supp_clock_F": (4110, 1086),
}


def ref(item: str, name: str) -> pd.DataFrame:
    return legacy_csv.read_csv(REF / item / name)


def sig(a, n: int = 6) -> np.ndarray:
    """The values rounded to n significant digits, as to_csv(float_format="%.<n>g") writes them."""
    return np.array([float(f"{v:.{n}g}") if np.isfinite(v) else v for v in np.asarray(a, float)])


def compare_sig(label, got, want, cols, n=6) -> list[str]:
    """Columns of got, rounded to n significant digits, against want (rtol 1e-12)."""
    bad = []
    if len(got) != len(want):
        return [f"{label}: {len(got)} rows, reference {len(want)}"]
    for c in cols:
        if not common.close(sig(got[c], n), want[c].to_numpy(float)):
            bad.append(f"{label}: column {c} differs from the reference ({n} significant digits)")
    return bad


def check_a_b(bad, notes):
    a = common.read_tsv("supp_clock_A.tsv")
    cells = legacy_csv.read_csv(INP / "clock_cells.csv.gz").rename(columns={"time": "time_h"})
    bad += common.compare_frames("supp_clock_A.tsv", a, cells)
    pc = ref("cc-clock-reference-trajectory", "cells_pc_time.csv.gz")
    bad += common.compare_frames("supp_clock_A.tsv barcodes", a, pc, cols=["barcode"])
    bad += compare_sig("supp_clock_A.tsv", a, pc, ["PC1", "PC2", "PC3", "time_h"])
    cu = common.read_tsv("supp_clock_A_curve.tsv")
    bad += common.compare_frames("supp_clock_A_curve.tsv", cu, legacy_csv.read_csv(INP / "clock_curve.csv.gz"),
                                 cols=["time_h", "PC1", "PC2", "PC3"])
    hm = ref("cc-clock-reference-trajectory", "hour_marks.csv")
    bad += common.compare_frames("supp_clock_A_hours.tsv", common.read_tsv("supp_clock_A_hours.tsv"), hm,
                                 cols=["hour", "curve_index", "time_h", "PC1", "PC2", "PC3"])
    b = common.read_tsv("supp_clock_B.tsv")
    s = ref("cc-clock-reference-trajectory", "snr.csv")
    bad += compare_sig("supp_clock_B.tsv", b, s, ["snr_normalized"])
    bad += common.compare_frames("supp_clock_B.tsv", b, s, cols=["pc", "retained"])
    if list(b.loc[b["retained"], "pc"]) != [1, 2, 3, 4]:
        bad.append("supp_clock_B.tsv: the retained components are not PC1 to PC4")
    notes.append(f"{FIG} A: {len(a):,} cells equal the clock rerun and, at 6 digits, cells_pc_time.csv.gz. "
                 "hour marks equal hour_marks.csv. B: 20 SNR values equal snr.csv (6 digits), PC1-PC4 retained")


def check_c(bad, notes):
    c = common.read_tsv("supp_clock_C.tsv")
    pc = ref("cc-clock-reference-trajectory", "cells_pc_time.csv.gz")
    sm = ref("cc-clock-transfer", "wt_self_mapping.csv.gz")
    bad += common.compare_frames("supp_clock_C.tsv", c, pc, cols=["barcode", "PC1", "PC2"])
    want = pc[["barcode"]].merge(sm[["barcode", "phase_reference"]], on="barcode", how="left")
    bad += common.compare_frames("supp_clock_C.tsv", c, want, cols=["phase_reference"])
    hm = ref("cc-clock-reference-trajectory", "hour_marks.csv")
    bad += common.compare_frames("supp_clock_C_hours.tsv", common.read_tsv("supp_clock_C_hours.tsv"), hm,
                                 cols=["hour", "time_h", "PC1", "PC2"])
    comp = ref("cc-clock-hours-phase", "phase_composition.csv")
    bad += common.compare_frames("supp_clock_C_composition.tsv", common.read_tsv("supp_clock_C_composition.tsv"),
                                 comp)
    ps = ref("cc-clock-hours-phase", "phase_summary.csv")
    got = common.read_tsv("supp_clock_C_phase_summary.tsv")
    bad += common.compare_frames("supp_clock_C_phase_summary.tsv", got, ps)
    if got["n_cells"].sum() != 6985:
        bad.append("supp_clock_C_phase_summary.tsv: the phase labels do not cover the 6,985 WT cells")
    notes.append(f"{FIG} C: {len(c):,} cells, the phase composition ({len(comp)} bins) and the phase medians equal "
                 "the item tables (recomputed from the stored reference table)")


def check_d(bad, notes):
    p = common.read_tsv("supp_clock_D_profiles.tsv")
    ep = ref("cc-clock-periodic-genes", "example_profiles.csv")
    bad += common.compare_frames("supp_clock_D_profiles.tsv", p, ep, cols=["gene_id", "label", "kind"])
    bad += compare_sig("supp_clock_D_profiles.tsv", p, ep, ["pseudotime", "log1p_cp10k"])
    f = common.read_tsv("supp_clock_D_profiles_fits.tsv")
    ef = ref("cc-clock-periodic-genes", "example_fits.csv")
    bad += common.compare_frames("supp_clock_D_profiles_fits.tsv", f, ef, cols=["gene_id", "label"])
    bad += compare_sig("supp_clock_D_profiles_fits.tsv", f, ef, ["pseudotime", "fit"])
    st = common.read_tsv("supp_clock_D_profiles_stats.tsv").set_index("gene_id")
    fit = st.loc[f["gene_id"]]
    again = fit["mesor"].to_numpy() + fit["amplitude"].to_numpy() * np.cos(
        2 * np.pi * (f["pseudotime"].to_numpy() - fit["peak_pseudotime"].to_numpy()))
    if not common.close(again, f["fit"].to_numpy()):
        bad.append("supp_clock_D_profiles_stats.tsv: the fit parameters do not give the fitted curves")
    if list(st["periodic"]) != list(st["fdr"] <= 0.05):
        bad.append("supp_clock_D_profiles_stats.tsv: periodic is not FDR <= 0.05")
    z = common.read_tsv("supp_clock_D_heatmap.tsv")
    zr = legacy_csv.read_csv(INP / "heatmap_zscore.csv.gz")
    bad += common.compare_frames("supp_clock_D_heatmap.tsv", z, zr)
    if z.shape != (5377, 37):
        bad.append(f"supp_clock_D_heatmap.tsv: {z.shape}, expected 5,377 genes x 36 bins")
    notes.append(f"{FIG} D: example profiles ({len(p)} points) and fits ({len(f)} points) equal the item tables "
                 f"(6 digits). Heatmap {len(z):,} genes x 36 bins equal heatmap_zscore.csv.gz")


def check_e(bad, notes, lib):
    e = common.read_tsv("supp_clock_E.tsv")
    bad += common.compare_frames("supp_clock_E.tsv", e, legacy_csv.read_csv(INP / "umap_transfer.csv.gz"))
    n = common.read_tsv("supp_clock_E_neighbors.tsv")
    nb = legacy_csv.read_csv(INP / "example_cell_neighbors.csv")
    bad += common.compare_frames("supp_clock_E_neighbors.tsv", n, nb, cols=["kd_cell", "wt_cell", "weight", "wt_time"])
    pos = e[e["library"] == "WT"].set_index("barcode").loc[n["wt_cell"]]
    if not (common.close(n["wt_umap1"], pos["umap1"]) and common.close(n["wt_umap2"], pos["umap2"])):
        bad.append("supp_clock_E_neighbors.tsv: the UMAP coordinates differ from supp_clock_E.tsv")
    num = common.read_tsv("supp_clock_E_numbers.tsv").set_index("quantity")["value"]
    ov = ref("cc-clock-overview", "overview_numbers.csv").set_index("quantity")["value"]
    pairs = [("transfer genes", "transfer genes (periodic U phase markers)"), ("libraries", "libraries"),
             ("singlets", "singlets, 22 libraries"), ("singlets kept, time error < 0.25 h",
                                                      "retained, time error < 0.25 h")]
    for a, b in pairs:
        if float(num[a]) != float(ov[b]):
            bad.append(f"supp_clock_E_numbers.tsv: {a} {num[a]}, overview_numbers.csv {ov[b]}")
    if (float(num["singlets"]), float(num["singlets kept, time error < 0.25 h"])) != (211052, 198284):
        bad.append("supp_clock_E_numbers.tsv: singlets and kept singlets are not 211,052 and 198,284")
    if float(num["singlets kept, percent"]) != 94.0:
        bad.append("supp_clock_E_numbers.tsv: the percent kept is not 94.0")
    notes.append(f"{FIG} E: {len(e):,} cells and the 20 neighbors equal the transfer tables. Numbers equal "
                 "overview_numbers.csv (5,426 genes, 22 libraries, 198,284 of 211,052 singlets)")


def check_f(bad, notes):
    sm = common.read_tsv("supp_clock_F_self_mapping.tsv")
    sr = ref("cc-clock-transfer", "wt_self_mapping.csv.gz")
    bad += common.compare_frames("supp_clock_F_self_mapping.tsv", sm, sr)
    err = float(np.mean(np.abs(sr["circular_difference_h"])))
    agree = float((sr["phase_reference"] == sr["phase_transferred"]).mean())
    if not (abs(err - 0.061) < 0.0005 and abs(agree - 0.911) < 0.0005) or len(sr) != 6985:
        bad.append(f"wt_self_mapping: {len(sr)} cells, error {err:.4f} h, agreement {agree:.4f}")
    tes = ref("cc-clock-transfer", "time_error_summary.csv").set_index("library").loc["WT self-mapping"]
    if int((sm["time_error_h"] < 0.25).sum()) != int(tes["n_pass_time_error_lt_0p25"]):
        bad.append("supp_clock_F_self_mapping.tsv: the WT cells with time error < 0.25 h differ from "
                   "time_error_summary.csv")
    H2, xe, ye = np.histogram2d(sr["time_h_reference"], sr["time_h_transferred"], bins=60, range=[[0, 6], [0, 6]])
    i, j = np.nonzero(H2)
    want = pd.DataFrame({"reference_bin_left_h": xe[i], "reference_bin_right_h": xe[i + 1],
                         "transferred_bin_left_h": ye[j], "transferred_bin_right_h": ye[j + 1],
                         "n_cells": H2[i, j].astype(int)})
    bins = common.read_tsv("supp_clock_F_self_mapping_bins.tsv")
    bad += common.compare_frames("supp_clock_F_self_mapping_bins.tsv", bins, want)
    if bins["n_cells"].sum() != 6985:
        bad.append("supp_clock_F_self_mapping_bins.tsv: the bins do not hold the 6,985 cells")
    lib = common.read_tsv("supp_clock_F_libraries.tsv")
    rp = ref("cc-clock-overview", "retained_per_library.csv").rename(columns={"sample": "library"})
    want = rp.sort_values("pct_retained").reset_index(drop=True)
    bad += common.compare_frames("supp_clock_F_libraries.tsv", lib, want)
    ds = ref("clock_validation", "datasets.csv").set_index("dataset")["factor"]
    if list(lib["factor"]) != list(ds.loc[lib["library"]]):
        bad.append("supp_clock_F_libraries.tsv: the factor labels differ from the member table datasets.csv")
    if (len(lib), lib["n_singlets"].sum(), lib["n_retained"].sum()) != (22, 211052, 198284):
        bad.append("supp_clock_F_libraries.tsv: not 22 libraries, 211,052 singlets and 198,284 kept")
    notes.append(f"{FIG} F: self-mapping of {len(sm):,} cells equals wt_self_mapping.csv.gz (error {err:.3f} h, "
                 f"agreement {100 * agree:.1f}%), {len(bins)} bins. 22 libraries and labels equal "
                 "retained_per_library.csv and datasets.csv")
    return lib


def check_bundled(lib, bad, notes):
    """The singlets and the kept singlets per library against the doublet calls and stage 17c."""
    dbl = common.DATA / "scrna" / "doublets"
    n = {}
    for s in lib["library"]:
        d = pd.read_csv(dbl / f"{s}.filtered10.doublets.csv.gz", usecols=["singlet"])
        n[s] = int(d["singlet"].sum())
    got = lib.set_index("library")["n_singlets"]
    if any(n[s] != got[s] for s in got.index):
        bad.append("supp_clock_F_libraries.tsv: n_singlets differs from the singlets of data/scrna/doublets/")
    else:
        notes.append(f"{FIG} F: n_singlets of the 22 libraries equal the singlets of data/scrna/doublets/")
    qc = common.ROOT / "outputs" / "17c_tables_scrna" / "scrna_qc_summary.tsv"
    if not qc.is_file():
        notes.append(f"{FIG} F: outputs/17c_tables_scrna/scrna_qc_summary.tsv not found, the counts of stage 17c "
                     "were not compared (run stage 17c)")
        return
    q = pd.read_csv(qc, sep="\t", comment="#").set_index("Library")
    l2 = lib.set_index("library")
    if not ((q.loc[l2.index, "Singlets"] == l2["n_singlets"]).all()
            and (q.loc[l2.index, "Time-filtered cells"] == l2["n_retained"]).all()):
        bad.append("supp_clock_F_libraries.tsv: the singlets or the kept singlets differ from stage 17c")
    else:
        notes.append(f"{FIG} F: n_singlets and n_retained equal Singlets and Time-filtered cells of stage 17c")


def check(images: bool) -> tuple[list[str], list[str]]:
    bad: list[str] = []
    notes: list[str] = []
    check_a_b(bad, notes)
    check_c(bad, notes)
    check_d(bad, notes)
    lib = check_f(bad, notes)
    check_e(bad, notes, lib)
    check_bundled(lib, bad, notes)
    return bad, notes
