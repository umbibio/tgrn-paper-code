"""Checks of figure supp_scrna_qc (Single-cell RNA-seq processing) for verify.py.

Each TSV file against the item table of the original build (data/reference/figures/<item>/), value
by value. The item tables hold rounded values, so the full values of the TSV files are rounded the
same way first:

- qc-filter-overview/filter_counts.csv: counts exact, pct_of_previous to 2 decimals.
- qc-quality-score/feature_space_wt.csv.gz and qc-mixture-final-cut/mixture_barcodes.csv.gz: 6
  significant digits. qc_score went through cell_scores.csv.gz first (10 significant digits), so q is
  rounded to 10, then to 6 digits.
- qc-mixture-final-cut/mixture_summary.csv and qc-doublet-removal/doublet_summary.csv: counts exact,
  the other numbers to 4 decimals.
- qc-doublet-removal/doublet_score_hist.csv: counts exact, bin edges to 6 significant digits.

Also: the components equal the fixed input, the stored mixture labels follow from the components,
and the counts agree between the tables.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

import scrna_qc_cell_scores as CS
import scrna_qc_mixture_final_cut as M
import scrna_qc_sm1qc_common as C
from common import REF, compare_frames, read_tsv

SIZES = {
    "supp_scrna_qc_A": (4110, 685),
    "supp_scrna_qc_B": (1809, 831),
    "supp_scrna_qc_C_plane": (2300, 831),
    "supp_scrna_qc_C_key": (4110, 118),
    "supp_scrna_qc_D": (4110, 604),
}


def sig(x, n: int) -> np.ndarray:
    """The values written with n significant digits and read again (NaN stays NaN)."""
    return np.array([np.nan if np.isnan(v) else float(f"{v:.{n}g}") for v in np.asarray(x, float)])


def rounded(df: pd.DataFrame, six: list[str], q: list[str] = ()) -> pd.DataFrame:
    out = df.copy()
    for c in six:
        out[c] = sig(out[c], 6)
    for c in q:
        out[c] = sig(sig(out[c], 10), 6)
    return out


def check(images: bool) -> tuple[list[str], list[str]]:
    bad: list[str] = []
    notes: list[str] = []

    # A: filter flow
    a = read_tsv("supp_scrna_qc_A.tsv")
    ref = pd.read_csv(REF / "qc-filter-overview" / "filter_counts.csv")
    ref["step_label"] = ref["step_label"].str.replace("\n", " ")       # the TSV has one line per row
    b = compare_frames("supp_scrna_qc_A.tsv", a, ref.drop(columns="stage_counts_key"),
                       digits={"pct_of_previous": 2})
    bad += b
    if not b:
        notes.append(f"supp_scrna_qc_A.tsv: {len(a)} rows equal filter_counts.csv (counts exact, percentages to "
                     "2 decimals)")

    # B: feature space of WT
    fs = read_tsv("supp_scrna_qc_B.tsv")
    ref = pd.read_csv(REF / "qc-quality-score" / "feature_space_wt.csv.gz")
    b = compare_frames("supp_scrna_qc_B.tsv", rounded(fs, ["mean_clip_frac", "std_clip_frac", "mean_base_qual"],
                                                      ["qc_score"]), ref)
    if len(fs) != 20272:
        b.append(f"supp_scrna_qc_B.tsv: {len(fs)} barcodes, expected the 20,272 gated WT barcodes")
    bad += b
    if not b:
        notes.append(f"supp_scrna_qc_B.tsv: {len(fs):,} barcodes equal feature_space_wt.csv.gz (6 digits)")

    # C: mixture planes
    bar = read_tsv("supp_scrna_qc_C_plane.tsv")
    ref = pd.read_csv(REF / "qc-mixture-final-cut" / "mixture_barcodes.csv.gz")
    b = compare_frames("supp_scrna_qc_C_plane.tsv", rounded(bar, ["log10_total_umi"], ["qc_score"]), ref)
    bad += b
    if not b:
        notes.append(f"supp_scrna_qc_C_plane.tsv: {len(bar):,} barcodes equal mixture_barcodes.csv.gz (6 digits)")
    comp = read_tsv("supp_scrna_qc_C_plane_components.tsv")
    b = compare_frames("supp_scrna_qc_C_plane_components.tsv", comp, M.read_components())
    bad += b
    if not b:
        notes.append("supp_scrna_qc_C_plane_components.tsv: equals the fixed input mixture_components.csv")
    summ = read_tsv("supp_scrna_qc_C_plane_summary.tsv")
    ref = pd.read_csv(REF / "qc-mixture-final-cut" / "mixture_summary.csv")
    dec = {c: 4 for c in ref.columns if ref[c].dtype.kind == "f"}
    b = compare_frames("supp_scrna_qc_C_plane_summary.tsv", summ, ref, digits=dec)
    for lib in C.LABELS:
        g = bar[bar["library"] == lib]["outcome"].value_counts()
        s = summ[summ["library"] == lib].iloc[0]
        if (g.get("retained", 0), g.get("floor", 0), g.get("background", 0)) != \
                (s["n_retained"], s["n_floor_removed"], s["n_background_component"]):
            b.append(f"supp_scrna_qc_C_plane: the outcomes of {lib} do not give the counts of the summary")
    bad += b
    if not b:
        notes.append("supp_scrna_qc_C_plane_summary.tsv: equals mixture_summary.csv (counts exact, others to "
                     "4 decimals) and the outcome counts of the barcodes")
    M.check_labels(CS.read_extract(), bad, notes)
    key = read_tsv("supp_scrna_qc_C_key.tsv")
    if not set(bar["outcome"]) <= set(key["element"]) or len(key) != 6:
        bad.append("supp_scrna_qc_C_key.tsv: the key does not have the 4 outcomes and 2 lines")

    # D: doublet scores
    h = read_tsv("supp_scrna_qc_D.tsv")
    ref = pd.read_csv(REF / "qc-doublet-removal" / "doublet_score_hist.csv")
    b = compare_frames("supp_scrna_qc_D.tsv", rounded(h, ["bin_left", "bin_right"]), ref)
    bad += b
    if not b:
        notes.append(f"supp_scrna_qc_D.tsv: {len(h)} bins equal doublet_score_hist.csv")
    ds = read_tsv("supp_scrna_qc_D_summary.tsv")
    ref = pd.read_csv(REF / "qc-doublet-removal" / "doublet_summary.csv")
    dec = {c: 4 for c in ref.columns if ref[c].dtype.kind == "f"}
    b = compare_frames("supp_scrna_qc_D_summary.tsv", ds, ref, digits=dec)
    for _, s in ds.iterrows():
        for tool in ("scrublet", "scdblfinder"):
            g = h[(h["library"] == s["library"]) & (h["tool"] == tool)].groupby("label")["n_cells"].sum()
            if g.sum() != s["n_cells_q_gt_0p9"] or g.get("doublet", 0) != s[f"n_{tool}_doublets"]:
                b.append(f"supp_scrna_qc_D: the histogram of {s['library']} {tool} does not give the summary counts")
    bad += b
    if not b:
        notes.append("supp_scrna_qc_D_summary.tsv: equals doublet_summary.csv (counts exact, others to 4 decimals) "
                     "and the sums of the histogram")
    return bad, notes
