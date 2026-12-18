"""Checks of supp_profiles (Expression and accessibility profiles): the plotted values against the tables of
the original build and against the bundled data.

The original build of A, B and C wrote no tables. The plotted values of A and C are made again here from
the inputs, with code that is independent of the drawing. The references of B and D are the tables of the
item builds (copies and column extracts in data/supp_figures/supp_profiles/, extract_profiles.py checks
them against their sources).

Cross-checks with the bundled data: the cells and times of B against the WT annotation and the kept
scATAC cells of A, the window means of B against its per-cell values, the scaled accessibility profile
of B against data/profiles/chraccs_scaled_v2.csv.gz, the windows of D against the WT annotation and the
total UMIs of stage 17c (data/scrna/h5ad_extract/), and, when the scrna part is in data/scrna/h5ad/, the
UMI counts of B and D against the counts of the filtered WT object.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

import common
import legacy_csv

INP = common.SUPP / "supp_profiles"
FIG = "supp_profiles"
GENE = "TGME49_251740"         # AP2XII-9
PHASES = ["G1a", "G1b", "S", "M", "C"]
SIZES = {
    "supp_profiles_A": (4110, 1370),
    "supp_profiles_B": (4110, 1629),
    "supp_profiles_C": (4110, 1417),
    "supp_profiles_D": (3900, 5670),
}


def inp(name: str) -> pd.DataFrame:
    return legacy_csv.read_csv(INP / name)


def labels(name: str) -> pd.DataFrame:
    d = pd.read_csv(INP / name)
    return d.set_index(d.columns[0])


def window_means(t, X):
    """The 128 window means of the spline input (sclab NDBSpline, grid 128 on 0 to 6 h, window of one grid
    step on each side, periodic), as factor_expr_fit.window_means of the figure build."""
    grid = np.linspace(0, 6, 129)[:-1]
    half = 6 / 128
    m, n = [], []
    for c in grid:
        lo, hi = c - half, c + half
        k = ((t >= lo) & (t <= hi)) | ((t >= lo + 6) & (t <= hi + 6)) | ((t >= lo - 6) & (t <= hi - 6))
        m.append(X[k].mean(axis=0))
        n.append(int(k.sum()))
    return grid, np.array(m), np.array(n)


def wt_times() -> pd.Series:
    a = pd.read_csv(common.DATA / "scrna" / "annotations" / "RH_221220.WT.filtered10.annotations.nodupsPureCCA.csv.gz",
                    index_col=0)
    return a.loc[a["time"].notna(), "time"]


def wt_counts(genes: list[str]):
    """UMI counts of genes in the cells of the filtered WT object (scrna part), or None when it is not there."""
    p = common.DATA / "scrna" / "h5ad" / "RH_221220.WT.filtered10.h5ad"
    if not p.is_file():
        return None
    import h5py
    with h5py.File(p, "r") as h:
        cells = h["obs"][h["obs"].attrs["_index"]][:].astype(str)
        var = h["var"][h["var"].attrs["_index"]][:].astype(str)
        c = h["layers"]["counts"]
        assert c.attrs["encoding-type"] == "csc_matrix"
        ip = c["indptr"][:]
        out = {}
        col = {g: i for i, g in enumerate(var)}
        for g in genes:
            j = col[g]
            v = np.zeros(len(cells))
            v[c["indices"][ip[j]:ip[j + 1]]] = c["data"][ip[j]:ip[j + 1]]
            out[g] = v
    return pd.DataFrame(out, index=cells)


# ---------------------------------------------------------------- A
def check_a(bad, notes):
    gex = labels("atac_multiome_rna.csv.gz")
    sca = labels("atac_scatac.csv.gz")
    atm = pd.read_csv(INP / "atac_multiome_atac.csv.gz")
    ref = labels("atac_reference_cells.csv.gz")
    want = [len(ref), len(gex), int((gex["time_error"] < 0.25).sum()), len(atm), int((atm["n_features"] >= 5).sum()),
            len(sca), int((sca["time_error"] < 0.25).sum())]
    got = common.read_tsv("supp_profiles_A_numbers.tsv")["value"].tolist()
    if got != want:
        bad.append(f"supp_profiles_A_numbers.tsv: {got}, the inputs give {want}")
    # the numbers of the caption draft and of sources.csv of the page layout
    if want != [16810, 11897, 11385, 11678, 11131, 8925, 3526]:
        bad.append(f"panel A: the counts {want} differ from the page layout (16,810, 11,897, 11,385, 11,678, 11,131, "
                   "8,925, 3,526)")
    edges = 10 ** np.linspace(-3, np.log10(2), 50)
    te = common.read_tsv("supp_profiles_A_time_error.tsv")
    w = pd.DataFrame({"bin_left_h": edges[:-1], "bin_right_h": edges[1:]})
    for k, d in (("rna", gex), ("scatac", sca)):
        x = np.minimum(np.maximum(d["time_error"].to_numpy(), 1e-3), 2)
        n = np.array([((x >= a) & ((x < b) if i < 48 else (x <= b))).sum() for i, (a, b) in
                      enumerate(zip(edges[:-1], edges[1:]))])
        w[f"n_{k}"] = n
        w[f"density_{k}"] = n / n.sum() / np.diff(edges)
        if n.sum() != len(d):
            bad.append(f"supp_profiles_A_time_error.tsv: {k} bins hold {n.sum()} of {len(d)} cells")
    bad += common.compare_frames("supp_profiles_A_time_error.tsv", te, w)
    tt = common.read_tsv("supp_profiles_A_time.tsv")
    k = sca[sca["time_error"] < 0.25]
    b = np.arange(25) * 0.25
    w = pd.DataFrame({"bin_left_h": b[:-1], "bin_right_h": b[1:]})
    for ph in PHASES:
        x = k.loc[k["cc_phase"] == ph, "time"].to_numpy()
        w[f"n_{ph}"] = [int(((x >= lo) & ((x < hi) if i < 23 else (x <= hi))).sum()) for i, (lo, hi) in
                        enumerate(zip(b[:-1], b[1:]))]
    w["n_total"] = w[[f"n_{ph}" for ph in PHASES]].sum(axis=1)
    bad += common.compare_frames("supp_profiles_A_time.tsv", tt, w)
    if tt["n_total"].sum() != 3526:
        bad.append("supp_profiles_A_time.tsv: the bars do not hold the 3,526 kept cells")
    notes.append(f"{FIG} A: the counts equal the page layout (16,810, 11,897 with 11,385 kept, 11,678 with 11,131 after "
                 "QC, 8,925 with 3,526 kept). The 2 x 49 time-error bins and the 24 x 5 time bars equal a recount of "
                 "the label tables")


# ---------------------------------------------------------------- B
def check_b(bad, notes):
    ec, ew, ep = inp("expr_points_cells.csv.gz"), inp("expr_points_window_means.csv"), inp("expr_profiles.csv")
    ac, aw, ap = inp("atac_points_cells.csv.gz"), inp("atac_points_window_means.csv"), inp("atac_profiles.csv")
    for name, ref, cols in (
            ("supp_profiles_B_expression_cells.tsv", ec, ["cell_barcode", "time_h", "expr_lognorm", "expr_imputed_level"]),
            ("supp_profiles_B_expression_windows.tsv", ew, ["window", "time_h", "expr_imputed_level", "expr_scaled"]),
            ("supp_profiles_B_expression_fit.tsv", ep, ["time_h", "fit_imputed_level", "scaled"]),
            ("supp_profiles_B_accessibility_cells.tsv", ac, ["cell_barcode", "time_h", "y_level", "yhat_level"]),
            ("supp_profiles_B_accessibility_windows.tsv", aw, ["window", "time_h", "n_cells", "ybar_level",
                                                              "ybar_scaled"]),
            ("supp_profiles_B_accessibility_fit.tsv", ap, ["time_h", "fit_level", "scaled"])):
        bad += common.compare_frames(name, common.read_tsv(name), ref, cols=cols)
        if (ref["gene_id"] != GENE).any():
            bad.append(f"{name}: the reference has rows of a gene other than AP2XII-9")
    jit = common.read_tsv("supp_profiles_B_accessibility_cells.tsv")["jitter"].to_numpy()
    if not common.close(jit, np.random.default_rng(0).uniform(-0.03, 0.03, len(ac))):
        bad.append("supp_profiles_B_accessibility_cells.tsv: jitter is not default_rng(0).uniform(-0.03, 0.03)")
    es = pd.to_numeric(inp("expr_summary.csv").set_index("quantity")["value"], errors="coerce")
    asu = pd.to_numeric(inp("atac_summary.csv").set_index("quantity")["value"], errors="coerce")
    num = common.read_tsv("supp_profiles_B_numbers.tsv")
    want = [es["sigma_g"], es["m_g"], es["peak_time_h"], asu["n_cells"], asu["sigma_g"], asu["m_g"], asu["scaled_min"]]
    if not common.close(num["value"], want):
        bad.append("supp_profiles_B_numbers.tsv: differs from summary.csv of the item builds")
    # the cells and the times against the bundled data
    t = wt_times()
    if list(ec["cell_barcode"]) != list(t.index) or not np.array_equal(ec["time_h"], t.round(5)):
        bad.append("expr_points_cells.csv.gz: the cells or times differ from the 6,985 timed WT cells of the annotation")
    sca = labels("atac_scatac.csv.gz")
    kept = sca[sca["time_error"] < 0.25]
    if list(ac["cell_barcode"]) != list(kept.index) or not np.array_equal(ac["time_h"], kept["time"].round(5)):
        bad.append("atac_points_cells.csv.gz: the cells or times differ from the kept scATAC cells of panel A")
    # window means from the per-cell values (the tables are rounded to 6 decimals), at the unrounded times
    _, m, _ = window_means(t.to_numpy(), ec[["expr_lognorm", "expr_imputed_level"]].to_numpy())
    _, m2, n2 = window_means(kept["time"].to_numpy(), ac[["yhat_level", "yhat_unit_var"]].to_numpy())
    dw = max(np.abs(m[:, 0] - ew["expr_lognorm"]).max(), np.abs(m[:, 1] - ew["expr_imputed_level"]).max(),
             np.abs(m2[:, 0] - aw["ybar_level"]).max(), np.abs(m2[:, 1] - aw["ybar_unit_var"]).max())
    if dw > 2e-6 or list(n2) != list(aw["n_cells"]):
        bad.append(f"panel B: the window means differ from the means of the per-cell values ({dw:.2g})")
    # the scaled profiles: fit / divisor, and the stored accessibility profile of data/profiles
    ds = max(np.abs(ep["fit_unit_var"] / es["divisor"] - ep["scaled"]).max(),
             np.abs(ap["fit_unit_var"] / asu["divisor_stored"] - ap["scaled"]).max())
    if ds > 2e-6:
        bad.append(f"panel B: scaled is not fit / divisor ({ds:.2g})")
    A = pd.read_csv(common.DATA / "profiles" / "chraccs_scaled_v2.csv.gz", index_col=0)
    if not np.array_equal(ap["scaled"].to_numpy(), A.loc[GENE].to_numpy().round(6)):
        bad.append("atac_profiles.csv: scaled differs from the row of chraccs_scaled_v2.csv.gz (6 decimals)")
    E = pd.read_csv(common.DATA / "profiles" / "rnaexpr_scaled_v2.csv.gz", index_col=0)
    r = np.corrcoef(ep["scaled"], E.loc[GENE])[0, 1]
    notes.append(f"{FIG} B: the 13 plotted columns equal the tables of the item builds. The 6,985 WT cells and the "
                 "3,526 scATAC cells and their times equal the annotation and the kept cells of A. The window means "
                 f"equal the means of the per-cell values (to {dw:.1g}). The A profile equals chraccs_scaled_v2 "
                 f"(6 decimals). The E profile is the 6,985-cell build, not rnaexpr_scaled_v2 (Pearson r {r:.3f})")
    cnt = wt_counts([GENE])
    if cnt is None:
        notes.append(f"{FIG} B: data/scrna/h5ad/ not found, the UMI counts were not compared (scrna part)")
    elif not np.array_equal(cnt.loc[ec["cell_barcode"], GENE].to_numpy(), ec["umi_count"].to_numpy()):
        bad.append("expr_points_cells.csv.gz: umi_count differs from the counts of RH_221220.WT.filtered10.h5ad")
    else:
        notes.append(f"{FIG} B: umi_count of the 6,985 cells equals the counts of RH_221220.WT.filtered10.h5ad")


# ---------------------------------------------------------------- C
def check_c(bad, notes):
    E = pd.read_csv(common.DATA / "profiles" / "rnaexpr_scaled_v2.csv.gz", index_col=0)
    A = pd.read_csv(common.DATA / "profiles" / "chraccs_scaled_v2.csv.gz", index_col=0)
    te = set(inp("scaling_terms_expression_genes.csv")["gene_id"])
    if not te <= set(E.index):
        bad.append("scaling_terms_expression_genes.csv: genes that are not in rnaexpr_scaled_v2.csv.gz")
    t = E.columns.astype(float).to_numpy()
    rng_e = E.max(axis=1) - E.min(axis=1)
    rng_a = A.max(axis=1) - A.min(axis=1)
    for name, M in (("expression", E[E.index.isin(te)]), ("accessibility", A[rng_a > 1e-9])):
        X = M.to_numpy()[:, :256]
        pk = X.argmax(axis=1)
        idx = sorted(range(len(pk)), key=lambda i: (pk[i], i))
        want = pd.DataFrame({"row": np.arange(len(idx)), "gene_id": M.index[idx], "peak_column": pk[idx],
                             "peak_time_h": t[pk[idx]]})
        bad += common.compare_frames(f"supp_profiles_C_{name}.tsv", common.read_tsv(f"supp_profiles_C_{name}.tsv"), want)
    info = dict(E_rows=len(E), E_fitted=len(te), E_nonflat=int((rng_e > 1e-9).sum()), A_rows=len(A),
                A_nonflat=int((rng_a > 1e-9).sum()))
    got = common.read_tsv("supp_profiles_C_numbers.tsv").set_index("quantity")["value"].to_dict()
    if got != info or list(info.values()) != [9185, 6469, 6834, 8761, 8154]:
        bad.append(f"supp_profiles_C_numbers.tsv: {got}, expected {info} (9,185, 6,469, 6,834, 8,761, 8,154)")
    notes.append(f"{FIG} C: the heatmap rows (6,469 genes, 8,154 promoter windows) and their order by peak time equal "
                 "a sort of data/profiles/*_scaled_v2.csv.gz. The counts equal the page layout")


# ---------------------------------------------------------------- D
def check_d(bad, notes):
    p, w = inp("umi_profile.csv"), inp("umi_window_means.csv")
    tp, tw, fs = inp("total_umi_profile.csv"), inp("total_umi_window_means.csv"), inp("factor_summary.csv")
    bad += common.compare_frames("supp_profiles_D_fit.tsv", common.read_tsv("supp_profiles_D_fit.tsv"), p)
    got = common.read_tsv("supp_profiles_D_window_means.tsv")
    bad += common.compare_frames("supp_profiles_D_window_means.tsv", got, w)
    y = w["umi_per_cell"].to_numpy()
    mk = np.where(y > 4.0, "triangle_top", np.where((y <= 0) | (y < 0.002), "triangle_bottom", "dot"))
    if list(got["marker"]) != list(mk):
        bad.append("supp_profiles_D_window_means.tsv: marker does not follow the axis range 0.002 to 4")
    bad += common.compare_frames("supp_profiles_D_total_fit.tsv", common.read_tsv("supp_profiles_D_total_fit.tsv"), tp)
    bad += common.compare_frames("supp_profiles_D_total_window_means.tsv",
                                 common.read_tsv("supp_profiles_D_total_window_means.tsv"), tw)
    fac = common.read_tsv("supp_profiles_D_factors.tsv")
    order = fs.sort_values("fig1_row_order").reset_index(drop=True)
    bad += common.compare_frames("supp_profiles_D_factors.tsv", fac, order, cols=["factor", "gene_id", "family",
                                                                                 "fig1_row_order"])
    tops = []
    for f in fac["factor"]:
        a, b = p[p["factor"] == f], w[w["factor"] == f]
        v = max(a["pct_expressing"].max(), b["pct_detected"].quantile(0.98)) * 1.05
        tops.append(next(s for s in (1, 2, 3, 5, 10, 15, 20, 25, 30, 40, 50, 60, 80, 100) if v <= s))
    if list(fac["strip_top_pct"]) != tops or len(fac) != 21 or list(fac["grid_position"]) != list(range(1, 22)):
        bad.append("supp_profiles_D_factors.tsv: not 21 factors, or a strip top differs")
    fc = pd.read_csv(common.DATA / "common" / "factors.csv").set_index("gene_id")
    for _, r in fac.iterrows():
        names = {fc.loc[r["gene_id"], "factor"]} | set(str(fc.loc[r["gene_id"], "aliases"]).split(";")) \
            if r["gene_id"] in fc.index else set()
        if r["factor"] not in names:
            bad.append(f"supp_profiles_D_factors.tsv: {r['factor']} {r['gene_id']} is not in data/common/factors.csv")
    # the windows against the WT annotation, the total UMIs against stage 17c
    t = wt_times()
    obs = pd.read_csv(common.DATA / "scrna" / "h5ad_extract" / "filtered10_obs.tsv.gz", sep="\t")
    obs = obs[obs["library"] == "RH_221220.WT"].set_index("barcode")
    grid, m, n = window_means(t.to_numpy(), obs.loc[t.index, ["total_counts"]].to_numpy(float))
    rel = float(np.abs(m[:, 0] / tw["total_umi_per_cell"] - 1).max())
    if list(n) != list(tw["n_cells"]) or not np.array_equal(grid, tw["time_h"]) or \
            any(list(w.loc[w["factor"] == f, "n_cells"]) != list(n) for f in fac["factor"]):
        bad.append("panel D: the cells per window differ from the 6,985 timed WT cells of the annotation")
    # The item counted the UMIs of all genes of the raw matrix. total_counts of stage 17c counts the genes that
    # the filter kept, so the two means differ a little (2.0e-4 at most).
    if rel > 5e-4:
        bad.append(f"supp_profiles_D_total_window_means.tsv: differs from the mean total_counts of stage 17c ({rel:.2g})")
    notes.append(f"{FIG} D: the plotted columns equal the tables of the item build (21 factors, 2,688 window means). "
                 "The cells per window equal the timed WT cells of the annotation. The total UMI means are within "
                 f"{rel:.1g} of the mean total_counts of stage 17c")
    cnt = wt_counts(list(order["gene_id"]))
    if cnt is None:
        notes.append(f"{FIG} D: data/scrna/h5ad/ not found, the UMI window means were not made again (scrna part)")
        return
    X = cnt.loc[t.index, list(order["gene_id"])].to_numpy()
    _, mu, _ = window_means(t.to_numpy(), np.hstack([X, 100.0 * (X > 0)]))
    k = len(order)
    W = w.set_index(["gene_id", "window"])
    d1 = max(np.abs(mu[:, j] - W.loc[g, "umi_per_cell"].to_numpy()).max() for j, g in enumerate(order["gene_id"]))
    d2 = max(np.abs(mu[:, k + j] - W.loc[g, "pct_detected"].to_numpy()).max() for j, g in enumerate(order["gene_id"]))
    if d1 > 6e-7 or d2 > 6e-7:
        bad.append(f"supp_profiles_D_window_means.tsv: differs from the counts of RH_221220.WT.filtered10.h5ad "
                   f"({d1:.2g}, {d2:.2g})")
    else:
        notes.append(f"{FIG} D: umi_per_cell and pct_detected of the 21 x 128 windows equal the counts of "
                     f"RH_221220.WT.filtered10.h5ad (to {max(d1, d2):.1g}, 6 decimals)")


def check(images: bool) -> tuple[list[str], list[str]]:
    bad: list[str] = []
    notes: list[str] = []
    check_a(bad, notes)
    check_b(bad, notes)
    check_c(bad, notes)
    check_d(bad, notes)
    return bad, notes
