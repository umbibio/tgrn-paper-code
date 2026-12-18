"""Tables of the mixture-model panel of figure supp_scrna_qc (q against log10 UMI count, with the two
mixture components).

Origin: supp/scripts/build_qc_mixture_final_cut.py of the figure scripts of the paper (see
src/tgrn_paper/NOTICE). Changes:
- build_tables() takes the per-barcode table (scrna_qc_cell_scores.cell_scores) and returns the
  barcode and summary tables. It writes no file. The UMAP of panel B of the original item is not made.
- refit() is not here. The original fitted the mixture again with scikit-learn, which is not in the
  environment of the repository. Its result, mixture_components.csv, is a fixed input
  (data/supp_figures/supp_scrna_qc/). check_labels() checks it against the stored labels.
- ellipse_params() is unchanged. check_labels() uses it to check the ellipse columns of the components.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

import legacy_csv
import scrna_qc_sm1qc_common as C
from common import SUPP

COMPONENTS = SUPP / "supp_scrna_qc" / "mixture_components.csv"

OUTCOMES = [  # key, color, label, zorder
    ("background", C.C_BG, "Background component", 1),
    ("floor", C.C_FLOOR, r"Cell component, $\leq N_{\min}$ UMIs (removed)", 4),
    ("candidate_below", C.C_MID, r"Candidate cell, $q_i \leq 0.9$", 2),
    ("retained", C.C_KEEP, r"Retained, $q_i > 0.9$", 3),
]


def read_components() -> pd.DataFrame:
    return legacy_csv.read_csv(COMPONENTS)


def ellipse_params(mean, cov, nsd=2.0):
    w, v = np.linalg.eigh(cov)                       # ascending eigenvalues
    ang = np.degrees(np.arctan2(v[1, 1], v[0, 1]))   # direction of the major axis
    return dict(width_major=2 * nsd * np.sqrt(w[1]), height_minor=2 * nsd * np.sqrt(w[0]), angle_deg=ang)


def build_tables(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(mixture_barcodes, mixture_summary) of the original, from the per-barcode table."""
    bar = df[["library", "dataset", "barcode", "log10_total_counts", "total_counts", "qc_score", "gmm_label",
              "outcome"]].rename(columns={"total_counts": "total_umi", "log10_total_counts": "log10_total_umi",
                                          "gmm_label": "mixture_component"})
    summ = []
    for lib, ds in C.LIBS:
        g = df[df["library"] == lib]
        cand = g[g["outcome"].isin(["candidate_below", "retained"])]
        q8 = g["qc_score"] > 0.8
        summ.append(dict(
            library=lib, dataset=ds, n_gated=len(g), n_background_component=int((g["gmm_label"] != 0).sum()),
            n_floor_removed=int((g["outcome"] == "floor").sum()),
            n_floor_removed_q_gt_0p8=int(((g["outcome"] == "floor") & q8).sum()),
            n_candidates=len(cand), n_candidates_q_le_0p8=int((cand["qc_score"] <= 0.8).sum()),
            n_candidates_q_0p8_0p9=int(((cand["qc_score"] > 0.8) & (cand["qc_score"] <= 0.9)).sum()),
            n_retained=int((g["outcome"] == "retained").sum()),
            pct_retained_of_candidates=100 * (g["outcome"] == "retained").sum() / len(cand),
            pct_candidates_q_le_0p8=100 * (cand["qc_score"] <= 0.8).mean(),
            pct_removed_band_of_candidates=100 * ((cand["qc_score"] > 0.8) & (cand["qc_score"] <= 0.9)).mean(),
            pct_q_gt_0p8_in_background_component=100 * (q8 & (g["gmm_label"] != 0)).sum() / q8.sum(),
            min_q_candidates=cand["qc_score"].min()))
    return bar.reset_index(drop=True), pd.DataFrame(summ)


def _log_density(X, mean, cov):
    d = X - mean
    inv = np.linalg.inv(cov)
    return -0.5 * np.einsum("ij,jk,ik->i", d, inv, d) - 0.5 * np.log(np.linalg.det(cov)) - np.log(2 * np.pi)


def check_labels(ext: pd.DataFrame, bad: list[str], notes: list[str]) -> None:
    """The fixed components against the stored labels (the extract). The original fit used the barcodes
    with q > 0 (n_fit), took the component with the higher mean log10 UMI count as the cell component,
    and found that its labels equal the stored labels. Here, each barcode goes to the component with
    the higher weighted density (the rule of GaussianMixture.predict), with the stored 6-digit
    parameters. Also: the ellipse columns follow from the covariances."""
    comp = read_components()
    for lib, ds in C.LIBS:
        g = ext[ext["dataset"] == ds]
        m = g["qc_score"].to_numpy(float) > 0
        X = np.column_stack([np.log10(np.clip(g["total_counts"].to_numpy(float), 1, None))[m],
                             g["qc_score"].to_numpy(float)[m]])
        cc = comp[comp["library"] == lib].set_index("component")
        if sorted(cc.index) != ["background", "cell"]:
            bad.append(f"{lib}: mixture_components.csv needs one cell and one background component")
            continue
        lp = {}
        for k, r in cc.iterrows():
            mean = np.array([r["mean_log10_umi"], r["mean_q"]])
            cov = np.array([[r["cov_log10_umi"], r["cov_log10_umi_q"]], [r["cov_log10_umi_q"], r["cov_q"]]])
            lp[k] = np.log(r["weight"]) + _log_density(X, mean, cov)
            e = ellipse_params(mean, cov)
            for c, v in e.items():
                if c == "angle_deg":       # the direction of an axis is defined up to 180 degrees
                    dv = abs((v - r[c] + 90) % 180 - 90)
                    ok = dv <= 0.01
                else:
                    ok = abs(v - r[c]) <= 1e-4 * abs(r[c])
                if not ok:
                    bad.append(f"{lib} {k}: {c} {r[c]} does not follow from the covariance ({v:.6g})")
        lab = np.where(lp["cell"] >= lp["background"], 0, 1)
        stored = g["gmm_label"].to_numpy()[m]
        nd = int((lab != stored).sum())
        n_fit = int(m.sum())
        if not (cc["n_fit"] == n_fit).all() or not (cc["n_labels_agree_stored"] == n_fit).all():
            bad.append(f"{lib}: n_fit or n_labels_agree_stored of mixture_components.csv is not {n_fit}")
        if cc.loc["cell", "mean_log10_umi"] <= cc.loc["background", "mean_log10_umi"]:
            bad.append(f"{lib}: the cell component does not have the higher mean log10 UMI count")
        if nd:
            bad.append(f"{lib}: {nd} of {n_fit:,} stored labels differ from the labels of the stored components")
        else:
            notes.append(f"{lib}: the stored mixture labels of the {n_fit:,} barcodes with q > 0 follow from the "
                         "stored components (6 digits), and the ellipse columns follow from the covariances")
