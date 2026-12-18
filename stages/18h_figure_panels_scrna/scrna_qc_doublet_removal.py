"""Tables of the doublet panel of figure supp_scrna_qc: the Scrublet and scDblFinder scores of the cells
with q > 0.9, by call, and the inferred thresholds.

Origin: supp/scripts/build_qc_doublet_removal.py of the figure scripts of the paper (see
src/tgrn_paper/NOTICE). Changes:
- build_tables() takes the per-barcode table as the original read it (scrna_qc_cell_scores.as_written:
  the scores with 6 significant digits) and the inferred thresholds
  (scrna_qc_cell_scores.doublet_thresholds), and returns the histogram and the summary. It writes no
  file.
- The WT UMAP of panel (a) (it needs the embedding of the q > 0.8 cells) and draw() of the item
  figure are not here: the page layout used panel (b) only and drew it again
  (scrna_qc_rerenders.s4_doublets).
The histogram, the counts and the asserts are unchanged.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

import scrna_qc_sm1qc_common as C

TOOLS = [("scrublet", "Scrublet score"), ("scdblfinder", "scDblFinder score")]


def call(df):
    s = df["scrublet_label"].to_numpy() == "doublet"
    d = df["scdblfinder_label"].to_numpy() == "doublet"
    return np.where(s & d, "both", np.where(s, "scrublet_only", np.where(d, "scdblfinder_only", "singlet")))


def build_tables(df: pd.DataFrame, thr: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(doublet_score_hist, doublet_summary). thr: dataset -> tool -> inferred threshold."""
    df = df[df["passed_qc"]].copy()
    df["doublet_call"] = call(df)
    assert ((df["doublet_call"] == "singlet") == df["singlet"]).all()

    bins = np.linspace(0, 1, 101)
    rows, summ = [], []
    for lib, ds in C.LIBS:
        g = df[df["library"] == lib]
        for tool, _ in TOOLS:
            for lab in ("singlet", "doublet"):
                h, e = np.histogram(g.loc[g[f"{tool}_label"] == lab, f"{tool}_score"].clip(0, 1), bins=bins)
                rows += [dict(library=lib, dataset=ds, tool=tool, label=lab, bin_left=e[i], bin_right=e[i + 1],
                              n_cells=int(h[i])) for i in range(len(h))]
        n = len(g)
        ns = int((g["scrublet_label"] == "doublet").sum())
        nd = int((g["scdblfinder_label"] == "doublet").sum())
        nb = int((g["doublet_call"] == "both").sum())
        summ.append(dict(library=lib, dataset=ds, n_cells_q_gt_0p9=n, n_scrublet_doublets=ns,
                         n_scdblfinder_doublets=nd, n_both=nb, n_scrublet_only=ns - nb, n_scdblfinder_only=nd - nb,
                         n_removed=ns + nd - nb, n_singlets=int((g["doublet_call"] == "singlet").sum()),
                         pct_scrublet=100 * ns / n, pct_scdblfinder=100 * nd / n,
                         scrublet_threshold=thr[ds]["scrublet"],
                         scdblfinder_threshold=thr[ds]["scdblfinder"]))
    return pd.DataFrame(rows), pd.DataFrame(summ)
