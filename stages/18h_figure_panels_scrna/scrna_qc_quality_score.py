"""Table of the feature-space panel of figure supp_scrna_qc: the gated WT barcodes in the space of two
BAM-QC features, with the quality score q.

Origin: supp/scripts/build_qc_quality_score.py of the figure scripts of the paper (see
src/tgrn_paper/NOTICE). Changes: only the table of panel (a), feature_space_wt, is made
(feature_space_wt() here, the first lines of build_tables()). It is returned, not written. The
histograms of panels (b) to (d) and draw() of the item figure are not here: the page layout used
panel (a) only and drew it again (scrna_qc_rerenders.s4_feature_space).
"""
from __future__ import annotations

import pandas as pd


def feature_space_wt(df: pd.DataFrame) -> pd.DataFrame:
    """The WT rows of the per-barcode table (scrna_qc_cell_scores.cell_scores, with the features)."""
    wt = df[df["library"] == "WT"][["library", "dataset", "barcode", "mean_clip_frac", "std_clip_frac",
                                     "mean_base_qual", "qc_score", "outcome"]]
    return wt.reset_index(drop=True)
