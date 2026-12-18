"""The per-barcode table of the cell quality-control panels (figure supp_scrna_qc), from the data of the
repository.

Origin: load_dataset(), the inferred doublet thresholds and the write formats of cell_scores.csv.gz in
supp/scripts/build_scrna_qc_filtering.py of the figure scripts of the paper (see src/tgrn_paper/NOTICE).
The panels of the original build read the per-barcode table cell_scores.csv.gz of that script. This
module makes the rows of the three example libraries again:

- The gated barcodes (the read gate), their UMI count total_counts, the quality score qc_score, the
  mixture label gmm_label and the candidate flag selected: data/supp_figures/supp_scrna_qc/
  nb00_gated_barcodes.csv.gz, an extract of the regeneration output of nb00 (extract_scrna_qc.py).
- The BAM-QC features: data/scrna/cellranger/<library>.bam_qc_per_cell.csv.gz.
- The stored qc_score of the cells with q > 0.9 (it replaces the regenerated value, as in the
  original): data/scrna/h5ad_extract/filtered10_obs.tsv.gz (stage 17c).
- The doublet scores and calls: data/scrna/doublets/<library>.filtered10.doublets.csv.gz.

Changes: the inputs are the files above, in place of the nb00 output, the filtered objects and the
csv folder of tgrn-data. Only the columns of the panels are made (no time, no shared embedding). The
original wrote the table with 6 significant digits (10 for qc_score). as_written() gives the values
that the original panels read from that file.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

import legacy_csv
from common import DATA, SUPP

EXTRACT = SUPP / "supp_scrna_qc" / "nb00_gated_barcodes.csv.gz"
BAMQC = DATA / "scrna" / "cellranger"
DOUBLETS = DATA / "scrna" / "doublets"
FILTERED10_OBS = DATA / "scrna" / "h5ad_extract" / "filtered10_obs.tsv.gz"
FEATURES = ["n_reads", "mean_clip_frac", "std_clip_frac", "mean_base_qual", "mean_nm"]

# the formats of cell_scores.csv.gz (build_scrna_qc_filtering.build_tables)
FMT6 = ["mean_clip_frac", "std_clip_frac", "mean_base_qual", "mean_nm", "log10_total_counts", "scrublet_score",
        "scdblfinder_score"]
FMT_Q = "%.10g"


def read_extract() -> pd.DataFrame:
    return pd.read_csv(EXTRACT)


def bam_qc_chunks(ds: str):
    """The BAM-QC table of a library in parts of 200,000 rows (the table of WT has 1.4 million rows)."""
    yield from pd.read_csv(BAMQC / f"{ds}.bam_qc_per_cell.csv.gz", index_col=0, usecols=["cb", *FEATURES],
                           chunksize=200_000)


def read_bam_qc(ds: str, keep) -> pd.DataFrame:
    """The rows of the barcodes in keep (in the order of the table)."""
    keep = pd.Index(keep)
    return pd.concat([c[c.index.isin(keep)] for c in bam_qc_chunks(ds)])


def read_filtered10_obs() -> pd.DataFrame:
    return pd.read_csv(FILTERED10_OBS, sep="\t", usecols=["library", "barcode", "qc_score", "total_counts"])


def read_doublets(ds: str) -> pd.DataFrame:
    """The doublet table, with the scores parsed as pandas 3.0 parsed them (the scores have 17 digits, and the
    newer parser can give a value 1 ulp away, and the inferred WT Scrublet threshold then differs by 1 ulp)."""
    df = legacy_csv.read_csv(DOUBLETS / f"{ds}.filtered10.doublets.csv.gz")
    return df.set_index(df.columns[0]).rename_axis(None)


def load_dataset(ds: str, ext: pd.DataFrame, f10: pd.DataFrame, features: bool = False) -> pd.DataFrame:
    """The per-barcode table of one library (the gated barcodes), as load_dataset() of the original made
    it, with full precision."""
    sc = ext[ext["dataset"] == ds].set_index("barcode")          # scored barcodes
    stored = f10[f10["library"] == ds].set_index("barcode")["qc_score"].astype(float)
    dbl = read_doublets(ds)
    assert stored.index.isin(sc.index).all(), ds
    regen_final = sc.index[sc["selected"].astype(bool) & (sc["qc_score"] > 0.9)]
    s_re, s_st = set(regen_final), set(stored.index)
    assert s_re == s_st, ds                  # the original: jaccard_final = 1.0 in all libraries

    df = pd.DataFrame(index=sc.index)
    if features:
        qc = read_bam_qc(ds, sc.index)
        assert sc.index.isin(qc.index).all(), ds
        for c in FEATURES:
            df[c] = qc[c].reindex(sc.index)
    df["total_counts"] = sc["total_counts"]
    df["log10_total_counts"] = np.log10(np.clip(sc["total_counts"].to_numpy(float), 1, None))
    q = sc["qc_score"].astype(float).copy()
    has_st = df.index.isin(stored.index)
    q.loc[stored.index] = stored                         # stored value where it exists (identical to 4e-14)
    df["qc_score"] = q
    df["qc_score_regenerated"] = ~has_st
    df["gmm_label"] = sc["gmm_label"].astype(int)
    df["passed_prefilter"] = sc["selected"].astype(bool)
    df["passed_qc"] = has_st                             # in filtered10 (qc_score > 0.9 after the prefilter)
    d = dbl.reindex(df.index)
    df["scrublet_score"] = d["scrublet_score"]
    df["scrublet_label"] = d["scrublet_label"]
    df["scdblfinder_score"] = d["scDblFinder_score"]
    df["scdblfinder_label"] = d["scDblFinder_label"]
    df["singlet"] = d["singlet"].astype("boolean").fillna(False).astype(bool)
    assert set(dbl.index) == s_st, ds
    df.insert(0, "dataset", ds)
    df.index.name = "barcode"
    return df


def doublet_thresholds(ds: str) -> dict:
    """tool -> inferred threshold: the midpoint between the highest singlet score and the lowest doublet
    score (NaN when the tool called no doublet). The scores are those of the doublet table."""
    dbl = read_doublets(ds)
    out = {}
    for tool, sc_col, lab_col in [("scrublet", "scrublet_score", "scrublet_label"),
                                  ("scdblfinder", "scDblFinder_score", "scDblFinder_label")]:
        s_max = dbl.loc[dbl[lab_col] == "singlet", sc_col].max()
        d_min = dbl.loc[dbl[lab_col] == "doublet", sc_col].min() if (dbl[lab_col] == "doublet").any() else np.nan
        t = dict(max_singlet_score=float(s_max), min_doublet_score=float(d_min),
                 separable=bool(np.isnan(d_min) or d_min > s_max),
                 n_doublets=int((dbl[lab_col] == "doublet").sum()))
        assert t["separable"], (ds, tool)
        out[tool] = (t["max_singlet_score"] + t["min_doublet_score"]) / 2 if t["n_doublets"] else np.nan
    return out


def _as_text(x, fmt: str) -> float:
    return np.nan if pd.isna(x) else legacy_csv.legacy_float(fmt % x)


def as_written(df: pd.DataFrame) -> pd.DataFrame:
    """The table with the values that the original panels read from cell_scores.csv.gz: 6 significant
    digits (qc_score: 10), parsed as pandas 3.0 parsed them."""
    out = df.copy()
    for c in FMT6 + ["qc_score"]:
        if c in out.columns:
            f = FMT_Q if c == "qc_score" else "%.6g"
            out[c] = np.fromiter((_as_text(x, f) for x in out[c].to_numpy()), dtype=float, count=len(out))
    return out


def cell_scores(features_for: tuple = ()) -> pd.DataFrame:
    """The gated barcodes of the three libraries with library and outcome (cell_scores() of
    sm1qc_common), full precision. features_for: the libraries (labels) that get the BAM-QC features."""
    import scrna_qc_sm1qc_common as C
    ext = read_extract()
    f10 = read_filtered10_obs()
    frames = [load_dataset(ds, ext, f10, features=lab in features_for) for lab, ds in C.LIBS]
    df = pd.concat(frames).reset_index()
    lab = {v: k for k, v in C.DS.items()}
    df.insert(0, "library", df["dataset"].map(lab))
    df["outcome"] = C.outcome(df)
    return df


def with_outcome(df: pd.DataFrame) -> pd.DataFrame:
    """outcome() again, on the values of as_written() (the original computed it on the values it read)."""
    import scrna_qc_sm1qc_common as C
    out = df.copy()
    out["outcome"] = C.outcome(out)
    return out
