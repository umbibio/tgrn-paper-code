"""Table of the filter-flow panel of figure supp_scrna_qc: the barcodes that remain after each step.

Origin: supp/scripts/build_qc_filter_overview.py of the figure scripts of the paper (see
src/tgrn_paper/NOTICE). Changes:
- The stage counts come from the tables of stage 17c (stage_counts() here), in place of
  supp/scrna-qc-filtering/stage_counts.csv.
- build_table() returns the table and writes no file. draw() (the item figure of the original) is
  not here: the page layout drew the panel again (scrna_qc_rerenders.s4_funnel).
STEPS, EXPECTED and the calculation are unchanged.
"""
from __future__ import annotations

import pandas as pd

import scrna_qc_sm1qc_common as C
from common import ROOT

OUT17C = ROOT / "outputs" / "17c_tables_scrna"

# step key, title, rule text, stage in stage_counts.csv giving the barcodes remaining after the step (None = no change)
STEPS = [
    ("raw", "Raw barcodes", "All barcodes of\nthe raw count\nmatrix", "raw_barcodes"),
    ("gate", "Read gate", "$r_i > n_{\\min}$ and\n$\\bar{m}_i < 1$\n($n_{\\min}$ = 50–3,000)", "read_gate"),
    ("score", "Quality score", "Kernel density of\n$(\\bar{c}_i,\\, s_i,\\, \\bar{b}_i/10)$,\n$q_i \\in [0, 1]$", None),
    ("gmm", "Mixture model", "Two components on\n$(\\log_{10} N_i,\\, q_i)$;\ncell component,\n$N_i > N_{\\min} = 100$",
     "gmm_prefilter"),
    ("final", "Final cut", "$q_i > 0.9$", "qc_gt_0p9"),
    ("doublet", "Doublet\nconsensus", "Singlet in both\nScrublet and\nscDblFinder", None),
    ("singlets", "Singlets", "Input of the\ncell-cycle\nmapping (SM2)", "singlets"),
]
EXPECTED = {  # FR-002
    "WT": [2275380, 20272, 16120, 8609, 6985],
    "AP2IX-5": [1599894, 32788, 18923, 11225, 9645],
    "AP2X-7": [850098, 73704, 50670, 18221, 15740],
}
# stage key -> (table of stage 17c, column)
STAGE_17C = {"raw_barcodes": ("scrna_qc_summary.tsv", "Raw barcodes"),
             "read_gate": ("scrna_filter_parameters.tsv", "Barcodes in density fit"),
             "gmm_prefilter": ("scrna_filter_parameters.tsv", "Candidate cells"),
             "qc_gt_0p9": ("scrna_filter_parameters.tsv", "Cells q > 0.9"),
             "singlets": ("scrna_filter_parameters.tsv", "Singlets")}


def stage_counts() -> pd.DataFrame:
    """dataset, stage, n_cells of the three libraries, from the tables of stage 17c."""
    tabs = {}
    rows = []
    for st, (fn, col) in STAGE_17C.items():
        if fn not in tabs:
            tabs[fn] = pd.read_csv(OUT17C / fn, sep="\t", comment="#").set_index("Library")
        for _, ds in C.LIBS:
            rows.append(dict(dataset=ds, stage=st, n_cells=int(tabs[fn].loc[ds, col])))
    return pd.DataFrame(rows)


def build_table(st: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for lib, ds in C.LIBS:
        s = st[st["dataset"] == ds].set_index("stage")["n_cells"]
        prev = None
        for order, (key, title, _, stage) in enumerate(STEPS):
            n = int(s[stage]) if stage else None
            if key == "score":
                n = int(s["read_gate"])
            if key == "doublet":
                n = None
            rows.append(dict(library=lib, dataset=ds, step_order=order, step=key, step_label=title,
                             stage_counts_key=stage or "", n_remaining=n,
                             n_removed=(prev - n) if (prev is not None and n is not None) else None,
                             pct_of_previous=(100 * n / prev) if (prev and n is not None) else None))
            if n is not None:
                prev = n
        got = [int(s[k]) for k in ("raw_barcodes", "read_gate", "gmm_prefilter", "qc_gt_0p9", "singlets")]
        assert got == EXPECTED[lib], (lib, got)
    df = pd.DataFrame(rows)
    df["n_remaining"] = df["n_remaining"].astype("Int64")
    df["n_removed"] = df["n_removed"].astype("Int64")
    return df
