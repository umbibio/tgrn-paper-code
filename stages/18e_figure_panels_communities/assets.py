"""The community tables of the original build of the community figure (fig4/assets/community_*.csv,
Fig 4, Fig 5 before v8), made again from the bundled community data. Only the REA rows (clustering "rea"), which are the rows that the panels use.

The original tables were exported on 2026-09-15 from the gene-communities run front_rea__cons50 with
pandas 3.0, so their numbers are the numbers of the source files as pandas 3.0 read them. The
functions here read the sources with legacy_csv.read_csv for that reason. Each table is then written
as CSV and read again (legacy_csv.roundtrip), as the figure scripts read the exported files. With
these steps the tables are identical to the REA rows of the original tables (checked on 2026-12-17,
see NOTES.md).

  community_timing()                 clusters_annotated.csv: size and profile timing of each community
  community_regulation_timed()       regulation_long.csv.gz: the 108,864 regulator tests (fdr, signed score)
  community_compartment_enrichment() communities_localization.csv: hyperLOPIT compartments with q < 0.05
  community_profiles_long()          profiles_long.csv.gz: mean and SD profile of each community (257 times)
  community_go_leaf_terms()          GO enrichment.csv.gz: the significant leaf GO terms (see its docstring)
"""
from __future__ import annotations

from functools import lru_cache

import numpy as np
import pandas as pd

from common import DATA
from legacy_csv import legacy_float, read_csv, roundtrip

COMM = DATA / "communities"
TIMING_COLS = ["size", "expr_peak_time", "expr_rise_time", "expr_fall_time", "expr_peak_value",
               "expr_trough_value", "expr_amplitude", "expr_fwhm", "expr_coherence", "accs_peak_time",
               "accs_rise_time", "accs_fall_time", "accs_peak_value", "accs_trough_value", "accs_amplitude",
               "accs_fwhm", "accs_coherence"]


@lru_cache(maxsize=None)
def _community_timing() -> pd.DataFrame:
    a = read_csv(COMM / "clusters_annotated.csv")
    a = a[~a["is_unassigned"].astype(bool)].reset_index(drop=True)
    assert len(a) == 108
    t = a[["cluster_id"] + TIMING_COLS].copy()
    t.insert(0, "clustering", "rea")
    for mod in ("expr", "accs"):     # 1..k by peak time, ties by cluster id (the Overview row order)
        o = t.sort_values([f"{mod}_peak_time", "cluster_id"]).index
        rank = pd.Series(np.arange(1, len(t) + 1), index=o)
        t[f"{mod}_peak_rank"] = rank.reindex(t.index).to_numpy()
    return roundtrip(t)


def community_timing() -> pd.DataFrame:
    """fig4/assets/community_timing.csv, REA rows: one row per community, in the order of the source."""
    return _community_timing().copy()


@lru_cache(maxsize=None)
def _community_regulation_timed() -> pd.DataFrame:
    r = read_csv(COMM / "regulation_long.csv.gz",
                 usecols=["cluster_id", "factor", "time_h", "mode", "fdr", "significant"])
    assert len(r) == 108 * 21 * 24 * 2
    sign = np.where(r["mode"] == "activation", 1.0, -1.0)
    r["signed_score"] = sign * np.minimum(-np.log10(np.maximum(r["fdr"].to_numpy(), 1e-50)), 50.0)
    r.insert(0, "clustering", "rea")
    return roundtrip(r[["clustering", "cluster_id", "factor", "time_h", "mode", "fdr", "significant",
                        "signed_score"]])


def community_regulation_timed() -> pd.DataFrame:
    """fig4/assets/community_regulation_timed.csv, REA rows: every regulator test (community x factor x
    window x mode). fdr: BH over all tests of the clustering. signed_score: +-min(-log10 fdr, 50)."""
    return _community_regulation_timed().copy()


@lru_cache(maxsize=None)
def _community_compartment_enrichment() -> pd.DataFrame:
    s = read_csv(COMM / "communities_localization.csv")
    s = s[(s["level"] == "compartment") & (s["q_level"] < 0.05)]
    s = s.rename(columns={"category": "compartment", "subset_size": "cluster_size", "q_level": "q"})
    s = s.sort_values(["cluster_id", "q"], kind="stable")
    s.insert(0, "clustering", "rea")
    return roundtrip(s[["clustering", "cluster_id", "compartment", "k", "cluster_size", "set_size", "fold",
                        "pvalue", "q"]])


def community_compartment_enrichment() -> pd.DataFrame:
    """fig4/assets/community_compartment_enrichment.csv, REA rows: the hyperLOPIT compartments with
    q < 0.05 of each community, by q."""
    return _community_compartment_enrichment().copy()


@lru_cache(maxsize=None)
def _community_profiles_long() -> pd.DataFrame:
    p = read_csv(COMM / "profiles_long.csv.gz")
    p = p[p["cluster_id"] != "rea-NA"]
    p.insert(0, "clustering", "rea")
    return roundtrip(p[["clustering", "cluster_id", "modality", "time_h", "mean", "std"]])


def community_profiles_long() -> pd.DataFrame:
    """fig4/assets/community_profiles_long.csv, REA rows: mean and SD of the z-scored expression and
    accessibility profiles of each community at 257 times (0 to 6 h)."""
    return _community_profiles_long().copy()


@lru_cache(maxsize=None)
def _community_go_leaf_terms() -> pd.DataFrame:
    e = pd.read_csv(DATA / "consensus" / "front_rea__cons50" / "go" / "ml_rea_dtc_eunone_lkaverage_cons"
                    / "enrichment.csv.gz", dtype=str, keep_default_na=False,
                    usecols=["annotation", "CID", "GO", "NAME", "NS", "k", "cluster_size", "term_size", "fold",
                             "PVAL", "q_global", "e", "leaf"])
    e = e[e["leaf"] == "True"].copy()                       # 225 of 233,612 rows: parse these only
    for c in ("k", "cluster_size", "term_size"):
        e[c] = e[c].astype(int)
    for c in ("fold", "PVAL", "q_global"):
        e[c] = [legacy_float(v) for v in e[c]]
    assert len(e) == 225 and (e["e"] == "e").all() and (e["q_global"] < 0.05).all()
    e["cluster_id"] = e["CID"].str.replace(r"^ml", "rea", regex=True)
    e = e.rename(columns={"PVAL": "pvalue"}).sort_values(["cluster_id", "NS", "q_global"], kind="stable")
    e.insert(0, "clustering", "rea")
    return roundtrip(e[["clustering", "cluster_id", "annotation", "GO", "NAME", "NS", "k", "cluster_size",
                        "term_size", "fold", "pvalue", "q_global"]])


def community_go_leaf_terms() -> pd.DataFrame:
    """fig4/assets/community_go_leaf_terms.csv, REA rows: the significant leaf GO terms of each
    community (q_global < 0.05, over-represented, leaf of the significant set), both annotations.
    The original table came from the deliverable go_terms_long.csv. The rows and the k, fold and
    names are the same; pvalue and q_global differ from it by at most 1 unit in the last place."""
    return _community_go_leaf_terms().copy()
