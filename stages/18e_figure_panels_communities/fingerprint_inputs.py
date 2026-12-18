"""Inputs of the gene-fingerprint and clustering panels (Fig 5A and supp_clustering), from data/.

The float columns of the CSV files are parsed as pandas 3.0 parsed them (legacy_csv), as in the original
build. The figure JSON files of the original build are then reproduced exactly.

  network_wide()   consensus network at 50% (498 window x factor rows x 4,713 target genes)
  labels(), clusters(), cluster_meta()   the REA communities (consensus clustering of the network)
  profiles(name)   scaled expression or accessibility profiles of the 16 genes of the fingerprint extract
  extract_*()      the extract of the clustering rerun (data/communities/fingerprint_extract, made by
                   extract_sm8.py)
"""
from __future__ import annotations

import gzip
import io
import json
import re
from functools import lru_cache

import numpy as np
import pandas as pd

from common import DATA
from legacy_csv import read_csv

RUN = DATA / "consensus" / "front_rea__cons50"
CL_DIR = RUN / "clusters" / "ml_rea_dtc_eunone_lkaverage_cons"
COMM = DATA / "communities"
EXTRACT = COMM / "fingerprint_extract"
PROFILE_FILES = {"E": "rnaexpr_scaled_v2.csv.gz", "A": "chraccs_scaled_v2.csv.gz"}


@lru_cache(maxsize=None)
def network_wide() -> pd.DataFrame:
    """network_wide.csv.gz (time, source_ids, one column per target gene). Do not change the frame."""
    return read_csv(RUN / "network_wide.csv.gz")


@lru_cache(maxsize=None)
def labels() -> pd.DataFrame:
    """labels.csv.gz: target_ids, cluster_ids (ml-NA: unassigned), support."""
    return read_csv(CL_DIR / "labels.csv.gz")


@lru_cache(maxsize=None)
def clusters() -> pd.DataFrame:
    return read_csv(CL_DIR / "clusters.csv")


def cluster_meta() -> dict:
    return json.loads((CL_DIR / "meta.json").read_text())


@lru_cache(maxsize=None)
def profiles(fn: str) -> pd.DataFrame:
    """The rows of rnaexpr_scaled_v2.csv.gz or chraccs_scaled_v2.csv.gz in the extract, indexed by gene
    (as pandas.read_csv(path, index_col=0) gave them). Columns: the 257 times (h) as text."""
    df = read_csv(EXTRACT / f"profiles_{fn.replace('.csv.gz', '')}_rows.csv.gz")
    return df.set_index(df.columns[0])


def extract_genes() -> list[str]:
    """The 4,619 clustered genes, in the order of the matrices of the rerun."""
    return (EXTRACT / "genes.txt").read_text().split()


def extract_list(name: str) -> list[str]:
    return (EXTRACT / name).read_text().split()


def extract_array(name: str) -> np.ndarray:
    """An array of the extract (<name>.npy.gz)."""
    return np.load(io.BytesIO(gzip.decompress((EXTRACT / f"{name}.npy.gz").read_bytes())), allow_pickle=False)


def extract_manifest() -> dict:
    return json.loads((EXTRACT / "manifest.json").read_text())


def gene_names() -> dict[str, str]:
    """Gene names from the gene-community tables (committed and unassigned genes); AP2 factors
    hyphenated as in the figures (AP2XII9 -> AP2XII-9)."""
    m = pd.read_csv(COMM / "members_long.csv.gz", usecols=["gene_id", "gene_name"])
    u = pd.read_csv(COMM / "unassigned_members.csv", usecols=["gene_id", "name"])
    d = {**dict(zip(m.gene_id, m.gene_name)), **dict(zip(u.gene_id, u.name))}
    return {g: re.sub(r"^AP2([IVX]+)(\d+)$", r"AP2\1-\2", str(n)) for g, n in d.items() if isinstance(n, str)}
