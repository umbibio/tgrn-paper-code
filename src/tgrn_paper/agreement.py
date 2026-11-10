"""Adjusted mutual information (AMI) between two gene partitions.

Vendored from tgrn.agreement (tgrn 1.2.0, see src/tgrn_paper/NOTICE): the information-theoretic core and the
committed-gene comparison of compare(). The ARI, the profile-level comparison and the file layout
are left out.

AMI uses the arithmetic-mean normaliser: (MI - E[MI]) / (mean(H(U), H(V)) - E[MI]), with E[MI]
under the permutation model (Vinh, Epps and Bailey 2010).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.special import gammaln

#: Labels of genes that are not in a cluster: "<level>-NA" (unassigned) and "flat".
NA_SUFFIX = "-NA"
FLAT = "flat"


def committed_mask(labels: pd.Series) -> pd.Series:
    """True where the gene is in a real cluster: not unassigned, not flat."""
    s = labels.astype(str)
    return ~(s.str.endswith(NA_SUFFIX) | (s == FLAT))


def _contingency(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Counts of items that share a class in each labelling."""
    return pd.crosstab(pd.Series(a), pd.Series(b)).to_numpy()


def entropy(counts: np.ndarray) -> float:
    """Shannon entropy of a partition, in nats, from its class sizes."""
    n = float(counts.sum())
    if n <= 0:
        return 0.0
    p = counts[counts > 0] / n
    return float(-(p * np.log(p)).sum())


def mutual_information(ct: np.ndarray) -> float:
    """Mutual information of a contingency table, in nats."""
    n = float(ct.sum())
    if n <= 0:
        return 0.0
    ai, bj = ct.sum(1, keepdims=True), ct.sum(0, keepdims=True)
    nz = ct > 0
    outer = (ai @ bj)[nz].astype(float)
    cells = ct[nz].astype(float)
    return float(((cells / n) * (np.log(cells) + np.log(n) - np.log(outer))).sum())


def expected_mutual_information(ct: np.ndarray) -> float:
    """E[MI] under the permutation model, for fixed marginals."""
    n = int(ct.sum())
    if n < 2:
        return 0.0
    ai = ct.sum(1).astype(np.int64)
    bj = ct.sum(0).astype(np.int64)
    log_n = np.log(float(n))
    gl = gammaln(np.arange(n + 1) + 1.0)          # gl[x] == log(x!)
    total = 0.0
    for a in ai:
        if a <= 0:
            continue
        for b in bj:
            if b <= 0:
                continue
            lo = max(1, int(a) + int(b) - n)      # nij == 0 contributes 0
            hi = min(int(a), int(b))
            if lo > hi:
                continue
            k = np.arange(lo, hi + 1, dtype=np.int64)
            term = (k / n) * (np.log(k) + log_n - np.log(float(a) * float(b)))
            log_w = (gl[a] + gl[b] + gl[n - a] + gl[n - b]
                     - gl[n] - gl[k] - gl[a - k] - gl[b - k] - gl[n - a - b + k])
            total += float((term * np.exp(log_w)).sum())
    return total


def adjusted_mutual_information(a, b) -> float:
    """AMI of two labellings of the same items. Two trivial partitions give 1.0."""
    a, b = np.asarray(a), np.asarray(b)
    if a.size != b.size:
        raise ValueError(f"labellings differ in length: {a.size} vs {b.size}")
    if a.size < 2:
        return 1.0
    ct = _contingency(a, b)
    mi = mutual_information(ct)
    hu, hv = entropy(ct.sum(1)), entropy(ct.sum(0))
    emi = expected_mutual_information(ct)
    denom = (hu + hv) / 2.0 - emi
    if abs(denom) < 1e-12:
        return 1.0
    return float((mi - emi) / denom)


def compare_committed(left: pd.Series, right: pd.Series) -> dict:
    """AMI on the genes that both partitions commit to a cluster.

    left and right map gene -> cluster ID. Returns n_common_committed and ami_committed (None when
    fewer than two genes are committed in both).
    """
    common = pd.Index(sorted(left.index.intersection(right.index)))
    lc, rc = left.reindex(common), right.reindex(common)
    both = committed_mask(lc) & committed_mask(rc)
    out = {"n_common_committed": int(both.sum()), "ami_committed": None}
    if out["n_common_committed"] >= 2:
        out["ami_committed"] = adjusted_mutual_information(lc[both].to_numpy(), rc[both].to_numpy())
    return out
