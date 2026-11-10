"""Rubin's-rules pooling of per-seed differential-expression results.

Vendored from tgrn_de.rubin_pool_de (see src/tgrn_paper/NOTICE). The numerics are unchanged. Removed: the
self-test, the demo, the CLI and the CSV writer.

For each gene, over the m_g seeds in which the gene was tested:

    Q_i = logFC_i, SE_i = logFC_i / t_i, df_com = df_residual + df_prior
    Qbar = mean(Q_i), W = mean(SE_i^2), B = var(Q_i) (denominator m_g - 1)
    T = W + (1 + 1/m_g) B, t_pooled = Qbar / sqrt(T), r = (1 + 1/m_g) B / W
    df_old = (m_g - 1)(1 + 1/r)^2, df_obs = df_com (df_com + 1) / (df_com + 3) / (1 + r)
    df_BR = df_old df_obs / (df_old + df_obs), with df_BR = df_com when B = 0 and
    df_BR = df_old when df_com is infinite
    p = 2 t.sf(|t_pooled|, df_BR), then one Benjamini-Hochberg adjustment for each contrast cell

References: Rubin (1987). Barnard and Rubin (1999), Biometrika 86(4):948-955.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

__all__ = ["bh_adjust", "pool_one_cell", "pool_all"]

#: Short form of the interpretation guard, for a column value.
P_ADJ_NOTE = "ranking_stability_score__NOT_a_calibrated_condition_level_p"

#: The canonical input column names.
CANONICAL_COLUMNS = (
    "gene_ids",
    "seed",
    "logFC",
    "t",
    "df_residual_fit",
    "df_prior_fit",
)


def bh_adjust(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg, identical convention to R's ``p.adjust(method='BH')``.

    Parameters
    ----------
    p
        Raw p-values.  **Must not contain NaN**: ``argsort`` sorts NaN last and
        ``np.minimum.accumulate`` from the right then carries it over the whole
        vector, so a single NaN turns *every* adjusted p-value into NaN.  This is
        not checked, to keep the numerics identical to the original.

    Returns
    -------
    numpy.ndarray
        Adjusted p-values in the input order, clipped at 1.
    """
    p = np.asarray(p, dtype=float)
    n = p.size
    order = np.argsort(p, kind="mergesort")
    ranked = p[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n, dtype=float)
    out[order] = np.minimum(ranked, 1.0)
    return out


def _require(long: pd.DataFrame, required: tuple[str, ...]) -> pd.DataFrame:
    """Check that the input frame has the required columns."""
    missing = [c for c in required if c not in long.columns]
    if missing:
        raise ValueError(f"input frame is missing required column(s) {missing}, "
                         f"present columns are {list(long.columns)}")
    return long


# --------------------------------------------------------------------------- #
# the pooling itself
# --------------------------------------------------------------------------- #
def pool_one_cell(
    long: pd.DataFrame,
    m_min: int,
    m_expected: int | None = None,
) -> tuple[pd.DataFrame, dict]:
    """Rubin-pool **one** contrast cell.

    Parameters
    ----------
    long
        One row per (gene, run), with the columns of :data:`CANONICAL_COLUMNS`
        (see "Input contract" in the module docstring).  All rows are assumed to
        belong to a single contrast cell. Use :func:`pool_all` for many cells.
    m_min
        Genes tested in fewer than ``m_min`` runs are dropped.  Set it to the
        number of runs for the intersection variant.  The gene's own ``m_g`` is
        used everywhere ``m`` appears in the formulas, so ``m_min < m`` is a
        supported, not an approximate, mode.
    m_expected
        The number of runs that *should* have contributed to every gene, i.e.
        how many imputations were performed.  Only used to set the
        ``m_lt_expected`` flag column and to record the value in the audit dict.
        ``None`` infers it as ``long['seed'].nunique()``, which is right whenever
        the frame really does contain every run. Pass it explicitly if a whole
        run can be absent from the frame.

    Returns
    -------
    (pandas.DataFrame, dict)
        The per-gene pooled table (``gene_ids`` as a column, one row per
        surviving gene, genes in sorted order) and the per-cell ``audit`` dict.

    Output columns
    --------------
    ``gene_ids``, ``m_g``, ``Qbar``, ``W``, ``B``, ``df_com``, ``df_com_min``,
    ``df_com_max``, ``n_t_zero_dropped``, ``T``, ``t_pooled``, ``r``,
    ``df_old``, ``df_obs``, ``df_BR``, ``B_over_T``, ``p``, ``p_adj``,
    ``B_zero_guard``, ``m_lt_expected``.

    Audit keys
    ----------
    ``n_gene_seed_obs_t_zero``, ``n_genes_before_m_min``,
    ``n_genes_after_m_min``, ``m_min``, ``m_expected``, ``n_B_zero_guarded``,
    ``n_df_com_inf_guarded``, ``n_W_zero``.  Every one of them is a guard
    counter: a non-zero value means a guard fired and the numbers for those
    genes were produced by the guard rather than by the plain formula.
    """
    long = _require(long, CANONICAL_COLUMNS)
    if m_expected is None:
        m_expected = int(long["seed"].nunique())

    d = long.copy()
    d["df_com"] = d["df_residual_fit"] + d["df_prior_fit"]

    # --- t == 0 guard: SE = logFC / t is undefined.  Count, drop, keep the ---
    # --- count in the per-cell audit so it can never be silently absorbed. ---
    zero_t = d["t"] == 0
    n_zero_t = int(zero_t.sum())
    d = d[~zero_t]
    d["SE"] = d["logFC"] / d["t"]

    g = d.groupby("gene_ids", observed=True)
    out = pd.DataFrame({
        "m_g": g["logFC"].size().astype(int),
        "Qbar": g["logFC"].mean(),
        "W": g["SE"].apply(lambda s: float(np.mean(s.to_numpy() ** 2))),
        "B": g["logFC"].var(ddof=1),          # sample variance, denominator m-1
        "df_com": g["df_com"].mean(),
        "df_com_min": g["df_com"].min(),
        "df_com_max": g["df_com"].max(),
        "n_t_zero_dropped": g["logFC"].size() * 0,
    })
    # how many (gene, seed) observations were dropped by the t == 0 guard
    if n_zero_t:
        dropped = long[long["t"] == 0].groupby("gene_ids").size()
        out["n_t_zero_dropped"] = dropped.reindex(out.index).fillna(0).astype(int)

    audit = {"n_gene_seed_obs_t_zero": n_zero_t,
             "n_genes_before_m_min": int(out.shape[0])}
    out = out[out["m_g"] >= m_min].copy()
    audit["n_genes_after_m_min"] = int(out.shape[0])
    audit["m_min"] = int(m_min)
    audit["m_expected"] = int(m_expected)

    m = out["m_g"].to_numpy(dtype=float)
    B = out["B"].to_numpy(dtype=float)
    W = out["W"].to_numpy(dtype=float)
    Qbar = out["Qbar"].to_numpy(dtype=float)
    df_com = out["df_com"].to_numpy(dtype=float)

    # a single run would leave B undefined. m_min >= 2 makes this unreachable,
    # but the guard is explicit rather than implicit.
    B = np.where(np.isfinite(B), B, 0.0)

    T = W + (1.0 + 1.0 / m) * B
    t_pooled = Qbar / np.sqrt(T)

    # B == 0 gives r == 0, hence 1/r == inf and df_old == inf: the arithmetic
    # below is deliberately allowed to overflow to inf/nan and is then replaced
    # wholesale by the B == 0 guard, so the warnings are silenced rather than
    # the formulas being reshaped.
    with np.errstate(divide="ignore", invalid="ignore"):
        r = (1.0 + 1.0 / m) * B / W
        df_old = (m - 1.0) * (1.0 + 1.0 / r) ** 2
        df_obs = df_com * ((df_com + 1.0) / (df_com + 3.0)) * (1.0 / (1.0 + r))
        df_BR = df_old * df_obs / (df_old + df_obs)

    # --- B == 0 (r == 0) guard: df_BR := df_com --------------------------- #
    b_zero = B == 0.0
    df_BR = np.where(b_zero, df_com, df_BR)
    audit["n_B_zero_guarded"] = int(b_zero.sum())

    # --- df_com == inf guard: df_obs := inf, df_BR := df_old -------------- #
    # An empirical-Bayes fit can return an infinite prior df (limma's `eBayes`
    # does, when the moderated variances are shrunk all the way to the prior),
    # and then df_obs = inf * (inf / inf) * ... evaluates to NaN, which
    # propagates into df_BR, into p, and -- through bh_adjust -- into *every*
    # p_adj of the cell.  The Barnard-Rubin limit as df_com -> inf is
    # df_obs -> inf and hence df_BR -> df_old, which is what is substituted.
    # Applied AFTER the B == 0 guard, but the order is immaterial: where both
    # fire, B == 0 already forces r == 0 and df_old == inf, so the two guards
    # agree on df_BR = df_com = df_old = inf.  An infinite df_BR is not itself
    # a defect -- scipy's t.sf(x, inf) is exactly the normal tail -- so p stays
    # finite either way.
    df_com_inf = np.isinf(df_com)
    df_obs = np.where(df_com_inf, np.inf, df_obs)
    df_BR = np.where(df_com_inf, df_old, df_BR)
    audit["n_df_com_inf_guarded"] = int(df_com_inf.sum())
    # W == 0 makes r infinite and T == (1+1/m)B: not guarded, only counted,
    # because a zero within-run variance means the upstream fit itself is
    # degenerate and substituting something would hide that.  WARNING: it also
    # forces df_obs == 0, hence df_BR == 0, hence p == NaN, and bh_adjust
    # propagates that NaN to every p_adj in the cell.  If this counter is
    # non-zero, the whole cell's p_adj is unusable.
    audit["n_W_zero"] = int((W == 0.0).sum())

    p = 2.0 * stats.t.sf(np.abs(t_pooled), df_BR)

    out["T"] = T
    out["t_pooled"] = t_pooled
    out["r"] = r
    out["df_old"] = df_old
    out["df_obs"] = df_obs
    out["df_BR"] = df_BR
    out["B_over_T"] = np.where(T > 0, B / T, np.nan)
    out["p"] = p
    # ONE BH across the genes of THIS cell.  Never per run. pool_all does not
    # re-adjust across cells.
    out["p_adj"] = bh_adjust(p)
    out["B_zero_guard"] = b_zero
    # NOTE: this column is called ``m_lt_20`` in the in-project original
    # (src/pfal/rubin_pool.py), where the 20 came from a module-global SEEDS.
    out["m_lt_expected"] = out["m_g"] < m_expected
    return out.reset_index(), audit


def pool_all(
    long: pd.DataFrame,
    m_min: int,
    m_expected: int | None = None,
    cell_col: str = "contrast",
) -> tuple[pd.DataFrame, dict]:
    """Pool every contrast cell of a long frame independently.

    Each cell is handed to :func:`pool_one_cell` on its own, so **the BH family
    is the genes within one cell**.  The per-cell adjustments are left intact:
    this function does *not* re-adjust across cells.

    Parameters
    ----------
    long
        One row per (gene, run, cell). See :func:`pool_one_cell` plus a
        ``cell_col`` column.
    m_min, m_expected
        As in :func:`pool_one_cell`.  ``m_expected=None`` is inferred **once**
        from the whole frame, not per cell, so a run missing from one cell
        entirely is still flagged.
    cell_col
        Column holding the contrast-cell key.

    Returns
    -------
    (pandas.DataFrame, dict)
        The concatenated pooled table with ``cell_col`` as its first column and
        a ``p_adj_note`` column carrying the interpretation guard, and a dict
        mapping each cell key to that cell's ``audit``.
    """
    long = _require(long, CANONICAL_COLUMNS + (cell_col,))
    if m_expected is None:
        m_expected = int(long["seed"].nunique())

    pieces, audits = [], {}
    for cell, sub in long.groupby(cell_col, observed=True):
        pooled, audit = pool_one_cell(sub, m_min, m_expected=m_expected)
        pooled.insert(0, cell_col, cell)
        pieces.append(pooled)
        audits[cell] = audit
    df = pd.concat(pieces, ignore_index=True)
    df["p_adj_note"] = P_ADJ_NOTE
    return df, audits
