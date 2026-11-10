"""Pseudobulk aggregation with random pseudo-replicates.

Vendored from sclab.tools.utils.aggregate_and_filter (sclab 0.4.2, see src/tgrn_paper/NOTICE) for the one setting
that the pooled differential expression uses: bootstrap_sampling=False, use_cells=None. The
dummy columns (make_dummies) are left out because the fit does not read them. The expression
statistics (make_stats) are in expression_stats, without the "rest" columns. They do not depend on
the partition, so the caller computes them once. aggregate also returns the partition of the cells,
so that the caller does not have to patch a private function.

The partition is a stdlib random.shuffle of the cell names of each group, followed by
numpy.array_split. The caller must seed random immediately before the call.
"""
from __future__ import annotations

import random
from dataclasses import dataclass

import numpy as np
import pandas as pd
from anndata import AnnData
from scipy.sparse import csr_matrix


@dataclass
class Pseudobulk:
    """The aggregated matrix and its sample table."""

    obs: pd.DataFrame          # one row per pseudo-replicate: group key, identity key, replica, replica_size
    counts: np.ndarray         # pseudo-replicates x genes
    genes: pd.Index
    partitions: dict           # (group, identity or None) -> list of arrays of cell names, one per replica


def aggregate(adata: AnnData, group_key: str, cell_identity_key: str | None,
              replicas_per_group: int, min_cells_per_group: int) -> Pseudobulk:
    """Sum the counts in adata.X over the pseudo-replicates of each (group, identity) population."""
    grouping_keys = [group_key] + ([cell_identity_key] if cell_identity_key is not None else [])
    for k in grouping_keys:
        if not isinstance(adata.obs[k].dtype, pd.CategoricalDtype):
            raise TypeError(f"obs column {k!r} must be categorical")
    sizes = adata.obs.groupby(grouping_keys, observed=True).size()
    if (sizes < min_cells_per_group).any():
        raise ValueError(f"groups with fewer than {min_cells_per_group} cells: "
                         f"{sizes[sizes < min_cells_per_group].index.to_list()}")

    X = csr_matrix(adata.X)
    row = pd.Series(np.arange(adata.n_obs), index=adata.obs_names)
    data, meta, partitions = {}, {}, {}
    for group, group_idxs in adata.obs.groupby(grouping_keys, observed=True).groups.items():
        if not isinstance(group, tuple):
            group = (group,)
        sample_id = "_".join(group)
        if cell_identity_key is None:
            group_metadata = {group_key: group[0]}
        else:
            group_metadata = {group_key: group[0], cell_identity_key: group[1]}

        names = list(group_idxs)
        random.shuffle(names)
        parts = np.array_split(np.array(names), replicas_per_group)
        partitions[(group[0], group[1] if len(group) > 1 else None)] = parts
        for i, rep_idx in enumerate(parts):
            sums = np.asarray(X[row.loc[rep_idx].to_numpy()].sum(axis=0)).ravel()
            name = f"{sample_id}_rep{i + 1}"
            data[name] = sums
            meta[name] = {**group_metadata, "replica": str(i + 1), "replica_size": len(rep_idx)}

    counts = pd.DataFrame(data).T
    # The sums of integer counts are exact in float32 below 2**24. Then the order of the cells
    # does not change them.
    if not (np.all(counts.to_numpy() == np.round(counts.to_numpy())) and counts.to_numpy().max() < 2 ** 24):
        raise ValueError("pseudobulk sums are not exact integers")
    obs = pd.DataFrame(meta).T
    obs["replica"] = obs["replica"].astype("category")
    obs["replica_size"] = obs["replica_size"].astype(int)
    obs[group_key] = obs[group_key].astype(adata.obs[group_key].dtype)
    if cell_identity_key is not None:
        obs[cell_identity_key] = obs[cell_identity_key].astype(adata.obs[cell_identity_key].dtype)
    return Pseudobulk(obs=obs, counts=counts.to_numpy(), genes=adata.var_names.copy(), partitions=partitions)


def expression_stats(adata: AnnData, group_key: str, cell_identity_key: str | None) -> pd.DataFrame:
    """Expression statistics of each (group, identity) population, as in sclab make_stats.

    Columns pct_expr_<id>, num_expr_<id> and tot_expr_<id> for each population, where <id> is
    "<group>" or "<group>_<identity>": the fraction and the number of cells with a count above 0,
    and the sum of the counts. One row for each gene.
    """
    grouping_keys = [group_key] + ([cell_identity_key] if cell_identity_key is not None else [])
    X = csr_matrix(adata.X)
    stats = {}
    for group, idx in adata.obs.groupby(grouping_keys, observed=True).groups.items():
        if not isinstance(group, tuple):
            group = (group,)
        sample_id = "_".join(group)
        sub = X[adata.obs.index.get_indexer(idx)]
        num = np.array((sub > 0).sum(axis=0)).flatten()
        stats[f"pct_expr_{sample_id}"] = num / len(idx)
        stats[f"num_expr_{sample_id}"] = num
        stats[f"tot_expr_{sample_id}"] = np.array(sub.sum(axis=0)).flatten()
    return pd.DataFrame(stats, index=adata.var_names)
