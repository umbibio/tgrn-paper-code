"""Settings and data steps of the pooled pseudobulk differential expression.

Vendored from tgrn_de.run_pooled_de (see src/tgrn_paper/NOTICE): the constants, the loading of one sample, the
WT + KD concatenation with the time-window labels, and the seeding. The command line, the
validation mode, the table writers and the provenance sidecars are left out.

The pseudo-replicates are partitions of the cells of one sample. Thus p and p_adj of the pooled
tables are a ranking or stability score, not a calibrated condition-level p-value.
"""
from __future__ import annotations

import random
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd

from ._intervals import make_interval_labels
from .pseudobulk_fit import EBAYES_DF_COLUMNS

REFERENCE_SAMPLE = "RH_221220.WT"
CONDITION_GROUP = "KD"
REFERENCE_GROUP = "WT"
GROUP_KEY = "batch"
LAYER = "counts"
TIME_COLUMN = "time"
TIME_ERROR_MAX = 0.25
RESCALE_FACTOR = 60
BULK_KEY = "bulk"
#: Contrast key of the unstratified contrast.
BULK_CONTRAST = f"{CONDITION_GROUP}_vs_{REFERENCE_GROUP}"

REPLICAS_PER_GROUP = 5
MIN_CELLS_PER_GROUP = 1

INTERVAL_LABELS_PARAMS = dict(
    trange=(0, 360),
    window_width=60,
    n_frames=4,
    periodic=True,
    word_separator="_",
    units="m",
    label_format="{:03.0f}",
)

#: Rubin notation -> the column names of the delivered tables.
VARIANCE_COLUMN_RENAME = {
    "W": "V_within",
    "B": "V_between",
    "T": "V_total",
    "B_over_T": "V_between_frac",
    "r": "V_riv",
    "B_zero_guard": "V_between_zero_guard",
}

#: Columns that the Rubin pooling reads, one row per (gene, seed).
LONG_COLUMNS = ["contrast", "gene_ids", "seed", "logFC", "t", *EBAYES_DF_COLUMNS[:2]]


def seed_all(seed: int) -> None:
    """Seed random (it sets the partition) and numpy.random."""
    random.seed(seed)
    np.random.seed(seed)


def stem(sample: str, version: str) -> str:
    """The file name stem of the annotations of one sample."""
    return f"{sample}.filtered10.annotations.{version}"


def load_dataset(h5ad_path: Path, annotations_path: Path) -> ad.AnnData:
    """The counts layer of one sample with its annotations, filtered on time_error.

    Only the counts layer and the cell and gene names are read from the h5ad file. The original
    read the full file and then kept the same three elements.
    """
    with h5py.File(h5ad_path, "r") as f:
        counts = ad.io.read_elem(f["layers"][LAYER])
        obs_names = ad.io.read_elem(f["obs"]).index
        var_names = ad.io.read_elem(f["var"]).index
    adata = ad.AnnData(counts, obs=pd.DataFrame(index=obs_names), var=pd.DataFrame(index=var_names))
    ann = pd.read_csv(annotations_path, index_col=0)
    adata.obs = adata.obs.join(ann)
    # A cell with no annotation row has a NaN time_error. The comparison below then removes it.
    keep = adata.obs["time_error"] < TIME_ERROR_MAX
    return adata[keep].copy()


def build_combined(reference: ad.AnnData, kd: ad.AnnData) -> ad.AnnData:
    """Concatenate WT and KD and add the four interleaved time-window labels."""
    combined = ad.concat(
        {REFERENCE_GROUP: reference, CONDITION_GROUP: kd},
        join="outer",
        label=GROUP_KEY,
        index_unique="_",
    )
    labels = make_interval_labels(
        combined.obs[TIME_COLUMN] * RESCALE_FACTOR, **INTERVAL_LABELS_PARAMS
    ).astype("category")
    if labels.isna().any(axis=None):
        raise RuntimeError("interval labelling left NaNs; check the time range")
    labels = labels.drop("segment", axis=1)
    # Join on the index: make_interval_labels returns the rows in time order, not obs order.
    combined.obs = combined.obs.join(labels)
    return combined


def identity_keys(combined: ad.AnnData) -> list[str | None]:
    """None (the bulk contrast) first, then the four interval columns."""
    return [None, *combined.obs.filter(regex="^interval").columns.tolist()]
