"""limma-voom fit of a pseudobulk matrix that also returns the eBayes degrees of freedom.

Vendored from tgrn_de.pseudobulk_fit (see src/tgrn_paper/NOTICE). The R code is in pseudobulk_fit.R. The original
sent the data to R through rpy2 and anndata2ri. Here, Rscript reads and writes binary files, so the
numbers go both ways without rounding. Rubin's-rules pooling needs, for each gene and seed, the
complete-data degrees of freedom df_residual + df_prior. pseudobulk_limma returns only topTable, so
the fitter also returns the three df columns of the contrast fit.

Set the environment variable RSCRIPT to choose the Rscript executable (default: Rscript on PATH).
"""
from __future__ import annotations

import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from .aggregate import Pseudobulk

__all__ = ["fit_and_contrast", "EBAYES_DF_COLUMNS", "TT_COLUMNS"]

#: The three columns this module adds to every topTable.
EBAYES_DF_COLUMNS = ("df_residual_fit", "df_prior_fit", "df_total_fit")
TT_COLUMNS = ["logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B", *EBAYES_DF_COLUMNS]
R_SCRIPT = Path(__file__).with_suffix(".R")


def fit_and_contrast(pb: Pseudobulk, group_key: str, condition_group: str, reference_group: str,
                     cell_identity_key: str | None) -> tuple[dict[str, pd.DataFrame], dict]:
    """One limma fit over pb, then one contrast for each cell identity.

    Returns (tt_dict, diagnostics). The keys of tt_dict are the contrast keys of pseudobulk_limma:
    "KD_vs_WT" without an identity key, "<key>:<identity>|KD_vs_WT" with one.
    """
    cids = [""] if cell_identity_key is None else [str(c) for c in pb.obs[cell_identity_key].unique()]
    group = pb.obs[group_key]
    used = set(group.astype(str))
    with tempfile.TemporaryDirectory(prefix="pseudobulk_fit_") as tmp:
        d = Path(tmp)
        (d / "genes.txt").write_text("".join(f"{g}\n" for g in pb.genes))
        pd.DataFrame({
            "sample": pb.obs.index.astype(str),
            "group": group.astype(str).to_numpy(),
            "identity": (pb.obs[cell_identity_key].astype(str).to_numpy() if cell_identity_key else ""),
            "replica": pb.obs["replica"].astype(str).to_numpy(),
        }).to_csv(d / "obs.tsv", sep="\t", index=False)
        spec = {"identity": cell_identity_key or "None", "condition": condition_group,
                "reference": reference_group,
                "group_levels": ",".join(c for c in group.cat.categories if c in used)}
        (d / "spec.tsv").write_text("".join(f"{k}\t{v}\n" for k, v in spec.items()))
        (d / "cids.txt").write_text("".join(f"{c}\n" for c in cids))
        # genes x samples, column-major = samples x genes, row-major
        np.ascontiguousarray(pb.counts, dtype="<f8").tofile(d / "counts.bin")

        env = {**os.environ, "TZ": os.environ.get("TZ", "UTC")}
        r = subprocess.run([os.environ.get("RSCRIPT", "Rscript"), str(R_SCRIPT), str(d)],
                           capture_output=True, text=True, env=env)
        if r.returncode != 0:
            raise RuntimeError(f"Rscript failed ({cell_identity_key}):\n{r.stderr}")

        diag = dict(line.split("\t") for line in (d / "diag.tsv").read_text().splitlines())
        df_res = [float(v) for v in diag["df_residual"].split(",")]
        diagnostics = {"df_residual": df_res[0] if len(df_res) == 1 else df_res,
                       "genes_kept": int(diag["genes_kept"]), "n_obs": int(diag["n_obs"]),
                       "design_rank": int(diag["design_rank"])}

        tt_dict: dict[str, pd.DataFrame] = {}
        for i, cid in enumerate(cids):
            genes = (d / f"tt_{i}.genes").read_text().splitlines()
            values = np.fromfile(d / f"tt_{i}.bin", dtype="<f8").reshape(len(TT_COLUMNS), len(genes)).T
            tt = pd.DataFrame(values, index=pd.Index(genes, name="gene_ids"), columns=TT_COLUMNS)
            key = f"{condition_group}_vs_{reference_group}"
            if cid:
                key = f"{cell_identity_key}:{cid}|{key}"
            tt_dict[key] = tt
    return tt_dict, diagnostics
