"""Stage 18b: per-seed differential expression of AP2XII-8 against RH (data of the SM5 panels).

Runs the 20 seeds of the pooled pseudobulk analysis (pooled20, nodupsPureCCA annotations) again and
keeps what the delivered tables do not store: the per-seed logFC, t and degrees of freedom, and the
pseudo-replicate partitions of seeds 0 and 1. Then pools the seeds (Rubin, m = 20, intersection) and
compares the pooled result with the delivered table.

Reads data/scrna/ and data/de/pooled20/. The counts come from the combined object
data/scrna/tgrn_scrna.h5ad (optional scrna bundle): the cells and genes of RH and of AP2XII-8, which give
the counts layers of their filtered objects. Writes outputs/18b_de_perseed_ap2xii8/:

  AP2XII-8.stage5_cells.csv.gz        the analysed cells: batch, time, time_error, interval labels
  AP2XII-8.stage5_perseed.csv.gz      one row per (contrast, gene, seed)
  AP2XII-8.stage5_partitions.json     cell -> pseudo-replicate of every group, seeds 0 and 1
  AP2XII-8.stage5_fitdiag.json        replica sizes (seed 0) and fit diagnostics (all seeds)
  AP2XII-8.stage5_rerun_check.json    pooled result against the delivered table

Needs R with limma and edgeR. Set RSCRIPT to choose the Rscript executable.

Run: uv run python stages/18b_de_perseed_ap2xii8/run.py [--seeds N]
--seeds N runs only the first N seeds and skips the pooled comparison (for a quick check).
"""
from __future__ import annotations

import argparse
import json
import resource
import time
from pathlib import Path

import numpy as np
import pandas as pd

from tgrn_paper.de import run_pooled_de as R
from tgrn_paper.de.aggregate import aggregate
from tgrn_paper.de.pseudobulk_fit import fit_and_contrast
from tgrn_paper.de.rubin_pool_de import pool_all

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
OUT = ROOT / "outputs" / "18b_de_perseed_ap2xii8"
SAMPLE, VERSION = "AP2XII-8_RH.KD.2h", "nodupsPureCCA"
PRE = "AP2XII-8.stage5_"
N_SEEDS = 20
RECORD_SEEDS = (0, 1)
EXTRA = ["P.Value", "adj.P.Val", "AveExpr"]


SCRNA_H5AD = DATA / "scrna" / "tgrn_scrna.h5ad"


def annotations(sample: str) -> Path:
    return DATA / "scrna/annotations" / f"{R.stem(sample, VERSION)}.csv.gz"


DELIVERED = DATA / "de/pooled20" / f"{R.stem(SAMPLE, VERSION)}.de_pooled_time.csv.gz"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", type=int, default=N_SEEDS)
    n_seeds = ap.parse_args().seeds
    if not SCRNA_H5AD.is_file():
        raise SystemExit(f"stage 18b needs the scrna bundle: {SCRNA_H5AD.relative_to(ROOT)} is not in data/. "
                         f"Deploy it: python3 scripts/inputs.py deploy scrna")
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    ref = R.load_dataset(SCRNA_H5AD, R.REFERENCE_SAMPLE, annotations(R.REFERENCE_SAMPLE))
    kd = R.load_dataset(SCRNA_H5AD, SAMPLE, annotations(SAMPLE))
    combined = R.build_combined(ref, kd)
    keys = R.identity_keys(combined)
    print("cells WT/KD", ref.n_obs, kd.n_obs, "keys", keys, flush=True)

    obs = combined.obs[["batch", "time", "time_error"] + [c for c in combined.obs.columns if c.startswith("interval")]]
    obs.to_csv(OUT / f"{PRE}cells.csv.gz")

    longs, diag_all, partitions = [], {}, {}
    for seed in range(n_seeds):
        ts = time.time()
        tables = {}
        for key in keys:
            R.seed_all(seed)
            pb = aggregate(combined, R.GROUP_KEY, key, R.REPLICAS_PER_GROUP, R.MIN_CELLS_PER_GROUP)
            if seed in RECORD_SEEDS:
                for (batch, ident), parts in pb.partitions.items():
                    partitions[f"{seed}|{key or 'bulk'}|{batch}|{ident or 'bulk'}"] = [list(map(str, a)) for a in parts]
            if seed == 0:
                cols = [R.GROUP_KEY, "replica", "replica_size"] + ([key] if key else [])
                diag_all.setdefault("replica_sizes_seed0", {})[key or "bulk"] = pb.obs[cols].astype(str).to_dict("records")
            tt, diag = fit_and_contrast(pb, R.GROUP_KEY, R.CONDITION_GROUP, R.REFERENCE_GROUP, key)
            tables.update(tt)
            diag_all.setdefault("fit", {}).setdefault(key or "bulk", {})[str(seed)] = {
                k: diag[k] for k in ("df_residual", "genes_kept", "n_obs", "design_rank")}
        for cell, tt in tables.items():
            longs.append(tt.reset_index().assign(contrast=cell, seed=seed).loc[:, R.LONG_COLUMNS + EXTRA])
        print(f"seed {seed}: {len(tables)} contrasts, {time.time() - ts:.1f}s", flush=True)

    long = pd.concat(longs, ignore_index=True)
    long.to_csv(OUT / f"{PRE}perseed.csv.gz", index=False)
    json.dump(partitions, open(OUT / f"{PRE}partitions.json", "w"))
    json.dump(diag_all, open(OUT / f"{PRE}fitdiag.json", "w"))
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    print(f"per-seed fits done: {time.time() - t0:.1f}s, peak RAM {peak:.0f} MB (Python process)", flush=True)
    if n_seeds != N_SEEDS:
        print(f"only {n_seeds} seeds: the pooled comparison is skipped")
        return

    # Pooled (intersection, m = 20) and comparison with the delivered table
    pooled, _ = pool_all(long.drop(columns=EXTRA), m_min=N_SEEDS, m_expected=N_SEEDS)
    pooled = pooled.rename(columns=R.VARIANCE_COLUMN_RENAME)
    pooled = pooled[pooled.contrast != R.BULK_CONTRAST]
    dl = pd.read_csv(DELIVERED, comment="#")
    m = pooled.merge(dl, on=["contrast", "gene_ids"], suffixes=("", "_dl"), how="outer", indicator=True)
    print("merge:", m["_merge"].value_counts().to_dict())
    b = m[m["_merge"] == "both"]
    rep = {"n_rows_mine": int(len(pooled)), "n_rows_delivered": int(len(dl)), "n_both": int(len(b))}
    for c in ["Qbar", "V_within", "V_between", "t_pooled", "df_BR", "p_adj"]:
        rep[f"max_abs_diff_{c}"] = float(np.nanmax(np.abs(b[c] - b[c + "_dl"])))
    rep["max_abs_diff_p_note"] = "delivered p is rounded (see report); compared via p_adj"
    rep["elapsed_s"] = round(time.time() - t0, 1)
    print(json.dumps(rep, indent=1))
    json.dump(rep, open(OUT / f"{PRE}rerun_check.json", "w"), indent=1)


if __name__ == "__main__":
    main()
