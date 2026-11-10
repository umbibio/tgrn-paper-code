# Stage 18b: per-seed differential expression of AP2XII-8 (SM5)

The pooled differential expression (DE) runs 20 seeds and pools them with Rubin's rules. The delivered tables keep only the pooled values. The SM5 panels also show the values of each seed and the pseudo-replicates. This stage runs the 20 seeds of one comparison again, AP2XII-8 against RH, and keeps these values. Then it pools the seeds and compares the pooled result with the delivered table.

## Requirements

R with the packages limma and edgeR. The original run used R 4.3.3, limma 3.58.1 and edgeR 4.0.16. The stage calls `Rscript` on the `PATH`. To use a different executable, set `RSCRIPT`, for example `RSCRIPT=/path/to/R-4.3.3/bin/Rscript`.

## Inputs

| Path | Contents |
|---|---|
| `data/scrna/h5ad/RH_221220.WT.filtered10.h5ad` | Filtered scRNA-seq object of RH (wild type). The stage reads only the `counts` layer |
| `data/scrna/h5ad/AP2XII-8_RH.KD.2h.filtered10.h5ad` | Filtered scRNA-seq object of the AP2XII-8 knockdown |
| `data/scrna/annotations/<sample>.filtered10.annotations.nodupsPureCCA.csv.gz` | Cell time and time error of each sample |
| `data/de/pooled20/AP2XII-8_RH.KD.2h.filtered10.annotations.nodupsPureCCA.de_pooled_time.csv.gz` | The delivered pooled DE table |

Only `verify.py` reads the references `data/reference/seminar/AP2XII-8.stage5_*`. These are the stored caches of the original run.

## Method

1. Load the counts of each sample. Keep the cells with a time error below 0.25.
2. Join RH (WT) and AP2XII-8 (KD). Give each cell the labels of four interleaved sets of six 1 h windows. The sets start 15 min apart, so there are 24 windows over the 6 h cycle.
3. For each seed 0 to 19, and for each grouping (all cells, then each set of windows):
   1. Seed the random generators. Split the cells of each group (condition, window) at random into 5 pseudo-replicates, and add the counts of each pseudo-replicate.
   2. In R: `filterByExpr`, TMM normalization, `voom`, `lmFit` with the design `~ 0 + group + replica`. Then for each window, the contrast KD - WT, `eBayes` and `topTable`. Keep logFC, t, the residual and prior degrees of freedom, P.Value, adj.P.Val and AveExpr.
4. Pool the 20 seeds with Rubin's rules (genes tested in all 20 seeds). Compare the pooled window contrasts with the delivered table.

## Outputs

The stage writes to `outputs/18b_de_perseed_ap2xii8/`. The file names are the names of the original caches.

| File | Contents |
|---|---|
| `AP2XII-8.stage5_cells.csv.gz` | The 9,815 analysed cells: batch, time, time error and the four window labels |
| `AP2XII-8.stage5_perseed.csv.gz` | One row for each contrast, gene and seed (2,586,558 rows) |
| `AP2XII-8.stage5_partitions.json` | The cells of each pseudo-replicate, seeds 0 and 1 |
| `AP2XII-8.stage5_fitdiag.json` | Pseudo-replicate sizes (seed 0) and the fit diagnostics of each seed |
| `AP2XII-8.stage5_rerun_check.json` | Largest absolute differences between the pooled result and the delivered table |

## Run

```bash
uv run python stages/18b_de_perseed_ap2xii8/run.py
uv run python stages/18b_de_perseed_ap2xii8/verify.py
```

The stage takes about 4 minutes and uses about 1.2 GB of memory. For a quick check, `--seeds 1` runs only seed 0 and skips the pooled comparison.

## Verification

`verify.py` compares each output with its reference. Strings and integers must be identical. Floats must agree to a relative difference of 1e-9.

At present:

- The per-seed table, the partitions and the fit diagnostics are identical to the references.
- In the cells table, some times differ in the last digits (relative difference 2e-13 or less). The cause is pandas 3.1: it reads the numbers of the annotation file exactly. pandas 3.0, which made the reference, rounded some of them. The window labels are identical.
- The pooled result agrees with the delivered table to 3e-14 (logFC) and 1e-11 (degrees of freedom). In `AP2XII-8.stage5_rerun_check.json`, these largest differences are at rounding level, and they change slightly with the pandas version that reads the delivered table. Thus `verify.py` requires that they are below 1e-10 and agree with the reference to 1e-15 (absolute). It does not compare `elapsed_s`.

The pooling gives identical numbers with pandas 3.0 and pandas 3.1 when the inputs are identical.

With R 4.4.3, limma 3.62.2 and edgeR 4.4.2, the kept genes, the partitions and logFC are identical. t and the prior degrees of freedom differ by 4e-15 or less, and P.Value by 3e-13 or less (relative). The rerun check does not change, and `verify.py` passes.

## Limits

- The original sent the data to R through rpy2. The current rpy2 (3.6) does not load with R 4.3.3 or R 4.4.3. Thus the stage now exchanges binary files with `Rscript`. The numbers do not change.
- The stage reads the stored nodupsPureCCA annotations. The seminar also made a variant from re-run annotations (`stage5nb`). No panel reads it, so it is not here.
