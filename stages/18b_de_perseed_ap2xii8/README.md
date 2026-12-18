# Per-seed differential expression of AP2XII-8

Stage folder: `stages/18b_de_perseed_ap2xii8/`

The pooled differential expression (DE) runs 20 random pseudo-replicate partitions of the cells (seeds 0 to 19) and pools them with Rubin's rules. The pooled tables keep only the pooled values. The panels of the Supplementary Methods section "Time-course differential expression" also show the values of each seed and the pseudo-replicates.

This stage runs the 20 seeds of one comparison again, AP2XII-8 against RH (wild type), and keeps the values of each seed. Then it pools the seeds and compares the pooled result with the published pooled DE table. The outputs are the source data of these panels.

## Run

```bash
uv run python stages/18b_de_perseed_ap2xii8/run.py
uv run python stages/18b_de_perseed_ap2xii8/verify.py
```

- Time: about 4 minutes. Memory: about 1.2 GB.
- Needs: the core and scrna parts of the data, and R with limma and edgeR (see the [README](../../README.md#run)). No other stage. The stage calls `Rscript`. To use another executable, set `RSCRIPT`, for example `RSCRIPT=/path/to/bin/Rscript`.
- `run.py --seeds 1` runs only seed 0 and skips the pooled comparison. Use it for a quick test only. `verify.py` needs a full run of all 20 seeds.
- Stage 18d checks its cells and window labels against the cells table of this stage. When this stage has not run, stage 18d uses the stored copy in `data/reference/seminar/`.

## Expected

`verify.py` prints `PASS`. The five output files match the stored source data:

- The partitions and the fit diagnostics have the same content as the stored files.
- In the cells table and the per-seed table, text, integers and logFC are identical. Some other floats differ in the last digits (relative difference 3e-13 or less). The check allows 1e-9.
- The pooled result agrees with the published pooled DE table to better than 1e-10.

For the cells table and the per-seed table, `verify.py` prints "content differs from the reference". This is expected. It means only that the files are not identical. The check of the values passes.

## Outputs

The stage writes to `outputs/18b_de_perseed_ap2xii8/`. In these file names, `stage5` is a historical name. It does not refer to stage 05.

| File | Paper item | Contents |
|---|---|---|
| `AP2XII-8.stage5_cells.csv.gz` | "Time-course differential expression" | The 9,815 analyzed cells: batch, time, time error and the four window labels |
| `AP2XII-8.stage5_perseed.csv.gz` | "Time-course differential expression" | One row for each contrast, gene and seed (2,586,558 rows) |
| `AP2XII-8.stage5_partitions.json` | "Time-course differential expression" | The cells of each pseudo-replicate, seeds 0 and 1 |
| `AP2XII-8.stage5_fitdiag.json` | "Time-course differential expression" | Pseudo-replicate sizes (seed 0) and the fit diagnostics of each seed |
| `AP2XII-8.stage5_rerun_check.json` | "Time-course differential expression" | The largest absolute differences between the pooled result and the published table |

## Inputs

Paths are in `data/`.

| Path | Contents |
|---|---|
| `scrna/tgrn_scrna.h5ad` | The scRNA-seq counts of the 22 libraries (scrna part). The stage reads the counts of the cells and genes of RH (`RH_221220.WT`) and of the AP2XII-8 knockdown (`AP2XII-8_RH.KD.2h`). These are the counts of the filtered objects of the two libraries |
| `scrna/annotations/<sample>.filtered10.annotations.nodupsPureCCA.csv.gz` | Time and time error of each cell, for the two samples |
| `de/pooled20/AP2XII-8_RH.KD.2h.filtered10.annotations.nodupsPureCCA.de_pooled_time.csv.gz` | The published pooled DE table |

Only `verify.py` reads the stored source data `reference/seminar/AP2XII-8.stage5_*`.

## Method

See the Supplementary Methods section "Time-course differential expression".

1. Load the counts of each sample. Keep the cells with a time error below 0.25 h.
2. Join RH (WT) and AP2XII-8 (KD). Give each cell the labels of four interleaved sets of six 1 h windows. The sets start 15 min apart, so there are 24 windows over the 6 h cycle.
3. For each seed 0 to 19, and for each grouping (all cells, then each set of windows):
   1. Seed the random generators. Split the cells of each group (condition and window) at random into 5 pseudo-replicates, and add the counts of each pseudo-replicate.
   2. Fit limma-voom in R: `filterByExpr`, TMM normalization, `voom` and `lmFit` with the design `~ 0 + group + replica`. For each window, compute the contrast KD - WT with `eBayes` and `topTable`. Keep logFC, t, the residual and prior degrees of freedom, P.Value, adj.P.Val and AveExpr.
4. Pool the 20 seeds with Rubin's rules, for the genes tested in all 20 seeds. Compare the pooled window contrasts with the published table.

## Notes for readers

- The stage covers one comparison only: AP2XII-8 against RH.
- The P values rank genes. They are not calibrated P values, because the pseudo-replicates are partitions of the cells of one library.
