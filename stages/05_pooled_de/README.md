# Pooled differential expression of the 21 knockdowns

Stage folder: `stages/05_pooled_de/`

This stage recomputes the pooled differential expression (DE) tables of the paper. There are 21 knockdowns (KD). For each knockdown, the stage compares the KD with RH (wild type, WT) in 24 time windows and in bulk. It runs the 20 seeds again, pools them, and compares the 42 tables with the published tables. The published tables are also in `data/de/pooled20/`, so you can use them without running this stage.

## Run

```bash
uv run python stages/05_pooled_de/run.py
uv run python stages/05_pooled_de/verify.py
```

- Time: `run.py` about 70 minutes for all 21 knockdowns (3 to 4 minutes for one). `verify.py` about 40 seconds.
- Memory: the Python process uses up to 1.2 GB. Each `Rscript` call adds about 0.6 GB.
- Needs: the core and scrna parts of the data, and R with limma and edgeR (see the [README](../../README.md#run)). No other stage. The stage calls `Rscript`. To use another executable, set `RSCRIPT`.
- The other stages do not need this stage. The data hold the published tables and run records. When this stage has run, the check of stage 17a also compares its run records with the records in the data.

Options of both scripts:

- `--factor NAME` runs or checks one knockdown, for example `--factor AP2X-7`. Repeat it for more knockdowns.
- `--quick` runs or checks only AP2X-7.
- `run.py --skip-existing` skips the knockdowns whose outputs are complete. Use it to continue a run that stopped.

## Expected

`verify.py` prints `PASS`. Each of the 42 tables matches the published table:

- The same columns and rows, in the same order.
- The same text and integers.
- Floats within a relative difference of 1e-9, or a difference of near-zero rounding only.
- The same set of DE genes (344,384 DE genes in all 42 tables).

The script lists the result of each table in `outputs/05_pooled_de/verify_summary.tsv`.

The DE gene rule of the paper is `p_adj` < 0.05, absolute `Qbar` above 1 and a detection fraction above 0.05. The [data guide](../../docs/DATA.md#columns-of-the-pooled-de-tables) explains the columns.

## Outputs

The stage writes to `outputs/05_pooled_de/`. `<stem>` is `<sample>.filtered10.annotations.nodupsPureCCA`, for example `AP2XII-8_RH.KD.2h.filtered10.annotations.nodupsPureCCA`.

| File | Paper item | Contents |
|---|---|---|
| `<stem>.de_pooled_time.csv.gz` | Pooled DE tables (see the table `pooled_de_files`) | The 24 window contrasts of one knockdown |
| `<stem>.de_pooled_bulk.csv.gz` | Pooled DE tables (see the table `pooled_de_files`) | The bulk contrast of one knockdown |
| `<stem>.run.json` | Source of the table `pooled_de_files` | Cell counts, the fit diagnostics of each seed, the pooling checks and the run time |
| `verify_summary.tsv` | None | Written by `verify.py`: the result of each table and its DE gene counts |

## Inputs

Paths are in `data/`.

| Path | Contents |
|---|---|
| `scrna/tgrn_scrna.h5ad` | The scRNA-seq counts of the 22 libraries (scrna part). For RH and for each knockdown, the stage reads the counts of the cells and genes of the library. These are the counts of the filtered object of the library |
| `scrna/annotations/<sample>.filtered10.annotations.nodupsPureCCA.csv.gz` | Time and time error of each cell |

Only `verify.py` reads the published tables `de/pooled20/<stem>.de_pooled_{time,bulk}.csv.gz`.

## Method

See the Supplementary Methods section "Time-course differential expression". For each knockdown:

1. Load the counts of RH and of the knockdown. Keep the cells with a time error below 0.25 h. Join the two samples. Give each cell the labels of four interleaved sets of six 1 h windows.
2. Do the next steps for each seed 0 to 19, and for each grouping (all cells, then each set of windows). Split the cells of each group (condition and window) at random into 5 pseudo-replicates and add their counts. Fit limma-voom in R (`filterByExpr`, TMM, `voom`, `lmFit` with `~ 0 + group + replica`). For each window, compute the contrast KD - WT with `eBayes`.
3. Pool the 20 seeds with Rubin's rules and the Barnard-Rubin degrees of freedom. Keep the genes tested in all 20 seeds. Adjust the P values with Benjamini-Hochberg in each contrast.
4. Add the expression statistics of the two arms: the fraction, the number and the counts of the cells that express the gene, and the mean count in these cells. They do not depend on the seed.
5. Write the time table and the bulk table.

## Notes for readers

The P values rank the genes. They are not calibrated P values, because the pseudo-replicates are partitions of the cells of one sample. The preamble of each table states this.
