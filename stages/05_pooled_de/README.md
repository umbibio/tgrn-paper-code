# Stage 05: pooled differential expression

This stage makes the pooled differential expression (DE) tables of the paper. There are 21 knockdowns (factors). For each factor, the stage compares the knockdown (KD) with RH (WT) in 24 time windows and in bulk. It runs the 20 seeds again, pools them, and compares the 42 tables with the delivered tables.

## Requirements

R with the packages limma and edgeR. The delivered tables were made with R 4.3.3, limma 3.58.1 and edgeR 4.0.16. The stage calls `Rscript` on the `PATH`. To use a different executable, set `RSCRIPT`.

## Inputs

| Path | Contents |
|---|---|
| `data/scrna/h5ad/<sample>.filtered10.h5ad` | Filtered scRNA-seq object of RH and of each of the 21 knockdowns. The stage reads only the `counts` layer |
| `data/scrna/annotations/<sample>.filtered10.annotations.nodupsPureCCA.csv.gz` | Cell time and time error of each sample |
| `data/INPUTS_MANIFEST.tsv` | The sha256 of the inputs, for the preamble of the tables |

Only `verify.py` reads the references: the 42 delivered tables `data/de/pooled20/<stem>.de_pooled_{time,bulk}.csv.gz`. `<stem>` is `<sample>.filtered10.annotations.nodupsPureCCA`.

## Method

The method is that of stage 18b, for all factors. For each factor:

1. Load the counts of RH and of the knockdown. Keep the cells with a time error below 0.25. Join the two samples and give each cell the labels of four interleaved sets of six 1 h windows.
2. For each seed 0 to 19, and for each grouping (all cells, then each set of windows), split the cells of each group (condition, window) at random into 5 pseudo-replicates and add their counts. Fit limma-voom in R (`filterByExpr`, TMM, `voom`, `lmFit` with `~ 0 + group + replica`). For each window, compute the contrast KD - WT with `eBayes`.
3. Pool the 20 seeds with Rubin's rules and the Barnard-Rubin degrees of freedom. Keep the genes tested in all 20 seeds. When `eBayes` gives an infinite prior df, `df_BR` is `df_old` (the limit). Adjust p with Benjamini-Hochberg in each contrast.
4. Add the expression statistics of the two arms: the fraction, the number and the counts of the cells that express the gene, and the mean count in these cells. These do not depend on the seed.
5. Write the time table and the bulk table, with the columns, the row order and the `#` preamble of the delivered tables.

The p values rank the genes. They are not calibrated p values, because the pseudo-replicates are partitions of the cells of one sample. The preamble of each table states this.

## Outputs

The stage writes to `outputs/05_pooled_de/`.

| File | Contents |
|---|---|
| `<stem>.de_pooled_time.csv.gz` | The 24 window contrasts of one factor |
| `<stem>.de_pooled_bulk.csv.gz` | The bulk contrast of one factor |
| `<stem>.run.json` | Cell counts, the fit diagnostics of each seed, the pooling audits and the run time |
| `verify_summary.tsv` | Written by `verify.py`: the result of each table and its DEG counts |

Only the code line of the preamble is different from the delivered tables.

## Run

```bash
uv run python stages/05_pooled_de/run.py
uv run python stages/05_pooled_de/verify.py
```

All 21 factors take about 70 minutes. One factor takes 3 to 4 minutes. The factors run one after the other. The Python process uses up to 1.2 GB of memory, and each Rscript call adds about 0.6 GB.

Options of both scripts:

- `--factor NAME` runs or verifies one factor, for example `--factor AP2X-7`. Repeat it for more factors.
- `--quick` runs or verifies only AP2X-7. Its bulk contrast has an infinite prior df, so the quick check also covers this case.
- `run.py --skip-existing` skips the factors whose outputs are complete. Use it to continue a run that stopped.

## Verification

`verify.py` compares each table with the delivered table. It does not compare the preamble, but it reports the preamble lines that differ. Each table is:

- identical: the CSV text is the same, or
- within tolerance: the same columns and rows in the same order, identical strings and integers, and floats within a relative difference of 1e-9, or
- different. The script then gives the cause.

The script also applies the DEG rule of the paper: p_adj < 0.05, |Qbar| > 1 and max(pct_expr_cnd, pct_expr_ref) > 0.05. The DEG set of each table must be identical to the DEG set of the delivered table.

At present:

- All 42 tables have the same columns, rows and row order as the delivered tables. All strings and integers are identical. This includes the guard flags, the expression statistics and the gene sets.
- 41 tables are within tolerance. The largest relative difference is 6e-10.
- One table (AP2IX-7, time) is different, by near-zero rounding only. Qbar of one gene is 2.5e-7, and the absolute difference is 3.6e-16 (relative 1.4e-9). t_pooled of the same gene follows.
- Relative to the median absolute value of each column, all differences are 2e-11 or less. Thus they are at rounding level.
- The DEG sets of all 42 tables are identical to the delivered DEG sets (344,384 DEGs in total).
- The 5 bulk contrasts with an infinite prior df (AP2III-2, AP2VIIa-6, AP2X-7, AP2XI-5, MYBX) agree as well as the others.

The rounding differences do not come from the R version. With R 4.3.3, limma 3.58.1 and edgeR 4.0.16, the stage gives tables that differ from the R 4.4.3 tables by 1e-12 or less, and from the delivered tables by the same amounts as above. The number of BLAS threads has no effect. The remaining difference is between this stage and the original run. The original ran R through rpy2 inside the Python process. The probable cause is this different path, which can change the last bit of some per-seed values. This was not tested, because the original rpy2 setup does not start here.

`verify.py` calls a difference "near-zero rounding" when |a - b| is at most 1e-9 times the largest of |a|, |b| and the median absolute value of the column. It passes when each table is identical, within tolerance, or different only by near-zero rounding, and all DEG sets are identical.

## Limits

- The original sent the data to R through rpy2. This stage exchanges binary files with `Rscript`, as stage 18b does.
- The delivered tables are the intersection variant (genes tested in all 20 seeds). The original also wrote a relaxed variant (15 of 20 seeds). No result of the paper reads it, so it is not here.
- The original also made the tables of a second annotation version (`nodupsCCNoPtContrastPureCCA`). The paper does not use them.
