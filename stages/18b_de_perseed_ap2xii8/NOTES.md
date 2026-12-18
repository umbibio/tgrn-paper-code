# Notes on stage 18b (for maintainers)

## R

- The stage reads `Rscript` from the `PATH`. Set `RSCRIPT` to use another executable. The stored source data were made with R 4.3.3, limma 3.58.1 and edgeR 4.0.16. With R 4.4.3, limma 3.62.2 and edgeR 4.4.2, the kept genes, the partitions and logFC are identical. t and the prior degrees of freedom differ by 4e-15 or less, and P.Value by 3e-13 or less (relative). The rerun check does not change, and `verify.py` passes.
- The original sent the data to R through rpy2. The current rpy2 (3.6) does not load with R 4.3.3 or R 4.4.3. Thus the stage exchanges binary files with `Rscript`. The numbers do not change.

## Verification

- `verify.py` compares each file with `data/reference/seminar/<same name>`. Strings and integers must be identical. Floats must agree to a relative difference of 1e-9. It prints which files have the same content as the reference and which differ.
- `AP2XII-8.stage5_rerun_check.json` is a special case. Its `max_abs_diff_*` fields are differences at rounding level between the pooled result and the published table. They change slightly with the pandas version that reads the published table. Thus `verify.py` requires that they are below 1e-10 and agree with the reference to 1e-15 (absolute). It does not compare `elapsed_s`.
- An earlier check with R 4.3.3, limma 3.58.1 and edgeR 4.0.16 (the versions of the stored source data) found the per-seed table, the partitions and the fit diagnostics with the same content as the references. In the cells table, some times differed in the last digits (relative difference 2e-13 or less). The pooling gives identical numbers with pandas 3.0 and 3.1 when the inputs are identical.
- Rerun of 2026-12-10 with R 4.4.3, limma 3.62.2, edgeR 4.4.2, pandas 3.1.0 and numpy 2.5.4 (3 min 54 s, 1.17 GB peak): `verify.py` passes. It reports "content differs from the reference" for the cells table and the per-seed table. The partitions and the fit diagnostics have the same content as the references. The differences, all far below the tolerance of 1e-9:
  - Cells table (9,815 rows): `time` differs in 1,653 rows (relative 1.7e-13 or less) and `time_error` in 9,075 rows (relative 2e-14 or less). The cause is pandas 3.1. It reads the numbers of the annotation file exactly. pandas 3.0, which made the reference, rounded some of them. The window labels are identical.
  - Per-seed table (2,586,558 rows): logFC, `df_residual_fit` and `AveExpr` are identical. `t` differs in 775,955 rows (relative 1.3e-15 or less), `df_prior_fit` in 351,496 rows (3.1e-15 or less), and `P.Value` and `adj.P.Val` in about 600,000 rows (2.3e-13 or less). These are the R version differences above.
  - Rerun check: the pooled result agrees with the published table to 2.7e-14 (`Qbar`) and 1.1e-11 (`df_BR`). The `max_abs_diff_*` fields agree with the reference to 1.4e-17 or less.
- The outputs that were in place before this rerun had the same content as the rerun outputs. Only the time stamps in the gzip headers differed. Thus the "content differs" notes do not come from an older environment. They come from R 4.4.3 (per-seed table) and pandas 3.1 (cells table).
- Since 2026-12-18 the stage reads the counts from `data/scrna/tgrn_scrna.h5ad` (`tgrn_paper.scrna.library_counts()`), not from the two filtered objects. The loaded data are identical: the same float32 CSC arrays, cell names, gene names and annotation columns (checked for all 22 libraries). A full rerun on 2026-12-18 (R 4.4.3, 3 min 34 s, 1.41 GB peak) passed `verify.py`. Its cells and per-seed tables have the same decompressed text, and its partitions and fit diagnostics the same bytes, as the rerun of the same day from the filtered objects. The rerun check differs only in `elapsed_s`.
- The `stage5` in the file names is a historical name of the original analysis. The original also made a variant from rerun annotations (`stage5nb`). No panel reads it, so it is not here.

## Limits

The stage reads the stored `nodupsPureCCA` annotations.
