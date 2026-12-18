# Notes on stage 05 (for maintainers)

## Inputs

- `run.py` also reads the input manifests `data/INPUTS_MANIFEST.<part>.tsv`. It writes the sha256 of the inputs in the preamble of the tables.
- Since 2026-12-18 the stage reads the counts from `data/scrna/tgrn_scrna.h5ad` (scrna part) with `tgrn_paper.scrna.library_counts()`, not from the 22 filtered objects. For each library it gives the same float32 CSC arrays, cell names and gene names as the counts layer of the filtered object (checked for all 22 libraries). The `inputs` line of the preamble still names the filtered objects and their sha256. The sha256 come from `uns["provenance"]` of the combined object, so the line is the same as before.
- The full rerun of 2026-12-18 from `tgrn_scrna.h5ad` (21 factors, 63 min, 1.42 GB peak in Python) passed `verify.py` with the results below. Its 42 tables have the same text, preamble included, as the run from the filtered objects, and its 21 run records differ only in `elapsed_s`.
- The `data/de/pooled20/` tables are the references. They are also the input of the stages 17a, 18a and 18b.
- The stage writes `<stem>.run.json` into `outputs/05_pooled_de/`. The core part holds the 21 run records of the published run in `data/de/pooled20_runs/`, which stage 17a reads. See `docs/MAINTAINERS.md`.

## Method details

- When `eBayes` gives an infinite prior df, `df_BR` is `df_old` (the limit).
- The tables have the columns, the row order and the `#` preamble of the published tables. Only the code line of the preamble differs.
- The Python process uses up to 1.2 GB of memory, and each Rscript call adds about 0.6 GB. The factors run one after the other.
- `--quick` runs only AP2X-7. Its bulk contrast has an infinite prior df, so the quick check also covers this case.

## Verification

`verify.py` compares each table with the published table. It does not compare the preamble, but it reports the preamble lines that differ. Each table is identical (the CSV text is the same), within tolerance (the same columns and rows in the same order, identical strings and integers, floats within a relative difference of 1e-9), or different (the script gives the cause). `verify.py` calls a difference "near-zero rounding" when |a - b| is at most 1e-9 times the largest of |a|, |b| and the median absolute value of the column. It passes when each table is identical, within tolerance, or different only by near-zero rounding, and all DE gene sets are identical.

At the last check:

- All 42 tables had the same columns, rows and row order as the published tables. All strings and integers were identical. This includes the guard flags, the expression statistics and the gene sets.
- 41 tables were within tolerance. The largest relative difference was 6e-10.
- One table (AP2IX-7, time) was different, by near-zero rounding only. `Qbar` of one gene is 2.5e-7, and the absolute difference is 3.6e-16 (relative 1.4e-9). `t_pooled` of the same gene follows.
- Relative to the median absolute value of each column, all differences were 2e-11 or less.
- The DE gene sets of all 42 tables were identical to the published sets (344,384 DE genes in total).
- The 5 bulk contrasts with an infinite prior df (AP2III-2, AP2VIIa-6, AP2X-7, AP2XI-5, MYBX) agreed as well as the others.

The rounding differences do not come from the R version. The published tables were made with R 4.3.3, limma 3.58.1 and edgeR 4.0.16. With these versions, the stage gives tables that differ from the R 4.4.3 tables by 1e-12 or less, and from the published tables by the same amounts as above. The number of BLAS threads has no effect. The remaining difference is between this stage and the original run. The original ran R through rpy2 inside the Python process. The probable cause is this different path, which can change the last bit of some per-seed values. This was not tested, because the original rpy2 setup does not start here.

## Test

The test of the stage (`tests/test_stage05_pooled_de.py`) runs `run.py` and `verify.py` with `--quick` (one knockdown, about 4 minutes). With `TGRN_TEST_FULL=1` it runs all 21 knockdowns (about 1.5 hours by the test docstring). `run.py` alone takes about 70 minutes by the `elapsed_s` of the 21 run records.

## Limits

- The original sent the data to R through rpy2. This stage exchanges binary files with `Rscript`, as stage 18b does.
- The published tables are the intersection variant (genes tested in all 20 seeds). The original also wrote a relaxed variant (15 of 20 seeds). No result of the paper reads it, so it is not here.
- The original also made the tables of a second annotation version (`nodupsCCNoPtContrastPureCCA`). The paper does not use them.
