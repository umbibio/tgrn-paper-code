# Notes on stage 17e (for maintainers)

## References and verification

- `verify.py` reads the published workbooks `data/reference/<key>.xlsx`. They are the workbooks of the table set of 2026-10-27, with the hand edits of 2026-10-28. They are identical byte for byte to the files of the v5 staging set (`MAPPING.tsv`).
- The v8 manuscript (2026-12-17) makes the gene communities Figure 4 (it was Figure 5). On 2026-12-18 the reference copies of `annotator_calls` and `community_compositions` were replaced by fixed copies with the new figure labels. Only four Info cells differ from the earlier copies: `annotator_calls` C5 and C33 ("Figure 5" to "Figure 4") and `community_compositions` C5 and C17 ("Fig 5B" to "Fig 4A"). The text files `text/<key>.info.json` have the same change. `community_summaries` did not change.
- `verify.py` compares each workbook cell by cell (value, type and number format) and each TSV file cell by cell with its sheet of the reference workbook. When `data/reference/` has a TSV file with the same name, the TSV file must also be identical to it byte for byte. It reports the workbooks that are identical byte for byte. Add `--bytes` to make a workbook with different bytes a failure. At the last check (2026-12-18), the three workbooks were identical byte for byte.
- The bundle has no reference TSV files for this stage. When the stage was built, its five TSV files were identical byte for byte to the TSV files of the table set of 2026-10-27 (`tsv/`). To check them again, copy those files into `data/reference/` for one run of `verify.py`, then remove them (they are not in the manifest).
- `run.py` takes about 11 seconds and 330 MB. `verify.py` takes about 19 seconds and 140 MB.

## FA variant and commit

- The paper uses the FA Suite variant "final" only (author decision 2026-12-10): the sqrt R-layer transform, all 4,619 clustered genes (`holdout = include`), and BUD as the only hand-curated set that is tested (`mj_manual_sets = [BUD]`, BH over BUD alone, so q equals P).
- Source: `python/outputs/final/communities/` of the functional-analysis suite (`20260924-tgrn-functional-analysis-suite`). These are symbolic links into `python/runs/final/phase2b/`. The ontology closure is `python/runs/final/phase2a/foundation/ontology_closure.parquet`. The provenance table links the files in `runs/final`.
- The outputs were written by commit c9fb38d (c9fb38dcc7a87cc78b1b95bb3173173e8bda5ea7), with a clean tree (`provenance.json` of the foundation, the tightness run and the dual-statistic run, created 2026-10-28 15:50 to 16:04 UTC). The suite was tgrn-suite 0.1.0 with tgrn 1.2.0. The branch head was 67cfbbc when the tables were made. The head on 2026-12-10 is 3a3c4bd. The later commits add documentation, the output links and a new product (per-gene REA tables). The files of `runs/final` were not written again.
- `run.py` reads both `params.json` files and stops when the network, the transform, the holdout or the gene sets differ from `decisions/fa_variant.tsv`.
- No published value needs the variant `outputs/sqrt`. That variant has other row numbers (36,270 REA calls in `dual_gene_calls.csv.gz` and 13,666 gene-level calls, against 30,461 and 13,681 published).

## Lost builders

No builder script of the three workbooks was kept. The 2026-10-28 builds (`build_annotator_calls.py`, `build_community_compositions.py`, `build_community_summaries.py`) and the enrichment script `fa_enrichment_4619.py` with its output `fa_enrichment_4619_final.csv` were in a session scratchpad under `/tmp` and are lost. The `.notes.md` files of the table set of 2026-10-27 describe them. `OPEN_ITEMS.md` (item c) says that `fa_enrichment_4619.py` goes to the FA Suite repository. On 2026-12-10, the suite has no such file, in its tree or in its history.

The stage has new assemblers. They reproduce the three workbooks byte for byte from the files of the variant "final".

## Decisions of the authors (`decisions/`)

| File | Decision |
|---|---|
| `fa_variant.tsv` | The FA variant "final" (author decision 2026-12-10): network, transform, holdout and gene sets |
| `filters.tsv` | The REA geometry only, in all sources. For the budding column of the FA enrichment: raw_global BUD calls only |
| `columns.tsv` | The published columns of each sheet in order, the source field of each column and the rounding (`6g`, six significant digits) |
| `dropped.tsv` | The source columns that the tables drop. `run.py` checks that each has one value only. `community_compositions`: run_id, geometry, allocation_rule. `community_summaries`: run_id, geometry, n_protected_excluded (0) and n_unavailable (0, the column Unavail, decision 20 of 2026-10-28) |
| `value_maps.tsv` | Decision 17 of 2026-10-28: the catalog value `mj_manual` (a person's initials) is published as `curated_bud` (3,376 cells). True and False are published as yes and no |
| `significance.tsv` | Significant is yes when q < 0.05 (`community_compositions`, FA enrichment) or when the empirical P < 0.05 (`community_summaries`) |
| `fa_columns.tsv` | The nine annotation columns of Fig 4A in table order, with their term IDs. The column apical complex of the figure is the term conoid (GO:0020010). The budding column uses the BUD calls |

The sort orders are in `run.py`. They reproduce the published row order:

- `annotator_calls` Calls: by gene, statistic (raw_global, opportunity_balanced), catalog (curated GO, BUD) and rank. Gene level: by gene and rank.
- `community_compositions` Composition: by community and rank. FA enrichment: by annotation column (the order of `fa_columns.tsv`), then community.
- `community_summaries`: by community.

The Info text was edited by hand on 2026-10-28 (`review/info_decisions_2026-10-28.md` items 6, 7, 13, 17, 18 and 20, and `review/info_sheets_review_2026-10-28.md` of the table set). It exists only in the published workbooks. `extract_info.py` copied it to `text/<key>.info.json`, and `run.py` writes it back without changes. `run.py` stops if the sheets, row numbers or column names in this text do not agree with the data. It also stops if the data do not agree with these statements of the text:

- 696 curated GO terms, 45 genes in BUD, calls with q < 0.05 and up to three calls per gene.
- 3,376 BUD rows with rank 1, weight 1 and q equal to P. Member is 0, 1 or 2.
- 4,605 genes in the Gene level sheet. Calls (raw_global, curated GO) and Gene level share 13,391 of 13,681 (gene, term) pairs, with identical AUC.
- 972 FA enrichment tests with 105 significant, N = 4,619 and n equal to the community size.
- 96 of 108 communities significant. Analyzed equals Size, and Scoreable equals Analyzed. 1,000 null draws and a smallest P of 1/1,001. Single and Mixed sum to Resolved. Best GO ID is empty exactly when the community has no significant term.

## Checks of the sources

`run.py` also checks the FA files against the files that stage 17d bundles:

- The masses of `community_composition.csv` are the sums of the gene-level weights of the members (REA labels), and the percentages agree with the community size and the resolved members.
- In `community_tightness_summary.csv`: Size, mean and median support agree with the REA labels. Scoreable, Resolved, Single, Mixed and Unres agree with `gene_functional_states.csv.gz`. The null columns are equal to `community_tightness_null_summary.csv` (seed 20260918). GO sig, GO sig leaf, Best GO ID, Best GO, Best GO q global and Best GO fold agree with the curated GO tests of `enrichment.csv.gz` (significant enriched terms with q global < 0.05, the leaf term with the smallest P, then GO ID). Within, Sep norm and Silh agree with `clusters.csv`. The two rank columns are the minimum ranks.
- The FA Suite read the same `labels.csv.gz`, `clusters.csv` and `enrichment.csv.gz` (same sha256 in its `provenance.json`). `common/gene_sets.tsv` is also the same file as its gene-set input.

## Inputs

All inputs are in the core part. Size added to the core part: 8.44 MB (12 files). The core part now has 489 files (1.28 GB), manifest id de220fc8. The bundle was not packed again.

| Input | Size | Note |
|---|---|---|
| `annotation/community_composition_v2_11/dual_gene_calls.csv.gz` | 2,978,000 B | R, RE and REA rows. The stage uses the REA rows |
| `annotation/community_composition_v2_11/params.json` | 371 B | Variant check. The size of the curated GO family (696) |
| `annotation/community_functional_tightness/gene_functional_assignments.csv.gz` | 1,003,654 B | |
| `annotation/community_functional_tightness/gene_functional_states.csv.gz` | 133,704 B | The universe of the FA enrichment and the checks of the member counts |
| `annotation/community_functional_tightness/community_composition.csv` | 1,091,880 B | Start point of the Composition sheet |
| `annotation/community_functional_tightness/community_tightness_summary.csv` | 174,553 B | Start point of `community_summaries` |
| `annotation/community_functional_tightness/community_tightness_null_summary.csv` | 54,782 B | Check of the null columns |
| `annotation/community_functional_tightness/params.json` | 339 B | Variant check, alpha, number of calls, null draws, seeds |
| `annotation/foundation/ontology_closure.parquet` | 63,283 B | GO descendants of the Fig 4A terms. Needs pyarrow, added to the environment |
| `reference/annotator_calls.xlsx` | 2,787,896 B | |
| `reference/community_compositions.xlsx` | 115,040 B | |
| `reference/community_summaries.xlsx` | 33,282 B | |

Differences from the first inventory:

- `model_universe.csv.gz` is not in the bundle. Its REA genes are the genes of `gene_functional_states.csv.gz`, and the stage reads no other column of it.
- The community members come from `consensus/front_rea__cons50/clusters/ml_rea_dtc_eunone_lkaverage_cons/labels.csv.gz` (bundled by stage 17d). They are identical to `members_long.csv` of the gene-communities deliverable and to the REA rows of `community_members.csv.gz` of the suite.
- The v5 payload (`runs/sqrt_r_layer/phase2a/v5_payload/v5_payload.json`, 88 MB, sqrt variant only) is not in the bundle. `fa_enrichment_test.py` read it only for the GO descendants of the catalog terms. The stage takes them from `ontology_closure.parquet` of the variant "final". Among the called terms, the only descendant of a Fig 4A term is GO:0019773 (proteasome). The test results are the same.
- `catalog_curated_memberships.parquet`, `catalog_curated_sets.parquet` and `catalog_mj_manual_memberships.parquet` are not in the bundle. The test needs only the calls and the closure.
- The two `params.json` files are in the bundle. The `provenance.json` files are not, because they hold local paths.

## Method details

- Rounding: the published decimal values have six significant digits. `significant6` rounds first to 15 significant digits, as in stage 17d. One rounding step gives the same values for these three tables.
- Integers (Rank, Member, k, n, K, N, the counts) are written without rounding. A value of 1.0 is written as 1, as in the published workbooks.
- Empty cells: the summary has no GO values for rea105 (`NA` in the source). rea105 has no curated GO test (it has only tests of the full GO annotation), so the GO summary of the suite does not list it.
- FA enrichment: Fold is k / (n × K / N). When k is 0, Fold is 0 (no K is 0). The BH function is the one of `fa_enrichment_test.py`.

## Info text and the data

This statement of the published Info text does not describe the data exactly. The stage writes the text without changes.

- `community_summaries`, Best GO beats size null: "empty when the community has no significant term". The 72 communities with GO sig 0 have no. Only rea105 is empty, because it has no curated GO test. GO sig and GO sig leaf of rea105 are also empty, not 0.

## Layout of the workbooks

The workbooks use `write_xlsx` of `src/tgrn_paper/supp_table.py`. `community_compositions` and `community_summaries` use the default `InfoStyle()`. The Info sheet of `annotator_calls` has another layout, and two options were added to the shared writer for it (2026-12-10):

- `InfoStyle(header="wrap")`: the title is bold only, and the header rows (Sheet, Notes) are bold, aligned to the top and wrap.
- `InfoStyle(rows_format="#,##0")`: the row numbers in the sheet rows of Info have the number format `#,##0`. With `wrap_all`, they also wrap.

`annotator_calls` uses `InfoStyle(header="wrap", wrap_all=True, rows_format="#,##0")`. The defaults of the new options give the earlier layout. After the change, stages 17a, 17b, 17c and 17d were run again and their checks passed, with the same bytes as before.

The creation times of the workbooks (`CREATED` in `run.py`) and the column widths (`WIDTHS`) are those of the published workbooks.

## Differences from the original procedure

- The FA enrichment was calculated on 2026-10-28 by `fa_enrichment_4619.py` (lost), with the test of `fa_enrichment_test.py`. The stage calculates it again with the same test from the bundled calls. All 972 rows (k, n, K, N, Fold, P, q and Significant) agree with the published sheet.
- The first build read the community members from `members_long.csv` of the gene-communities deliverable. The stage reads the REA labels, which have the same members.

## Code origin

- `run.py` was written for this repository. The FA enrichment (the imputation rule, the hypergeometric test and `bh`) follows `fa_enrichment_test.py` of the figure code (tgrn-figures, `planning/fig5b_fa_enrichment_2026-10-28_fa4619/`, no version control). `bh` is copied without change (see `src/tgrn_paper/NOTICE`).
- `verify.py` and `extract_info.py` are the scripts of stage 17d, with the keys of this stage. `verify.py` adds the byte check of the reference TSV files of stage 17c.
- The input formats are those of the FA Suite at commit c9fb38d (no code copied).
