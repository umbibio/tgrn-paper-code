# Notes on stage 17d (for maintainers)

## References and verification

- `verify.py` reads the published workbooks `data/reference/<key>.xlsx`. They are the workbooks of the table set of 2026-10-27, with the hand edits of 2026-10-28. They are identical byte for byte to the files of the v5 staging set (`MAPPING.tsv`).
- `verify.py` compares each workbook cell by cell (value, type and number format) and each TSV file cell by cell with its sheet of the reference workbook. It reports the workbooks that are identical byte for byte. Add `--bytes` to make a workbook with different bytes a failure. At the last check (2026-12-10), the six workbooks were identical byte for byte.
- The bundle has no reference TSV files for this stage. When the stage was built, its nine TSV files were identical byte for byte to the TSV files of the table set of 2026-10-27 (`tsv/`).
- `run.py` takes about 4 seconds and 210 MB. `verify.py` takes about 3 seconds and 90 MB.

## Dependency on stage 18a

The `REA support curve` sheet is the support curve of stage 18a (`grn_s6_support_curve.csv`). Stage 18a counts the edges of the 61 member networks at each minimum support. The figure source file of the support curve (`supp/consensus-support-threshold/support_threshold_curve.csv`) has the same values with other column names. `run.py` checks the REA rows of the `Fronts` sheet, which it counts in the bundled REA support table, against the curve at 21, 31 and 41.

The bundled REA support table alone also gives the curve. The stage reads the curve of stage 18a so that the curve has one source in the repository.

## Decisions of the authors (`decisions/`)

| File | Decision |
|---|---|
| `fronts.tsv` | The five fronts in table order, their labels (R, RE, REA, Intersection, Union) and their member lists |
| `thresholds.tsv` | The three consensus thresholds (33%, 50% and 67%) |
| `filters.tsv` | The rows of each table. Decision of 2026-10-28: `community_go`, `community_hyperlopit` and `community_regulators` keep only the tests with q < 0.05 (q global for GO, q within level for hyperLOPIT, q over all tests for the regulators), and the column Significant is dropped. `budding_gene_set` keeps the set BUD only |
| `columns.tsv` | The published columns of each sheet in order, the field of each column, the number format and the rounding (`2` or `3` decimals, `6g` six significant digits). Decision 8 of 2026-10-28: the regulator column Mean score is published as Mean weight |
| `value_maps.tsv` | The published form of some values: Curated and Full for the two GO annotation files, yes or no for the flags, the Status wording, and the label of an unassigned gene (rea-NA in `gene_communities`, unassigned in `budding_gene_set`, decision 5 of 2026-10-28) |

The sort orders are in `run.py`. They reproduce the published row order:

- `gene_communities` Per community: by community (rea001 to rea108, which is decreasing size). Per gene: assigned genes by community and gene ID, then unassigned genes by gene ID.
- `community_go`: by annotation (Curated, Full), community, P, GO ID and direction.
- `community_hyperlopit`: by level (compartment, class), community, P and category.
- `community_regulators` Tests: by community, factor, mode and window. Summary: by community.
- `budding_gene_set`: by gene ID.

The Info text was edited by hand on 2026-10-28 (`review/applied_network_2026-10-28.md` and `review/info_decisions_2026-10-28.md` of the table set). It exists only in the published workbooks. `extract_info.py` copied it to `text/<key>.info.json`, and `run.py` writes it back without changes. `run.py` stops if the sheets, row numbers or column names in this text do not agree with the data. It also stops if the data do not agree with these statements of the text:

- The REA front has 61 members, with minimum supports 21, 31 and 41.
- 108 communities of 10 to 181 genes, median 19, 3,838 genes in total. 3,838 assigned genes, 624 below the size floor and 157 below the support floor.
- 91,592 Curated and 142,020 Full GO tests. 229 Curated and 521 Full rows in 50 communities.
- 1,836 compartment and 2,808 class tests. 38 compartment and 44 class rows in 29 communities. A universe of 4,713 genes.
- 108,864 regulator tests. 3,748 activation and 2,919 repression rows in 106 communities.
- 45 budding genes, 42 of them clustered and 5 of these unassigned.

## Inputs

All inputs are in the core part. Size added to the core part: 15.6 MB (81 files).

| Input | Files | Size | Note |
|---|---|---|---|
| `fronts/front_{r,re,inter,union}.txt` | 4 | 35 KB | Fixed inputs. The lists are hard-coded in the notebook `grid5_pareto_fronts.ipynb` (tgrn-notebooks), with no recorded origin |
| `consensus/front_{r,re,inter,union}__cons50/consensus/support.csv.gz` | 4 | 2.35 MB | One support table for each front. The cons33 and cons67 runs of a front have the same table (same content, other gzip header). The REA table was already in the bundle |
| `consensus/front_*__cons*/clusters/ml_{r,re,rea}_*/clusters.csv` | 45 | 0.62 MB | The community numbers of the 15 runs |
| `consensus/front_*__cons*/clusters/ml_rea_*/labels.csv.gz` | 15 | 0.79 MB | Clustered and committed genes, and the labels of the paper network |
| `consensus/front_rea__cons50/go/ml_rea_*/enrichment.csv.gz` | 1 | 5.64 MB | All GO tests. The filter is a decision |
| `communities/clusters_annotated.csv` | 1 | 59 KB | From the gene-communities project (`profiles/`) |
| `communities/gene_support.csv` | 1 | 243 KB | Start point. See below |
| `communities/communities_localization.csv` | 1 | 497 KB | From the gene-communities project (`localization/`) |
| `communities/regulation_long.csv.gz`, `cluster_regulators.csv` | 2 | 4.17 MB | From the gene-communities project (`regulation/`) |
| `common/gene_sets.tsv` | 1 | 3 KB | Fixed input. A copy in `data/` (see below) |
| `reference/<key>.xlsx` | 6 | 1.16 MB | The published workbooks |

Differences from the first inventory:

- The consensus networks of the 12 runs of the R, RE, intersection and union fronts (`network_wide.csv.gz`, about 3 MB each) are not in the bundle. The support table of each front gives the same edges, genes and factors at each threshold. During the build, the counts of the support tables were checked equal to the 15 networks.
- The names and descriptions come from `common/genes.tsv.gz`, which was already in the bundle. They are identical to those of `members_long.csv` and `unassigned_members.csv` of the gene-communities deliverable for all 4,619 genes. The deliverable files (2.2 MB) are not in the bundle. The community of each gene comes from the REA labels.
- `go_terms_long.csv` (the 728 enriched pairs) and the `meta.json` files of the GO, localization and regulation steps are not in the bundle. `enrichment.csv.gz` and the claims checks of `run.py` cover them.

`gene_support.csv` comes from `supp/scripts/build_ensemble_clustering_commitment.py` of the figure code (tgrn-figures). That script cuts the consensus tree of a rerun of the clustering, and it needs the co-association matrix of the 4,619 genes (cache `supp/_cache/sm8`, 408 MB). The cache is not in the bundle. The outcome of an unassigned gene (support floor or size floor) needs the consensus groups, so it cannot be calculated from the labels. `run.py` checks that `gene_support.csv` has the labels of the clustering run and the support of the committed genes (to 1e-6, the file has six decimals).

`common/gene_sets.tsv` is a copy of the curated gene-set file of the analysis data (`tgrn-data/go/gene_sets.tsv`, a symbolic link to a file of another user). A hard link to a file of another user is not possible (protected_hardlinks). The provenance source of the input is the file in `data/` itself. Do not delete it. To make it again, copy the source file.

## Method details

- Rounding: the published values of `community_go`, `community_hyperlopit` and `community_regulators` have six significant digits, after a first rounding to 15 significant digits (`significant6` in `run.py`). The two steps give other values in one cell only: the Fold of rea053, AP2III-2, 5.00 h, activation. The source value is 2.9456249999999997. One step gives 2.94562, the published value is 2.94563. The values of `gene_communities` are rounded to 2 or 3 decimals.
- The community numbers of the 15 runs: R and RE from the rows of `clusters.csv`, REA from the rows of `clusters.csv` and checked against the labels.
- The minimum support is ceil(threshold x members / 100), with a tolerance of 1e-9, as in the consensus code (`support / n >= threshold / 100`).

## Differences from the original procedure

- The first build read the consensus networks of the 15 runs. The stage counts the edges in the support tables.
- No script was kept for the assembly of the six workbooks. On 2026-10-28 the workbooks were rebuilt with the Info edits and the decisions of that day (an openpyxl read into xlsxwriter). The stage does all steps from the processed files.

## Layout of the workbooks

The workbooks use `write_xlsx` of `src/tgrn_paper/supp_table.py`. Three details of the 2026-10-28 rebuild needed changes of the shared writer (2026-12-10):

- The cell Notes is bold and aligned to the top also when the first note is in column C of the same row (`gene_communities`, `community_go`, `community_hyperlopit`, `community_regulators`). No workbook of stages 17a and 17c has such a row, so their bytes did not change.
- `InfoStyle(plain_name_columns=True)`: Info columns A and B have no column format (`community_hyperlopit`).
- `InfoStyle(header="bold", wrap_all=True)`: every body cell of Info wraps (`budding_gene_set`).

After the change, stages 17a, 17b and 17c were run again and their checks passed, with the same bytes as before.

## Code origin

The code was written for this repository. It uses the output formats of the gene-communities project (`20260913-gene-communities`, commit 0f0b0fc, no code copied), of the consensus code (tgrn 1.2.0) and of the figure code (tgrn-figures, no version control).
