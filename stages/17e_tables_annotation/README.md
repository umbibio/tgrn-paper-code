# Supplementary tables on the functional annotation of the gene communities

Stage folder: `stages/17e_tables_annotation/`

This stage makes three supplementary tables from the processed files in the data. The tables give the calls of the Functional Annotator (FA) for each gene, the functional composition of each gene community, the enrichment of the FA calls in the communities and the functional tightness of each community.

| Key | Title | Sheets |
|---|---|---|
| `annotator_calls` | Functional Annotator calls | `Info`, `Calls` (30,461 rows), `Gene level` (13,681 rows) |
| `community_compositions` | Community functional composition | `Info`, `Composition` (1,478 rows), `FA enrichment` (972 rows) |
| `community_summaries` | Community tightness summaries | `Info`, `Data` (108 rows) |

## Run

```bash
uv run python stages/17e_tables_annotation/run.py
uv run python stages/17e_tables_annotation/verify.py
```

- Time: `run.py` about 10 seconds, `verify.py` about 20 seconds. Memory: about 330 MB and 140 MB.
- Needs: the core part of the data. No R. No other stage.
- Stages 17f and 18e read the tables of this stage.
- To make or check some tables only, add `--key KEY` one or more times, for example `--key community_summaries`.

## Expected

`verify.py` prints `PASS`. Each of the three workbooks matches the published workbook:

- The same sheets, in the same order.
- In every sheet, the `Info` sheet included, each cell has the same value, the same type (text or number) and the same number format.

The script also compares each TSV file with its sheet of the published workbook.

## Outputs

The stage writes to `outputs/17e_tables_annotation/`.

| File | Paper item | Contents |
|---|---|---|
| `<key>.xlsx` | Table `<key>` | The workbook, with the sheet `Info` first |
| `annotator_calls_calls.tsv`, `annotator_calls_gene_level.tsv` | Table `annotator_calls` | The sheets `Calls` and `Gene level` as TSV. The text of the `Info` sheet is in `#` lines |
| `community_compositions_composition.tsv`, `community_compositions_fa_enrichment.tsv` | Table `community_compositions` | The sheets `Composition` and `FA enrichment` as TSV |
| `community_summaries.tsv` | Table `community_summaries` | The `Data` sheet as TSV |

## Inputs

The FA files come from the variant "final" of the functional analysis: the R layer has a square-root transform, all 4,619 clustered genes are analysis genes, and the only hand-curated gene set that the annotator tests is the budding set BUD. Paths are in `data/`. `<run>` is `consensus/front_rea__cons50` and `<arm>` is `ml_rea_dtc_eunone_lkaverage_cons`, the REA clustering of the consensus network of the paper.

| Path | Contents | Used for |
|---|---|---|
| `annotation/community_composition_v2_11/dual_gene_calls.csv.gz` | The retained calls of the dual-statistic run, for each gene, geometry, statistic, catalog and term | `annotator_calls`, `community_compositions` |
| `annotation/community_functional_tightness/gene_functional_assignments.csv.gz` | The gene-level calls: the top three curated GO terms of each gene | All tables |
| `annotation/community_functional_tightness/gene_functional_states.csv.gz` | The analysis genes, with their scoreability and their number of calls | `community_compositions`, `community_summaries` |
| `annotation/community_functional_tightness/community_composition.csv` | The mass of each called term in each community | `community_compositions` |
| `annotation/community_functional_tightness/community_tightness_summary.csv` | The tightness and the summaries of each community | `community_summaries` |
| `annotation/community_functional_tightness/community_tightness_null_summary.csv` | The matched null of the tightness of each community | `community_summaries` |
| `annotation/*/params.json` | The settings of the two runs (transform, analysis genes, gene sets, q limit, number of calls, null draws, seeds) | All tables |
| `annotation/foundation/ontology_closure.parquet` | The GO ancestors of each GO term | `community_compositions` |
| `<run>/clusters/<arm>/labels.csv.gz` | The community of each clustered gene | `community_compositions`, `community_summaries` |
| `<run>/clusters/<arm>/clusters.csv` | Within distance, separation and silhouette of each community | `community_summaries` |
| `<run>/go/<arm>/enrichment.csv.gz` | All GO tests of the communities | `community_summaries` |
| `common/gene_sets.tsv` | The curated gene sets (the set BUD has 45 genes) | `annotator_calls` |
| `decisions/*.tsv` (in this stage folder) | Choices of the authors that the processed files do not hold: the FA variant, the filters, the columns, the dropped columns, the published form of some values, the significance limits and the nine annotation columns of Fig 4A | All tables |

Only `verify.py` reads the published workbooks in `reference/`.

## Method

See the Supplementary Methods, the sections on the functional annotation of the gene communities. All three tables use the REA geometry only. A community is named `rea###` in the tables and `ml###` in the FA files, with the same number.

1. `annotator_calls`. The `Calls` sheet has the REA rows of `dual_gene_calls.csv.gz`, by gene, statistic (raw_global first), catalog (curated GO first) and rank. The catalog value `mj_manual` of the BUD rows is published as `curated_bud`. The `Gene level` sheet has the REA rows of `gene_functional_assignments.csv.gz`, by gene and rank.
2. `community_compositions`. The `Composition` sheet has the REA rows of `community_composition.csv`, by community and rank. The stage checks the masses against the gene-level calls of the members. The `FA enrichment` sheet is calculated by the stage, for each community and each of the nine annotation columns of Fig 4A:
   - A gene has a GO column when one of its gene-level calls is the term of the column or a GO descendant of it. A gene has the budding column when it has a raw_global BUD call.
   - N is the number of analysis genes (4,619). n is the size of the community. K and k are the numbers of genes with the column in all analysis genes and in the community.
   - Fold is k / (n × K / N). P is the one-sided hypergeometric P(X ≥ k). q is the Benjamini-Hochberg adjustment over all 972 tests. Significant is yes when q < 0.05.
3. `community_summaries`. The REA rows of `community_tightness_summary.csv`, by community. Significant is yes when the empirical P < 0.05. The stage checks the member counts and the support against the labels and the functional states, the null columns against the null summary, the GO columns against the curated GO tests and the distances against `clusters.csv`.

The decimal values have six significant digits, as in the published tables.

## Notes for readers

- The stage reads the calls, the compositions, the tightness values and their matched nulls. It does not calculate them again. It calculates the `FA enrichment` sheet from the calls.
- The FA calls and the gene communities come from the same network distances. The calls thus help to read the communities, but they do not validate them independently.
