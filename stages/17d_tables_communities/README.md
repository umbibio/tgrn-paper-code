# Supplementary tables on the consensus networks and the gene communities

Stage folder: `stages/17d_tables_communities/`

This stage makes six supplementary tables from the processed files in the data. The tables describe the consensus networks of the Pareto fronts, the gene communities of the consensus network of the paper, the enrichment tests of the communities and the curated budding gene set.

| Key | Title | Sheets |
|---|---|---|
| `consensus_sensitivity` | Consensus network sensitivity | `Info`, `Fronts` (15 rows), `REA support curve` (61 rows) |
| `gene_communities` | Gene communities | `Info`, `Per community` (108 rows), `Per gene` (4,619 rows) |
| `community_go` | Community GO enrichment | `Info`, `Data` (750 rows) |
| `community_hyperlopit` | Community hyperLOPIT enrichment | `Info`, `Data` (82 rows) |
| `community_regulators` | Community regulators | `Info`, `Tests` (6,667 rows), `Summary` (108 rows) |
| `budding_gene_set` | Daughter-cell budding gene set | `Info`, `Data` (45 rows) |

## Run

Run stages 11 and 18a first. Stage 17d reads the support curve that stage 18a makes.

```bash
uv run python stages/11_pareto_front/run.py
uv run python stages/18a_seminar_grn_caches/run.py
uv run python stages/17d_tables_communities/run.py
uv run python stages/17d_tables_communities/verify.py
```

- Time: `run.py` about 5 seconds, `verify.py` about 5 seconds. Memory: about 210 MB and 90 MB.
- Needs: the core part of the data, and the output of stage 18a. No R.
- To make or check some tables only, add `--key KEY` one or more times, for example `--key gene_communities`. Only `consensus_sensitivity` needs the output of stage 18a.
- Stage 17f reads the TSV files of this stage.

## Expected

`verify.py` prints `PASS`. Each of the six workbooks matches the published workbook:

- The same sheets, in the same order.
- In every sheet, the `Info` sheet included, each cell has the same value, the same type (text or number) and the same number format.

The script also compares each TSV file with its sheet of the published workbook.

## Outputs

The stage writes to `outputs/17d_tables_communities/`.

| File | Paper item | Contents |
|---|---|---|
| `<key>.xlsx` | Table `<key>` | The workbook, with the sheet `Info` first |
| `community_go.tsv`, `community_hyperlopit.tsv`, `budding_gene_set.tsv` | The tables with the same key | The `Data` sheet as TSV. The text of the `Info` sheet is in `#` lines |
| `consensus_sensitivity_fronts.tsv`, `consensus_sensitivity_rea_support_curve.tsv` | Table `consensus_sensitivity` | The sheets `Fronts` and `REA support curve` as TSV |
| `gene_communities_per_community.tsv`, `gene_communities_per_gene.tsv` | Table `gene_communities` | The sheets `Per community` and `Per gene` as TSV |
| `community_regulators_tests.tsv`, `community_regulators_summary.tsv` | Table `community_regulators` | The sheets `Tests` and `Summary` as TSV |

## Inputs

`<front>` is one of `r`, `re`, `rea`, `inter` and `union`. `<t>` is 33, 50 or 67. `<arm>` is `ml_r_dtc_eunone_lkaverage_cons`, `ml_re_dtc_eunone_lkaverage_cons` or `ml_rea_dtc_eunone_lkaverage_cons`, the R, RE and REA clusterings. Paths are in `data/`.

| Path | Contents | Used for |
|---|---|---|
| `fronts/front_<front>.txt` | The member networks of each front | `consensus_sensitivity` |
| `consensus/front_<front>__cons50/consensus/support.csv.gz` | The number of front members that carry each edge | `consensus_sensitivity` |
| `consensus/front_<front>__cons<t>/clusters/<arm>/clusters.csv` | One row per community of the clustering of each consensus network | `consensus_sensitivity`, `gene_communities` |
| `consensus/front_<front>__cons<t>/clusters/ml_rea_dtc_eunone_lkaverage_cons/labels.csv.gz` | The community and support of each clustered gene (REA clustering) | `consensus_sensitivity`, `gene_communities`, `budding_gene_set` |
| `consensus/front_rea__cons50/go/ml_rea_dtc_eunone_lkaverage_cons/enrichment.csv.gz` | All 233,612 GO tests of the communities | `community_go` |
| `communities/clusters_annotated.csv` | Each community: size, co-association, distances, silhouette and the timing of the mean profiles | `gene_communities` |
| `communities/gene_support.csv` | Each clustered gene: support and outcome (assigned, below the support floor or in a group below the size floor) | `gene_communities` |
| `communities/communities_localization.csv` | All 4,644 hyperLOPIT tests of the communities | `community_hyperlopit` |
| `communities/regulation_long.csv.gz` | All 108,864 regulator tests of the communities | `community_regulators` |
| `communities/cluster_regulators.csv` | The activators and repressors of each community, with their significant windows | `community_regulators` |
| `common/gene_sets.tsv` | The curated gene sets | `budding_gene_set` |
| `common/genes.tsv.gz` | Gene names and product descriptions | `gene_communities`, `budding_gene_set` |
| `decisions/*.tsv` (in this stage folder) | Choices of the authors that the processed files do not hold: the fronts and thresholds, the filters, the columns and the published form of some values | All tables |

Stage 17d also reads `outputs/18a_seminar_grn_caches/grn_s6_support_curve.csv`, the edges, genes and factors of the REA front at each minimum support. It checks the REA rows of the `Fronts` sheet against this curve.

Only `verify.py` reads the published workbooks in `reference/`.

## Method

See the Supplementary Methods, "Parameter sweep, Pareto front and consensus network" and the sections on the gene communities. A community is named `rea###` in the tables and `ml###` in the clustering files, with the same number.

1. `consensus_sensitivity`. For each front and threshold, the minimum support is the threshold times the number of members, rounded up. An edge is in the consensus network when its support is at least the minimum support. Edges, Genes and Factors count the edges, the target genes and the factors of that network. The community numbers are the rows of `clusters.csv` of each clustering. Clustered genes and Committed genes count the genes of the REA labels and the genes in a community. The `REA support curve` sheet comes from stage 18a. Support % is the minimum support as a percentage of the 61 members.
2. `gene_communities`. The `Per community` sheet comes from `clusters_annotated.csv`. The stage checks its values against `clusters.csv` of the clustering. The `Per gene` sheet lists the 4,619 clustered genes with their community and support from the REA labels, their name and description from `genes.tsv.gz` and their status from `gene_support.csv`. The assigned genes come first, by community and gene ID. The unassigned genes follow, by gene ID.
3. `community_go`. The rows with q global < 0.05, enriched or depleted, from all GO tests. Curated rows come first, then Full rows, each by community and P.
4. `community_hyperlopit`. The rows with q < 0.05 within level, from all hyperLOPIT tests. Compartment rows come first, then class rows, each by community and P.
5. `community_regulators`. The `Tests` sheet has the tests with q < 0.05, by community, factor, mode and window. The `Summary` sheet gives the activators and repressors of each community from `cluster_regulators.csv`, and counts the rows of the `Tests` sheet. The stage checks that the factors of the summary are the factors with a significant test.
6. `budding_gene_set`. The genes of the set BUD of `gene_sets.tsv`, by gene ID, with their name and description, and their community in the REA labels.

The P values and q values have six significant digits, as in the published tables.

## Notes for readers

- The budding gene set is a hand-curated list. The authors made it. The data hold it as a fixed input. The file `gene_sets.tsv` also holds two other curated sets (IMC and ROP). The paper uses only the set BUD.
- The member lists of the R, RE, intersection and union fronts are fixed inputs. Stage 11 rebuilds only the REA front. The stage checks that the intersection and union lists agree with the R, RE and REA lists.
- The stage reads the clusterings, the enrichment tests and the profile timing. It does not calculate them again.
- The status of an unassigned gene (below the support floor or in a group below the size floor) needs the co-association matrix of the clustering. This matrix is not in the data. The stage reads the status from `gene_support.csv`.
