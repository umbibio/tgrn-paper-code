# Data guide

This page explains the file names, the key columns and the terms that you meet in `data/` and in the tables. For the list of folders, see the [README](../README.md#what-is-in-the-data).

## File names

| Name part | Meaning |
|---|---|
| `<sample>` | A library name. A knockdown library is `<factor>_RH.KD.2h`, for example `AP2XII-8_RH.KD.2h`. The wild-type library is `RH_221220.WT`. Some names end in a date tag, for example `AP2X-7_RH.KD.2h.260110` |
| `filtered10` | The label of the quality-filtered scRNA-seq objects. They hold the cells with a quality score q > 0.9 (Supplementary Methods, "Cell quality control"). The objects still contain the doublets. The doublet calls are in `data/scrna/doublets/`. For example, the AP2XII-8 object has 3,503 cells, and its annotation has 3,056 rows |
| `nodupsPureCCA` | The label of the cell-cycle annotation that the paper uses. It covers the singlets only (the doublets are removed): phase, pseudotime and time of each cell |
| `pooled20` | DE pooled over 20 random pseudo-replicate partitions (seeds 0 to 19). See the Supplementary Methods, "Time-course differential expression" |
| `grid5` | The parameter grid of 630 networks. See the Supplementary Methods, "Parameter sweep, Pareto front and consensus network" |
| `cons33`, `cons50`, `cons67` | Consensus networks that keep an edge when at least 33%, 50% or 67% of the 61 front networks carry it. `cons50` is the network of the paper |
| `REA`, `front_rea` | The gene clustering that the paper uses for the gene communities. It combines three layers: regulatory (R), expression (E) and accessibility (A). `front_rea` is the Pareto front of the 630 networks, scored with this clustering |

The pooled DE tables have names of the form `<sample>.filtered10.annotations.nodupsPureCCA.de_pooled_time.csv.gz` (or `de_pooled_bulk`). The part `filtered10.annotations.nodupsPureCCA` is the same in all of them. Only the DE tables have this form. The WT library has no DE table.

## Network thresholds

Four thresholds set the size of a network. They are in the run names of `data/grid5/` and in the table `rea_pareto_front`.

| Symbol | Meaning | Values in the grid |
|---|---|---|
| q | The q-value limit of the CUT&RUN peaks. A higher q keeps more peaks | 0.025, 0.05, 0.075, 0.10, 0.125 |
| L | The effect-size floor. The smallest absolute `Qbar` (log2 scale) that counts as a response to the knockdown | 0 to 1.5 in steps of 0.25 |
| P | The detection floor. The smallest fraction of cells that express the gene, in the condition with the higher fraction | 0.01 to 0.09 in steps of 0.01 |
| c | The low-signal trim. 95 removes the weakest peaks of each factor. 100 keeps all peaks | 95 or 100 |

The representative setting of the paper is q = 0.075, L = 0.25, P = 0.05 and c = 95. The grid has 5 x 7 x 9 x 2 = 630 networks.

The network uses its own DE gate (`p_adj` at most 0.05, absolute `t_pooled` at least 2, absolute `Qbar` at least L, detection at least P). This gate is not the DE gene rule below.

The table `rea_pareto_front` has three objectives. All three are maximized.

- Reach: the share of the 5,373 genes targeted anywhere in the grid that the clustering commits to a cluster.
- One-step stability: the lowest agreement (AMI) of the clusters with those of the networks one step away in q, L or P.
- GO recall: the share of known gene and GO class pairs that the network recovers. See the Supplementary Methods, "Parameter sweep, Pareto front and consensus network".

The Pareto front holds the 61 networks for which no other network is at least as good on all three and better on one.

## Columns of the pooled DE tables

The tables in `data/de/pooled20/` have one row per gene and contrast. The time tables have 24 window contrasts. The bulk tables have one contrast over all cells. The contrast is KD minus WT. A positive `Qbar` means higher expression in the knockdown.

| Column | Meaning |
|---|---|
| `Qbar` | The pooled log2 fold change |
| `t_pooled` | The pooled t statistic, `Qbar` divided by the square root of `V_total` |
| `p`, `p_adj` | The P value and its Benjamini-Hochberg adjustment within one contrast |
| `V_within`, `V_between`, `V_total` | The variance within the pseudo-replicate partitions, between the partitions and in total |
| `V_between_frac` | The share of `V_total` that is between partitions |
| `df_BR` | The degrees of freedom of the t distribution |
| `m_g` | The number of seeds in which the gene was tested (20 in all rows) |
| `pct_expr_cnd`, `pct_expr_ref` | The fraction of KD cells and of WT cells with a count above 0 for the gene |
| `num_expr_*`, `tot_expr_*`, `mean_*` | For each arm (`cnd` is KD, `ref` is WT): the number of cells that express the gene, their total count and their mean count |

A gene is a DE gene in a contrast when `p_adj` < 0.05 and the absolute `Qbar` is above 1. Its detection fraction must also be above 0.05. The detection fraction is the larger of `pct_expr_cnd` and `pct_expr_ref`.

The P values rank the genes. They are not calibrated P values, because the pseudo-replicates are random partitions of the cells of one library. They overstate significance between conditions. The preamble of each table states this.

## Open the files

| Files | How to open |
|---|---|
| `.h5ad` | `anndata.read_h5ad(path)` in Python. The layers are `counts`, `counts_log1p` and `counts_normt_log1p_scale` |
| DE tables (`.csv.gz`) | `pandas.read_csv(path, comment="#")` or `read.csv(path, comment.char="#")` in R. The `#` lines at the top are a preamble |
| TSV files written by the stages, and the TSV copies in `data/reference/` | `pandas.read_csv(path, sep="\t", comment="#")` or `read.delim(path, comment.char="#")`. The `#` lines hold the text of the `Info` sheet |
| `.xlsx` workbooks | Any spreadsheet program. The sheet `Info` comes first and describes each sheet and column |
| `data/sra/sra_accessions_PRJNA1573244.tsv` | `pandas.read_csv(path, sep="\t", comment="#")`. The `#` lines at the top give the BioProject, its release date and the meaning of the columns. They also name the two runs of the paper that are in BioProject PRJNA1002574 |
| Other `.csv`, `.tsv` and gzip files | The standard readers. They have no `#` lines |
