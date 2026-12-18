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
| `front_r`, `front_re`, `front_inter`, `front_union` | The Pareto fronts scored with the R clustering and with the RE clustering, and the networks on all three fronts (R, RE, REA) or on any of them. Table `consensus_sensitivity` compares their consensus networks |
| `front_<front>__cons<t>` | The consensus network of one front at a support of t%, for example `front_rea__cons50` |
| `ml_r_dtc_eunone_lkaverage_cons`, `ml_re_...`, `ml_rea_...` | The R, RE and REA consensus clusterings of the genes of a consensus network (folder `clusters/`) |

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

## CUT&RUN peaks and signal

The folder `cnr/` holds the CUT&RUN data of the 21 network libraries (one library per factor). The file names use the lab name of the library, for example `MYBX_CnR` (factor Cdc5) or `AP2IX-5_CnR_rep2`. Table `cutrun_samples` gives the lab name (column `Lab name`) and the factor of each library.

| File | Contents |
|---|---|
| `network_CnR_2026-08-11_nodups_q0.075_fe1.0.csv.gz` | The peak-gene table at q = 0.075: one row per factor and target gene, with the peak file, the fold enrichment (`signal_value`), the P value and the q value of the assigned peak |
| `peakcalls/2026-08-11_nodups_q0.075_fe1.0/<library>_Vs_IgG_CnR_peaks.narrowPeak` | The MACS2 peaks of the library against the IgG control at q < 0.075 (narrowPeak format: chromosome, start, end, name, score, strand, fold enrichment, -log10 P, -log10 q, summit offset). One row per peak |
| `mtx_nodups/<library>.nodups.TSS_mtx.gz` | The TSS matrix of the library (deepTools `computeMatrix reference-point`, from duplicate-free reads): 8,778 gene rows and 400 bins of 10 bp, from 2 kb upstream to 2 kb downstream of the TSS, on the strand of the gene |
| `TSS_1000bpUp_1000bpDown.bed` | The promoter window (TSS -1 kb to +1 kb) of each of the 8,178 chromosome genes. A gene is a target of a factor when a peak overlaps this window by at least 1 bp |
| `qc/macs2_peaks_<run>_all_peak_calling_qc.csv` | The peak-calling QC of all library pairs at each q value (fragments, peaks, FRiP, signal-to-noise) |

A TSS matrix is a gzip text file. Line 1 is `@` and a JSON header with the settings (bins, region groups, sample label). Each other line is one gene: six BED columns (chromosome, start, end, gene ID, score, strand), then the 400 bin values. A value is the mean coverage of the bin. `nan` marks a bin past the end of a chromosome. The 600 rows on the KE* scaffolds are not on the 14 chromosomes, and Fig 3A drops them. Read a matrix in Python with `pd.read_csv(path, sep="\t", skiprows=1, header=None)`. Columns 6 to 405 are the bins.

## Gene communities

The gene communities are the communities of the REA clustering of the consensus network of the paper (`front_rea__cons50`).

| Term | Meaning |
|---|---|
| `rea###`, `ml###` | A community. The tables and figures use `rea001` to `rea108`, numbered in decreasing order of size. The clustering files use `ml001` to `ml108`, with the same number |
| Clustered gene | A gene of the network with all three layers (regulation, expression and accessibility). The clustering has 4,619 clustered genes |
| Assigned, unassigned | An assigned (committed) gene is in a community (3,838 genes). An unassigned gene is clustered but in no community. Its label is `ml-NA` in the clustering files and `rea-NA` in table `gene_communities` |
| Support | The mean co-association of a gene with the other genes of its consensus group. A gene with a support below 0.3 is unassigned (support floor). A group with fewer than 10 genes gives no community (size floor) |
| BUD | The curated daughter-cell budding gene set (45 genes) in `data/common/gene_sets.tsv`. The file also holds the curated sets IMC and ROP, which the paper does not use |

In `labels.csv.gz`, `target_ids` is the gene, `cluster_ids` the community and `support` the support. The support of an unassigned gene is 0 in this file. `data/communities/gene_support.csv` gives the support of all 4,619 genes and the reason why a gene is unassigned.

Other files of `data/communities/` (read by the figure panels of stage 18e):

| File | Contents |
|---|---|
| `members_long.csv.gz`, `unassigned_members.csv` | One row per assigned gene (community, name, product description, hyperLOPIT call, support, timing), and the 781 unassigned genes |
| `profiles_long.csv.gz` | The mean and SD of the z-scored expression and accessibility profiles of each community, at 257 times from 0 to 6 h |
| `gene_localization.csv` | The hyperLOPIT call of each network gene with a call row: class, compartment and probability (`joint_prob`). A call counts at a probability of at least 0.99 |
| `fingerprint_extract/` | A small extract of the consensus clustering: the per-layer distances (d_R, d_E, d_A), the fused distance and the co-association for the genes that Fig 3F and `supp_clustering` show, the support of all 4,619 genes, the pairs per 0.02 bin of the four distances, and the scaled profiles of these genes. The full 4,619 x 4,619 matrices are not in the repository. `manifest.json` gives the sha256 of the sources and of each file, and the checks that need the full matrices. Read the `.npy.gz` files with `numpy.load(gzip.open(path))` |
| `rea002_neighborhood/` | Fixed inputs of Fig 4D, from the talk data of a collaborating project: the 176 members of rea002 (community `ml002`) with their hyperLOPIT class (`ml002_nodes.csv`), their REA distances (`ml002_dREA.csv`, 176 x 176), and their WT expression and accessibility profiles (`ml002_E_members.csv`, `ml002_A_members.csv`, min-max scaled per gene, 256 points over 0 to 6 h) |

## Expression profiles and the inputs of Fig 1

| File | Contents |
|---|---|
| `profiles/rnaexpr_scaled_v2_factors.csv.gz` | The wild-type mRNA profiles of the 25 factor genes of `common/factors.csv`. One row per gene (the first column is the gene ID), one column per time point (257 points from 0 to 6 h, the column names are the hours). The rows are copies of the rows of the profile table of the paper (9,185 genes), which the gene communities also use. Fig 1B scales each row again from 0 to 1 |
| `profiles/manifest.json` | The size and sha256 of the full profile table and of the extract |
| `profiles/rnaexpr_scaled_v2.csv.gz`, `profiles/chraccs_scaled_v2.csv.gz` | The full profile tables: scaled expression (9,185 genes) and scaled promoter accessibility (8,761 windows). One row per gene or window (the first column is the ID), one column per time point (257 points from 0 to 6 h). `supp_profiles` B and C read them |
| `scrna/phase_scores/panelC_nodupsPureCCA_v3.npz` | The stored cell-cycle phase scores. `phase_t`: 361 time points from 0 to 6 h. `ref_phase_Y`: the sc-type score of each phase (G1a, G1b, S, M, C) of the RH cells, standardized and fitted along the time with a periodic spline. `ref_n`: the RH cells of the fit. Fig 1A and Fig 2A read it. Open it with `numpy.load(path)` |
| `scrna/umap/fig1f/fig1F_own_wt.csv.gz`, `fig1F_own_kd.csv.gz` | One row per cell of RH (`wt`) and of the AP2XII-8 knockdown (`kd`) with a phase call (the first column is the barcode). `cc_phase` and `time` come from the annotation. `stored_x`, `stored_y`: the UMAP stored in the filtered object. `<setting>_x`, `<setting>_y`: UMAPs of the stored PCA of the library (scanpy, seed 0), for example `pcall_nn15_md0.5` (all 30 PCs, 15 neighbors, min_dist 0.5). Fig 1F draws `stored` and `pcall_nn15_md0.5` |

## Functional annotation

The folder `annotation/` holds outputs of the Functional Annotator (FA) of the paper, variant "final": the R layer has a square-root transform, all 4,619 clustered genes are analysis genes, and the only hand-curated gene set that it tests is BUD. The FA files hold rows for three geometries. The tables use the REA rows only.

| Term | Meaning |
|---|---|
| `model`, `geometry` | The network distance of the calls: `R`, `RE` or `REA`. The gene communities use `REA` |
| `statistic` | `raw_global` (the primary statistic, an AUC of the gene against the members of a term) or `opportunity_balanced` (the same AUC within strata of similar regulatory support, a sensitivity analysis) |
| `catalog` | `curated_go` (696 curated GO terms) or `mj_manual` (the curated set BUD). Table `annotator_calls` gives `mj_manual` as `curated_bud` |
| Call | A term with AUC > 0.5 and q < 0.05 for a gene. A gene keeps at most three calls |
| Gene-level calls | `gene_functional_assignments.csv.gz`: the top three curated GO calls of each gene, with the GO ancestors removed. The compositions and the tightness use them |
| Resolved, unresolved | A resolved gene has at least one gene-level call. An unresolved gene has none |
| Mass | The gene equivalents of a term in a community. Each resolved gene counts as one, split equally across its calls |
| Tightness | The probability that two members of a community get the same call. `community_tightness_null_summary.csv` compares it with 1,000 matched random gene sets |
| `community_id` | The community, `ml###` (as in the clustering files) |

`params.json` of each run gives the settings. `foundation/ontology_closure.parquet` lists the GO ancestors of each GO term. `foundation/catalog_curated_sets.parquet` lists the curated sets (ID, name, namespace), `foundation/catalog_curated_memberships.parquet` their member genes (with the GO descendants), and `foundation/catalog_mj_manual_memberships.parquet` the members of BUD. The 696 tested curated sets are the sets with 5 to 500 of the 4,619 genes. Read the `.parquet` files with `pandas.read_parquet(path)`.

`tightness_null_draws/rhoptry_community_null_draws.csv` holds the tightness of the 1,000 matched random gene sets of rea002 (`ml002`). It is a fixed input: the draws come from the random stream of the Functional Annotator Suite. Their mean and SD equal the stored null summary.

## Regulator similarity

The folder `coregulation/` holds the regulator-similarity outputs of the Functional Annotator Suite, variant "final". Each subfolder has the name of the suite output folder.

| File | Contents |
|---|---|
| `support_adjusted_regulator_similarity_v1/pair_frames.csv.gz` | One row per factor pair and frame: 210 pairs x (24 windows + the frame `all`). Lengths `norm_a`, `norm_b`, `dot`, closeness, the null (`null_mean`, `null_sd`, `null_q99`, `null_max`), `excess_closeness`, `support_residual_excess`, `scoreable` and `active` |
| `support_adjusted_regulator_similarity_v1/integrated.csv.gz` | One row per factor pair over all 24 windows: the count of active windows, the temporal state and `core_member` |
| `support_adjusted_regulator_similarity_v1/method.json`, `params.json` | The rules in words, and the run settings (network, R-layer transform `sqrt`, 1,000 null networks, seed) |
| `integrated_regulator_network_v2_1/pairs.csv.gz` | One row per factor pair (210 pairs of 21 factors): the tier flags of the integrated network, for example `similarity_family` and `core_member` |

| Term | Meaning |
|---|---|
| Pair | Two factors, `pair_id` = `<factor a>__<factor b>` |
| Frame | One window (`frame_id` `t_0.00` to `t_5.75`, `time` in hours, one window every 15 min) or all 24 windows (`frame_id` `all`) |
| Fingerprint | The signed edge weights of one factor in one window, each as sign(w) x sqrt(abs(w)), split into an activation and a repression channel |
| Closeness | 1 - (2/pi) arccos(cos+), with cos+ the non-negative cosine of the two fingerprints. 0 = no shared targets, 1 = identical |
| Scoreable | At least 100 shared accepted cells (`shared_accepted_n`) |
| Null | 1,000 randomizations of the accepted-edge mask per window (Curveball): `null_mean`, `null_sd`, `null_q99`, `null_max` |
| Active | A frame with closeness at or above the null q99, at or above 0.30, at least 0.10 above the null mean and at least 0.02 above the support trend |
| Similarity family | The pairs of `pairs.csv.gz` with `similarity_family`: the pairs that the similarity circles of Fig 3E and Fig 5A can show |

The "sqrt" in `params.json` is the transform of the R layer of the network, not a variant of the annotator.

## Curated inputs

The folder `curated/` holds two fixed inputs of stage 17f. This repository has no upstream analysis for them.

| File | Contents |
|---|---|
| `software_versions.current.tsv` | The software table of the manuscript: Environment and steps, Tool, Version and Reference. A blank first cell continues the group above. The Reference column holds the citation keys of the manuscript, for example `[@pmid:28091601]`. Table `software_versions` writes them as PMID, DOI or URL. A version in brackets, for example `[version]`, is a placeholder that the authors filled in later |
| `sctype_pfal_stage_markers_mca.csv` | One row per stage and marker gene, from differential expression between the annotated stages of the Malaria Cell Atlas. `stage` is the stage (the cnd group), compared with the other cells (the ref group). `pct_expr_*`, `num_expr_*`, `tot_expr_*` and `mean_*` give for each group the fraction of cells that express the gene, their number, the total UMI count and the mean count per expressing cell. `DE` is 1 for a positive marker (higher in the stage) and -1 for a negative marker |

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
| `data/sra/sra_accessions_PRJNA1573244.tsv` | `pandas.read_csv(path, sep="\t", comment="#")`. The `#` lines at the top give the BioProject, a release note and the meaning of the columns. They also name the two runs of the paper that are in BioProject PRJNA1002574 |
| `.parquet` | `pandas.read_parquet(path)` (needs pyarrow, which is in the uv environment) |
| `.narrowPeak` | `pandas.read_csv(path, sep="\t", header=None)`. The file has no header line |
| `.TSS_mtx.gz` | `pandas.read_csv(path, sep="\t", skiprows=1, header=None)`. Line 1 is a JSON header after `@` |
| Other `.csv`, `.tsv` and gzip files | The standard readers. They have no `#` lines |
