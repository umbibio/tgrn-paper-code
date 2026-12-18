# Data guide

This page explains the file names, the key columns and the terms that you meet in `data/` and in the tables. For the list of folders, see the [README](../README.md#what-is-in-the-data).

## Fixed inputs

A fixed input is a processed file that the repository uses as it is. No stage computes it again. The reason is different for each file. For example, the analysis that made it is not in this repository, it was curated by hand, or it comes from an external source. This guide and the README of the stage that reads the file give the reason for each fixed input.

## File names

| Name part | Meaning |
|---|---|
| `<sample>` | A library name. A knockdown library is `<factor>_RH.KD.2h`, for example `AP2XII-8_RH.KD.2h`. The wild-type library is `RH_221220.WT`. Some names end in a date tag, for example `AP2X-7_RH.KD.2h.260110` |
| `filtered10` | The label of the quality-filtered scRNA-seq libraries. They hold the cells with a quality score q > 0.9 (Methods, "Single-cell RNA-seq data processing"), doublets included. `data/scrna/tgrn_scrna.h5ad` holds the cells and counts of the 22 filtered objects (see [below](#the-scrna-seq-object-tgrn_scrnah5ad)). The doublet calls are in `data/scrna/doublets/`. For example, the AP2XII-8 library has 3,503 cells, and its annotation has 3,056 rows (the singlets) |
| `nodupsPureCCA` | The label of the cell-cycle annotation that the paper uses. It covers the singlets only (the doublets are removed): phase, pseudotime and time of each cell |
| `pooled20` | DE pooled over 20 random pseudo-replicate partitions (seeds 0 to 19). See the Methods, "Differential expression within time windows", and [Columns of the pooled DE tables](#columns-of-the-pooled-de-tables) |
| `grid5` | The parameter grid of 630 networks. See the Methods, "Parameter sweep" |
| `cons33`, `cons50`, `cons67` | Consensus networks that keep an edge when at least 33%, 50% or 67% of the 61 front networks carry it. `cons50` is the network of the paper |
| `REA`, `front_rea` | The gene clustering that the paper uses for the gene communities. It combines three layers: regulatory (R), expression (E) and accessibility (A). `front_rea` is the Pareto front of the 630 networks, scored with this clustering |
| `front_r`, `front_re`, `front_inter`, `front_union` | The Pareto fronts scored with the R clustering and with the RE clustering, and the networks on all three fronts (R, RE, REA) or on any of them. Table `consensus_sensitivity` compares their consensus networks |
| `front_<front>__cons<t>` | The consensus network of one front at a support of t%, for example `front_rea__cons50` |
| `ml_r_dtc_eunone_lkaverage_cons`, `ml_re_...`, `ml_rea_...` | The R, RE and REA consensus clusterings of the genes of a consensus network (folder `clusters/`) |

The pooled DE tables have names of the form `<sample>.filtered10.annotations.nodupsPureCCA.de_pooled_time.csv.gz` (or `de_pooled_bulk`). The part `filtered10.annotations.nodupsPureCCA` is the same in all of them. Only the DE tables have this form. The WT library has no DE table.

## The scRNA-seq object `tgrn_scrna.h5ad`

The file `data/scrna/tgrn_scrna.h5ad` (scrna part, about 261 MB) holds the scRNA-seq data of the 22 libraries in one AnnData object: the 21 knockdowns and the RH wild type (WT). It has all 249,877 cells of the quality-filtered libraries (`filtered10`), with their raw counts. `obs` and `obsm` hold the per-cell values of the paper. The table `per_cell_tables` gives most of them too. The doublets are in the file. The column `singlet` flags them.

Open the file in Python with anndata. With `backed="r"`, the counts stay on disk until you select cells:

```python
import anndata as ad

adata = ad.read_h5ad("data/scrna/tgrn_scrna.h5ad", backed="r")
lib = "AP2XII-8_RH.KD.2h"
one = adata[adata.obs["library"] == lib].to_memory()     # the cells of one library
one = one[:, one.varm["in_library"][lib].to_numpy()]    # the genes of the library
```

The file uses gzip compression (level 4, with the HDF5 shuffle filter). All HDF5 readers can read it, also in R. `uns["fields"]` gives the meaning of each field, as in the tables below.

### Cells and genes

- The cells are in library order: `RH_221220.WT` first, then the 21 knockdown libraries by name. In each library, the cells keep the order of the filtered object of the library. The cell names (`obs_names`) are `<library>:<barcode>`, for example `AP2XII-8_RH.KD.2h:AAACGAAGTGCTCCGA-1`.
- The genes (`var_names`) are gene IDs. They are the 8,393 genes of the 22 libraries together. The gene filter of each library kept 7,008 to 8,175 genes, and 6,607 genes are in all 22 libraries. `varm["in_library"]` gives the genes of each library. The genes of a library keep the order of its filtered object.
- When a gene is not in a library, the gene filter of that library removed it. X then holds 0 for the cells of that library, but this 0 is not a measured count. Select the genes of the library before you normalize or compare libraries (see the example above).

### Selections of the paper

| Selection | Cells | Code |
|---|---|---|
| All cells with q > 0.9 | 249,877 | All rows |
| Singlets (the paper removed the doublets) | 211,052 | `adata.obs["singlet"]` |
| Singlets with a phase and a time | 210,838 | `adata.obs["time"].notna()` |
| Cells of the pooled DE and of the networks: singlets with a time error below 0.25 h | 198,284 | `adata.obs["used_in_networks"]` |
| Cells in the shared scVI embedding | 196,368 | `adata.obs["in_shared_space"]` |

For example, `adata[adata.obs["used_in_networks"].to_numpy()].to_memory()` reads the 198,284 cells of the pooled DE (about 2 GB of memory). Select a library first to use less memory.

### Fields

`X` holds the raw UMI counts: cells x genes, a sparse CSR matrix of unsigned 16-bit integers. The file has no layers. The section [Normalized values](#normalized-values) makes the two layers of the filtered objects again.

`obs`, one row per cell. An empty value is NaN (numbers) or a missing category (text).

| Field | Meaning | Units |
|---|---|---|
| `library` | Library name, as in the table `per_cell_tables` | |
| `barcode` | Cell barcode with the -1 suffix, unique within a library | |
| `factor` | Knocked-down factor of the library. `WT` for the wild-type library `RH_221220.WT` | |
| `condition` | `KD` (knockdown) or `WT` (wild type) | |
| `hours_after_induction` | Hours of auxin (IAA) treatment before the cells were collected: 2 for each knockdown, empty for WT | h |
| `sra_library_ID`, `sra_run`, `biosample` | SRA library name, run and BioSample of the raw data of the library (BioProject PRJNA1573244). AP2XII-8 has only a run, SRR25532658 in BioProject PRJNA1002574 | |
| `n_reads` | Reads with the cell barcode in the BAM file of Cell Ranger (BAM-QC) | reads |
| `mean_mapq`, `std_mapq` | Mean and standard deviation of the mapping quality (MAPQ) of the reads of the cell (BAM-QC) | |
| `mean_base_qual`, `std_base_qual` | Mean and standard deviation of the base quality of the reads (BAM-QC) | Phred |
| `mean_clip_frac`, `std_clip_frac` | Mean and standard deviation of the fraction of soft-clipped bases per read (BAM-QC) | fraction |
| `frac_clipped`, `frac_clip5`, `frac_clip3` | Fraction of reads with soft clipping, at the 5' end and at the 3' end (BAM-QC) | fraction |
| `frac_multimapper` | Fraction of multimapping reads (BAM-QC) | fraction |
| `mean_nm` | Mean number of mismatches per read (NM tag, BAM-QC) | mismatches |
| `n_genes_by_counts` | Genes with at least one UMI in the cell (genes of the library) | genes |
| `total_counts` | UMIs of the cell (genes of the library), the row sum of X | UMIs |
| `n_genes` | Genes with at least one UMI in the cell, stored by an earlier step of the processing. It differs from `n_genes_by_counts` in about 3% of the cells | genes |
| `barcode_rank` | Rank of the barcode by UMI count before the quality filter (1 = most UMIs, ties get the mean rank) | rank |
| `qc_score` | Quality score q of the final filter (Methods, "Single-cell RNA-seq data processing"). All cells have q > 0.9 | 0 to 1 |
| `gmm_label` | Component of the Gaussian mixture of the quality prefilter. 0 is the cell component (all cells here) | |
| `selected` | Candidate cell of the prefilter: `gmm_label` 0, more than 100 UMIs and q > 0 (all cells here) | |
| `leiden` | Leiden cluster of the cell within its library. The clusters of two libraries are not related | |
| `qc_lvl` | Quality level: `.9` for q in (0.90, 0.95], `.95` for q in (0.95, 1] | |
| `scrublet_label`, `scDblFinder_label` | Doublet call by Scrublet and by scDblFinder: `singlet` or `doublet` | |
| `scrublet_score`, `scDblFinder_score` | Doublet score from Scrublet and from scDblFinder | 0 to 1 |
| `singlet` | True if Scrublet and scDblFinder both call singlet | |
| `cc_phase` | Cell-cycle phase (G1a, G1b, S, M, C) transferred from the WT reference. Empty for doublets and for singlets without enough reference neighbors | |
| `cc_phase_proportion` | Connectivity-weighted share of the assigned phase among the reference neighbors | 0 to 1 |
| `pseudotime` | Periodic pseudotime | 0 to 1 |
| `pseudotime_error` | Weighted standard error of the pseudotime | |
| `time` | Cell-cycle time | h, 0 to 6 |
| `time_error` | Weighted standard error of the cell-cycle time | h |
| `used_in_networks` | True for a singlet with a time error below 0.25 h: the cells of the pooled DE and of the networks | |
| `in_shared_space` | True if the cell is in the shared scVI embedding of the 22 libraries | |

The columns from `n_reads` to `qc_lvl` are the `obs` columns of the filtered objects, with the same values and types. The doublet calls come from `data/scrna/doublets/`. `cc_phase` to `time_error` come from the annotations in `data/scrna/annotations/` and are empty for doublets.

`obsm`, one row per cell. NaN marks a cell that is not in the shared space.

| Key | Meaning |
|---|---|
| `X_scvi` | The shared scVI embedding of the 22 libraries, 10 dimensions (`data/scrna/embedding/`) |
| `X_umap_shared` | The shared UMAP of the 22 libraries, 2 dimensions (`data/scrna/umap/shared_umap_cells.csv.gz`) |
| `X_umap_library` | The UMAP of the library alone, 2 dimensions, axes arbitrary (`data/scrna/umap/per_library/`), as in the table `per_cell_tables` |
| `X_2Dumap` | The UMAP stored in the filtered object of the library, for all cells. Fig 1F draws it as `stored` |

`var`, one row per gene: the gene ID (`gene_ids`) and the feature type of Cell Ranger (`feature_types`, always `Gene Expression`).

`varm["in_library"]`: a table of genes x libraries. True if the gene is in the filtered object of the library.

`uns`:

| Key | Contents |
|---|---|
| `libraries` | One row per library: factor, condition, hours after induction, SRA accessions, the numbers of cells, genes, singlets, cells of the pooled DE and cells in the shared space, and the name of the filtered object |
| `library_var` | The `var` table of each filtered object (one table per library, its genes only): `n_cells_by_counts`, `mean_counts`, `pct_dropout_by_counts`, `total_counts`, `n_cells`, `mean` and `std`. The gene filter and the scaling of the library computed them. `std` is the scale factor of the normalization |
| `fields` | The meaning and the units of each field |
| `provenance` | The source files with their size and sha256 (the 22 filtered objects and the per-cell files of the core part), the build script and the build date |

### Normalized values

The filtered objects also had two normalized layers, `counts_log1p` and `counts_normt_log1p_scale`. `X` of each filtered object was `counts_normt_log1p_scale`. The file does not store them. This recipe makes them again from the counts, one library at a time:

1. `counts_log1p`: log(1 + count) of each count, in float32.
2. `counts_normt_log1p_scale`: divide the counts of each cell by its `total_counts` / 10,000 and take log(1 + value), in float32. Then divide each gene by its `std` in `uns["library_var"][<library>]` and round to float32. Use the stored `std`. A standard deviation over the cells of the file gives other values. Zero counts stay zero (no centering).

```python
import numpy as np

lib = "AP2XII-8_RH.KD.2h"
one = adata[adata.obs["library"] == lib].to_memory()
one = one[:, one.varm["in_library"][lib].to_numpy()].copy()
counts = one.X.astype(np.float32)            # CSR, cells x genes

log1p = counts.copy()
log1p.data = np.log1p(log1p.data)            # counts_log1p

rows = np.repeat(np.arange(counts.shape[0]), np.diff(counts.indptr))
size = one.obs["total_counts"].to_numpy(np.float32) / np.float32(1e4)
std = one.uns["library_var"][lib]["std"].reindex(one.var_names).to_numpy()
scaled = counts.copy()
scaled.data = np.log1p(counts.data / size[rows])
scaled.data = (scaled.data / std[scaled.indices]).astype(np.float32)   # counts_normt_log1p_scale
```

The recipe gives the layers of the filtered objects bit for bit. This was checked in all 22 libraries.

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
- GO recall: the share of known gene and GO class pairs that the network recovers. See the Methods, "Parameter sweep".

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
| `members_long.csv.gz`, `unassigned_members.csv` | One row per assigned gene (community, name, product description, hyperLOPIT call at a probability of at least 0.5, support, timing), and the 781 unassigned genes |
| `profiles_long.csv.gz` | The mean and SD of the z-scored expression and accessibility profiles of each community, at 257 times from 0 to 6 h |
| `gene_localization.csv` | The hyperLOPIT call of each network gene with a probability of at least 0.5: class, compartment and probability (`joint_prob`, the TAGM-MCMC joint probability). A gene with no row has no call at that level or was not measured. See the thresholds below |
| `fingerprint_extract/` | A small extract of the consensus clustering: the per-layer distances (d_R, d_E, d_A), the fused distance and the co-association for the genes that Fig 3F and `supp_clustering` show, the support of all 4,619 genes, the pairs per 0.02 bin of the four distances, and the scaled profiles of these genes. The full 4,619 x 4,619 matrices are not in the repository. `manifest.json` gives the sha256 of the sources and of each file, and the checks that need the full matrices. Read the `.npy.gz` files with `numpy.load(gzip.open(path))` |
| `rea002_neighborhood/` | Fixed inputs of Fig 4D. A collaborating team (the team of Fig 7) made these tables for a talk, from the gene communities and the WT profiles of this paper: the 176 members of rea002 (community `ml002`) with their hyperLOPIT class (`ml002_nodes.csv`: the class of a call at a probability of at least 0.99, `unknown` for a lower probability, or `not detected`), their REA distances (`ml002_dREA.csv`, 176 x 176), and their WT expression and accessibility profiles (`ml002_E_members.csv`, `ml002_A_members.csv`, min-max scaled per gene, 256 points over 0 to 6 h) |

The paper uses two thresholds of the hyperLOPIT probability:

- At least 0.5: the enrichment tests of the communities (`communities_localization.csv`, table `community_hyperlopit`), the gray block of Fig 4A and the hyperLOPIT squares of the Fig 4B cards. These tests count all rows of `gene_localization.csv`.
- At least 0.99: the hyperLOPIT classes of Fig 4D (from `ml002_nodes.csv`), and the counts of hyperLOPIT calls per card that stage 18e makes for Fig 4B. The cards do not show these counts.

## Expression profiles and the inputs of Fig 1

The profile tables, the phase scores and the UMAPs of Fig 1F are [fixed inputs](#fixed-inputs). This repository does not run the steps that made them: the imputation and the spline fits of the profiles, the scoring of the phases and the UMAP runs.

| File | Contents |
|---|---|
| `profiles/rnaexpr_scaled_v2_factors.csv.gz` | The wild-type mRNA profiles of the 25 factor genes of `common/factors.csv`. One row per gene (the first column is the gene ID), one column per time point (257 points from 0 to 6 h, the column names are the hours). The rows are copies of the rows of the profile table of the paper (9,185 genes), which the gene communities also use. Fig 1B scales each row again from 0 to 1 |
| `profiles/manifest.json` | The size and sha256 of the full profile table and of the extract |
| `profiles/rnaexpr_scaled_v2.csv.gz`, `profiles/chraccs_scaled_v2.csv.gz` | The full profile tables: scaled expression (9,185 genes) and scaled promoter accessibility (8,761 windows). One row per gene or window (the first column is the ID), one column per time point (257 points from 0 to 6 h). `supp_profiles` B and C read them |
| `scrna/phase_scores/panelC_nodupsPureCCA_v3.npz` | The stored cell-cycle phase scores. `phase_t`: 361 time points from 0 to 6 h. `ref_phase_Y`: the sc-type score of each phase (G1a, G1b, S, M, C) of the RH cells, standardized and fitted along the time with a periodic spline. `ref_n`: the RH cells of the fit. Fig 1A and Fig 2A read it. Open it with `numpy.load(path)` |
| `scrna/umap/fig1f/fig1F_own_wt.csv.gz`, `fig1F_own_kd.csv.gz` | One row per cell of RH (`wt`) and of the AP2XII-8 knockdown (`kd`) with a phase call (the first column is the barcode). `cc_phase` and `time` come from the annotation. `stored_x`, `stored_y`: the UMAP stored in the filtered object. `<setting>_x`, `<setting>_y`: UMAPs of the stored PCA of the library (scanpy, seed 0), for example `pcall_nn15_md0.5` (all 30 PCs, 15 neighbors, min_dist 0.5). Fig 1F draws `stored` and `pcall_nn15_md0.5` |

## Functional annotation

The folder `annotation/` holds outputs of the Functional Annotator (FA) of the paper, variant "final". The FA Suite has two variants with the square-root transform of the R layer:

- "final", the variant of the paper: all 4,619 clustered genes are analysis genes, and BUD is the only hand-curated gene set that it tests.
- "sqrt", an earlier variant: it held out 5 validation genes (4,614 analysis genes) and tested the hand-curated sets BUD, IMC and ROP.

The square-root transform is a setting of the network distance (`r_layer_transform` in `params.json`). It is not what makes a variant "final". In `params.json` of the variant "final", `holdout` is `include` (no held-out genes) and `mj_manual_sets` is `["BUD"]`. The FA files hold rows for three geometries. The tables use the REA rows only.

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

The folder `coregulation/` holds the regulator-similarity outputs of the Functional Annotator (FA) Suite, variant "final" (see [Functional annotation](#functional-annotation)). Each subfolder has the name of the suite output folder.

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

The value `sqrt` in `params.json` is the transform of the R layer of the network (sign(w) x sqrt(abs(w)), as in the fingerprint). It is the same in the variants "final" and "sqrt". The variant "final" differs from "sqrt" only in the analysis genes and the curated sets (see [Functional annotation](#functional-annotation)).

## Curated inputs

The folder `curated/` holds two fixed inputs of stage 17f. This repository has no upstream analysis for them.

| File | Contents |
|---|---|
| `software_versions.current.tsv` | The software table of the manuscript: Environment and steps, Tool, Version and Reference. An empty value in the first column continues the group above. The Reference column holds the citation keys of the manuscript, for example `[@pmid:28091601]`. Table `software_versions` writes them as PMID, DOI or URL. A version in brackets, for example `[version]`, is a placeholder that the authors filled in later |
| `sctype_pfal_stage_markers_mca.csv` | One row per stage and marker gene, from differential expression between the annotated stages of the Malaria Cell Atlas. `stage` is the stage (the cnd group), compared with the other cells (the ref group). `pct_expr_*`, `num_expr_*`, `tot_expr_*` and `mean_*` give for each group the fraction of cells that express the gene, their number, the total UMI count and the mean count per expressing cell. `DE` is 1 for a positive marker (higher in the stage) and -1 for a negative marker |

## Columns of the pooled DE tables

The tables in `data/de/pooled20/` have one row per gene and contrast. The time tables have 24 window contrasts. The bulk tables have one contrast over all cells. The contrast is KD minus WT. A positive `Qbar` means higher expression in the knockdown.

### How the tables were made

Each knockdown library and the WT library are one sample each. For each contrast, the cells of each arm (KD and WT) were split at random into 5 pseudo-replicates, and the counts of each pseudo-replicate were added. limma-voom fitted these pseudo-replicates (`replicas_per_group=5`). The random split was done 20 times, with seeds 0 to 19. Each seed gives one estimate of each gene. Rubin's rules pool the 20 estimates, as 20 imputations of the split. The pooled t statistic uses the Barnard-Rubin degrees of freedom. These are smaller when the estimates of the seeds differ more. See the Methods, "Differential expression within time windows".

### Preamble

Each table starts with `#` lines:

| Term | Meaning |
|---|---|
| `sample`, `de_version`, `kind` | The KD library, the label of the cell-cycle annotation, and `time` or `bulk` |
| `pooling=rubin` | The 20 seeds are pooled with Rubin's rules |
| `m=20`, `m_min=20`, `seeds` | The number of seeds, the smallest number of seeds in which a gene must be tested, and the seeds |
| `variant=intersection` | Only the genes that were tested in all 20 seeds are kept. The expression filter runs on each fit, so a gene can be tested in some seeds only |
| `replicas_per_group=5`, `min_cells_per_group=1` | The number of pseudo-replicates of each arm in each contrast, and the smallest number of cells of a group |
| Contrast cell | One contrast of one table: one window, or the bulk contrast. It is one value of the column `contrast`. The term is not a biological cell. The Benjamini-Hochberg adjustment runs over the genes of one contrast cell. The line "cells not re-adjusted" means that no adjustment runs across contrasts |
| `code_hash`, `inputs` | The code and the input files of the original run (short hashes) |

### Columns

Rubin's notation: B is `V_between`, T is `V_total`, W is `V_within` and m is `m_g`.

| Column | Meaning |
|---|---|
| `sample` | The KD library |
| `interval` | The contrast label of a window (the same as `contrast`), or `bulk` |
| `contrast` | The contrast cell: `interval_<set>:<start>m_to_<end>m\|KD_vs_WT` for a window, `KD_vs_WT` for bulk (see below) |
| `gene_ids` | The gene ID |
| `m_g` | The number of seeds in which the gene was tested (20 in all rows) |
| `Qbar` | The pooled log2 fold change: the mean of the log2 fold changes of the seeds |
| `V_within` | W: the mean over the seeds of the squared standard error of the log2 fold change. The standard error of a seed is the log2 fold change divided by the moderated t |
| `V_between` | B: the variance of the log2 fold change over the seeds (denominator m - 1) |
| `df_com` | The degrees of freedom of one fit (limma residual df + prior df), mean over the seeds |
| `df_com_min`, `df_com_max` | The smallest and the largest `df_com` of the seeds |
| `n_t_zero_dropped` | The number of seeds with t = 0 for the gene. These seeds give no standard error, so the pooling drops them (0 in all rows) |
| `V_total` | T = W + (1 + 1/m) B, the total variance |
| `t_pooled` | The pooled t statistic, `Qbar` divided by the square root of `V_total` |
| `V_riv` | r = (1 + 1/m) B / W, the relative increase of the variance from the differences between seeds |
| `df_old` | (m - 1) (1 + 1/r)^2, the degrees of freedom of Rubin (1987) |
| `df_obs` | df_com (df_com + 1) / (df_com + 3) / (1 + r), the degrees of freedom of the observed data |
| `df_BR` | The Barnard-Rubin degrees of freedom of the t distribution: df_old df_obs / (df_old + df_obs) |
| `V_between_frac` | B / T: the share of `V_total` that comes from the differences between seeds |
| `p` | The two-sided P value of `t_pooled` with `df_BR` degrees of freedom |
| `p_adj` | The Benjamini-Hochberg adjustment of `p` over the genes of one contrast cell |
| `V_between_zero_guard` | True when B = 0. Then `df_BR` is set to `df_com` (False in all rows) |
| `m_lt_expected` | True when the gene was tested in fewer than 20 seeds (False in all rows) |
| `p_adj_note` | Always `ranking_stability_score__NOT_a_calibrated_condition_level_p`: a short form of the note under the table |
| `pct_expr_cnd`, `pct_expr_ref` | The fraction of KD cells and of WT cells in the contrast with a count above 0 for the gene |
| `num_expr_cnd`, `num_expr_ref` | The number of KD cells and of WT cells in the contrast with a count above 0 |
| `tot_expr_cnd`, `tot_expr_ref` | The total count of the gene in the KD cells and in the WT cells of the contrast |
| `mean_cnd`, `mean_ref` | The mean count in the cells that express the gene: `tot_expr` / `num_expr` |

The contrast label gives the window in minutes on the 0 to 360 min cycle. The center of the window in hours is ((start + 30) mod 360) / 60. For example, `interval_1:000m_to_060m|KD_vs_WT` is the window with its center at 0.5 h. A window can wrap past 360 min: `interval_4:345m_to_045m|KD_vs_WT` runs from 345 min to 45 min of the next cycle, and its center is 0.25 h. `<set>` is the window set (1 to 4). The table `de_windows` lists the 24 windows with their set, start, end, center and phase.

A gene is a DE gene in a contrast when `p_adj` < 0.05 and the absolute `Qbar` is above 1. Its detection fraction must also be above 0.05. The detection fraction is the larger of `pct_expr_cnd` and `pct_expr_ref`.

The table `de_summary` gives the median of `V_between_frac` over the genes as "Median B/T", for the bulk contrast and for the windows.

The P values rank the genes. They are not calibrated P values, because the pseudo-replicates are random partitions of the cells of one library. They overstate significance between conditions. The preamble of each table states this.

## Open the files

| Files | How to open |
|---|---|
| `.h5ad` | `anndata.read_h5ad(path, backed="r")` in Python. See [The scRNA-seq object](#the-scrna-seq-object-tgrn_scrnah5ad) |
| DE tables (`.csv.gz`) | `pandas.read_csv(path, comment="#")` or `read.csv(path, comment.char="#")` in R. The `#` lines at the top are a preamble |
| TSV files written by the stages, and the TSV copies in `data/reference/` | `pandas.read_csv(path, sep="\t", comment="#")` or `read.delim(path, comment.char="#")`. The `#` lines hold the text of the `Info` sheet |
| `.xlsx` workbooks | Any spreadsheet program. The sheet `Info` comes first and describes each sheet and column |
| `data/sra/sra_accessions_PRJNA1573244.tsv` | `pandas.read_csv(path, sep="\t", comment="#")`. The `#` lines at the top give the BioProject, a release note and the meaning of the columns. They also name the two runs of the paper that are in BioProject PRJNA1002574 |
| `.parquet` | `pandas.read_parquet(path)` (needs pyarrow, which is in the uv environment) |
| `.narrowPeak` | `pandas.read_csv(path, sep="\t", header=None)`. The file has no header line |
| `.TSS_mtx.gz` | `pandas.read_csv(path, sep="\t", skiprows=1, header=None)`. Line 1 is a JSON header after `@` |
| Other `.csv`, `.tsv` and gzip files | The standard readers. They have no `#` lines |
