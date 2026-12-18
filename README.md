# tgrn-paper-code

Code and processed data for the paper on a time-course single-cell RNA-seq study of 21 transcription-factor knockdowns in *Toxoplasma gondii*. The paper also covers CUT&RUN, gene regulatory networks over the cell cycle, consensus networks and gene communities.

To cite the paper, see [Cite and license](#cite-and-license).

Use this repository to:

- **Explore the data.** The data hold the filtered scRNA-seq data of the 22 libraries in one file, the pooled differential expression (DE) tables and the networks. They also hold the CUT&RUN peak-gene table of the 21 factors at q = 0.075, the peak-calling QC tables, the peak files of the 21 factors and their CUT&RUN signal around the transcription start sites (TSS matrices). The published workbooks of the 24 tables that the stages rebuild are also in the data. You can open most of the files without running any code.
- **Reproduce the paper.** Each stage rebuilds supplementary tables, figure source data or numbers of the paper from the data. A check script then compares the result with the published values and prints `PASS` when they match.

The repository starts from processed files. It does not rerun read alignment and the earliest processing steps. A second repository, `tgrn-full-code`, will run the full analysis from the earliest inputs.

Source: https://github.com/umbibio/tgrn-paper-code

## What you can reproduce

Tables are named by their key. The key is the file name of the workbook, `data/reference/<key>.xlsx`. Each stage folder has a `run.py` that builds the results and a `verify.py` that checks them. To check a result, run the command of the table below with `verify.py` in place of `run.py`.

| Paper item | Folder | Command | Time | Needs |
|---|---|---|---|---|
| Table `rea_pareto_front` (the 630 networks of the parameter grid with a Pareto-front flag), and the source data of Fig 3C | `stages/11_pareto_front` | `uv run python stages/11_pareto_front/run.py` | 1 second | core |
| Tables `de_windows`, `pooled_de_files`, `de_summary`, `consensus_edges` and `binding_response` (DE windows, pooled DE files, DE summary per factor, consensus network edges, overlap of CUT&RUN targets with DE genes) | `stages/17a_tables_bundled` | `uv run python stages/17a_tables_bundled/run.py` | 30 seconds | core |
| Tables `cutrun_samples`, `cutrun_not_selected` and `cutrun_selection_check` (the CUT&RUN libraries of the network, the libraries not selected, and the selection check) | `stages/17b_tables_cutrun` | `uv run python stages/17b_tables_cutrun/run.py` | 1 second | core |
| Tables `scrna_qc_summary`, `scrna_filter_parameters` and `per_cell_tables` (scRNA-seq quality control of the 22 libraries) | `stages/17c_tables_scrna` | `uv run python stages/17c_tables_scrna/run.py` | 90 seconds | core |
| Source data of the Supplementary Methods panels on network construction, parameter sweep, Pareto front and consensus network. Run stage 11 first | `stages/18a_seminar_grn_caches` | `uv run python stages/18a_seminar_grn_caches/run.py` | 1 minute | core, stage 11 |
| Tables `consensus_sensitivity`, `gene_communities`, `community_go`, `community_hyperlopit`, `community_regulators` and `budding_gene_set` (consensus networks of five fronts, gene communities, GO, hyperLOPIT and regulator enrichment of the communities, curated budding gene set). Run stages 11 and 18a first | `stages/17d_tables_communities` | `uv run python stages/17d_tables_communities/run.py` | 5 seconds | core, stage 18a |
| Tables `annotator_calls`, `community_compositions` and `community_summaries` (calls of the Functional Annotator, functional composition and annotation enrichment of the communities, community tightness summaries) | `stages/17e_tables_annotation` | `uv run python stages/17e_tables_annotation/run.py` | 10 seconds | core |
| Tables `software_versions`, `pf_stage_markers` and `sequencing_accessions` (software and versions, *P. falciparum* stage markers, sequencing libraries and accessions). The first two come from fixed inputs, curated by hand or external. Run stages 11, 17a to 17e and 18a first | `stages/17f_tables_curated` | `uv run python stages/17f_tables_curated/run.py` | 10 seconds | core, stages 11 and 17a to 17e |
| Fig 1G, 1H, 2A, 2B, 3C and 3D: the panels (PDF and PNG) and their plotted values (TSV). Run stage 11 first | `stages/18c_figure_panels_main` | `uv run python stages/18c_figure_panels_main/run.py` | 5 minutes | core, stage 11, Chrome |
| Supplementary Methods figures `supp_window_de` (Time-course DE windows), `supp_cutrun_edges` (CUT&RUN edges) and `supp_sweep_consensus` (Parameter sweep, Pareto front and consensus network): the data panels (PDF and PNG) and their plotted values (TSV). Run stages 11, 17b and 18a first | `stages/18d_figure_panels_methods` | `uv run python stages/18d_figure_panels_methods/run.py` | 20 seconds | core, stages 11, 17b and 18a |
| Fig 3E, 3F, 4A to 4D, 4F, 4H and 5A, and the Supplementary Methods figures `supp_clustering` (Clustering), `supp_annotator` (Functional annotator, panels D and E) and `supp_regulator_similarity` (Regulator similarity): the data panels (PDF and PNG) and their plotted values (TSV and figure JSON). Run stage 17e first | `stages/18e_figure_panels_communities` | `uv run python stages/18e_figure_panels_communities/run.py` | 30 seconds | core, stage 17e, Chrome |
| Fig 1A (wild-type cell-cycle phase scores), Fig 1B (mRNA profiles of the 21 factors) and the UMAP elements of Fig 1F (wild-type and AP2XII-8 knockdown cells by phase): the panels (PDF and PNG) and their plotted values (TSV and figure JSON) | `stages/18g_figure_panels_profiles` | `uv run python stages/18g_figure_panels_profiles/run.py` | 25 seconds | core, Chrome |
| Supplementary Methods figures `supp_scrna_qc` (Single-cell RNA-seq processing), `supp_clock` (Cell-cycle clock), `supp_density` (Cell-cycle density and deviation from WT) and `supp_profiles` (Expression and accessibility profiles): the data panels (PDF and PNG) and their plotted values (TSV and figure JSON). Run stage 17c first | `stages/18h_figure_panels_scrna` | `uv run python stages/18h_figure_panels_scrna/run.py` | 35 seconds | core, stage 17c, Chrome |
| Fig 3A (CUT&RUN signal around the TSS of the 21 factors) and the CUT&RUN peaks and target genes per factor (a panel of an earlier layout of Fig 3, not placed in the manuscript version 8): the panels (PDF and PNG) and their plotted values (TSV and figure JSON) | `stages/18f_figure_panels_cutrun` | `uv run python stages/18f_figure_panels_cutrun/run.py` | 10 seconds | core, Chrome |
| The 42 pooled DE tables (24 time windows and bulk, for each of the 21 knockdowns) | `stages/05_pooled_de` | `uv run python stages/05_pooled_de/run.py` | 70 minutes | core, scrna, R |
| Source data of the Supplementary Methods panels on time-course DE (per-seed DE of AP2XII-8) | `stages/18b_de_perseed_ap2xii8` | `uv run python stages/18b_de_perseed_ap2xii8/run.py` | 4 minutes | core, scrna, R |

The Time column is for `run.py`. The check takes less than a minute, except for stage 17c (about 2.5 minutes).

"core" and "scrna" are the two parts of the data (see [Get the data](#get-the-data)). "R" means R with limma and edgeR (see [Run](#run)). "Chrome" means a Chrome browser for the image export (see [Run](#run)).

Stages 18c to 18h draw the data panels only. The page layout of the figures is not in this repository. The other tables are not covered yet. They are planned. The supplementary figures that are not in a stage are drawings, experimental figures or figures of the collaborating teams, except two panels of `supp_sweep_consensus` (see [stage 18d](stages/18d_figure_panels_methods/README.md)). The other main-figure panels are drawings, microscopy images or figures of the collaborating teams. The folder [`stages/`](stages/README.md) lists the ready stages and the planned ones.

## Get the data

The data are not in git. They are in two bundle files on Zenodo.

Zenodo DOI: to be added.

| Part | Needed for | Bundle file | Download | On disk |
|---|---|---|---|---|
| `core` (required) | All stages. It holds 775 files | `tgrn-paper-code-data-core-7f627519.tar.gz` | about 1.27 GB (estimate) | 1.41 GB |
| `scrna` (optional) | Stages 05 and 18b only. It holds one file, `scrna/tgrn_scrna.h5ad`: the counts and the per-cell values of the 22 filtered scRNA-seq libraries | `tgrn-paper-code-data-scrna-bb601333.tar.gz` | about 0.23 GB (estimate) | 0.26 GB |

The bundles of this version are not packed yet. Their download sizes are estimates.

Take only the core bundle if you want the tables, the Pareto front and the figure panels. Add the scrna bundle to explore the single-cell counts or to rerun stages 05 and 18b.

1. Make the folder `bundles/` in the root of the repository. It is not in git. Download the bundle files into it.
2. Fill `data/` from the bundles:

   ```bash
   python3 scripts/inputs.py deploy
   ```

   This command needs only Python 3.12 or later. It checks the size and sha256 of each file. If a check fails, it changes nothing in `data/`.

3. Check `data/` at any time:

   ```bash
   python3 scripts/inputs.py check
   ```

To print the bundle names that this version of the repository needs, run `python3 scripts/inputs.py id`.

The `deploy` command can also download the bundles. Copy `.env.example` to `.env` and set `TGRN_PAPER_DATA_URL` to the base URL of the files of the Zenodo record. The variable is empty until the record exists. With no argument, `deploy` downloads only the core bundle. To download the scrna bundle, run `python3 scripts/inputs.py deploy scrna`.

## What is in the data

Each folder below is in `data/`. The [data guide](docs/DATA.md) explains the file names, the key columns and the terms of the tables.

| Folder | Contents | Part |
|---|---|---|
| `scrna/tgrn_scrna.h5ad` | One AnnData file with the 249,877 cells of the 22 filtered scRNA-seq libraries: 21 knockdowns and the RH wild type (WT). It holds the raw counts, and per cell the library, the QC values, the doublet calls, the phase and time, the flags of the paper and the embeddings. The doublets are in the file. The [data guide](docs/DATA.md#the-scrna-seq-object-tgrn_scrnah5ad) describes each field and the normalization | scrna |
| `scrna/annotations` | Per cell (singlets only): cell-cycle phase, pseudotime, time in hours and time error | core |
| `scrna/embedding` | Per cell: the shared scVI embedding of the 22 samples (10 dimensions). A fixed input of Fig 2A | core |
| `scrna/phase_scores` | Stored arrays of Fig 1A and 2A: the cell-cycle phase scores of RH and of each knockdown (a fixed input), and the arrays that stage 18c compares | core |
| `scrna/h5ad_extract` | Small extract of the filtered objects (obs columns and gene-count values). Stage 17c reads it in place of `scrna/tgrn_scrna.h5ad` | core |
| `scrna/doublets`, `umap`, `cellranger`, `processing` | Doublet calls, UMAP coordinates, Cell Ranger metrics, per-cell alignment QC and filter summaries. `umap/fig1f` holds the UMAPs of the Fig 1F elements (a fixed input) | core |
| `profiles` | The scaled wild-type expression and accessibility profiles of the paper (`rnaexpr_scaled_v2.csv.gz`, 9,185 genes, and `chraccs_scaled_v2.csv.gz`, 8,761 promoter windows, 257 time points from 0 to 6 h), and an extract with the 25 factor genes of `common/factors.csv`. Fixed inputs of Fig 1B and of `supp_profiles` | core |
| `de/pooled20` | The 42 pooled DE tables: for each knockdown, 24 time windows and bulk | core |
| `de/pooled20_runs` | The 21 run records of the pooled DE (cells, seeds, row counts) | core |
| `cnr` | The CUT&RUN peak-gene table of the 21 factors at q = 0.075, the peak-calling QC tables, library metadata, FastQC reports, promoter windows, the peak files of the 21 factors at q = 0.075 and their TSS matrices (signal from 2 kb upstream to 2 kb downstream of each TSS) | core |
| `grid5` | The parameter grid (630 networks): score tables and the network files of 76 networks | core |
| `fronts` | The member networks of the five Pareto fronts: `front_rea.txt` (the 61 networks of the front of the paper), `front_r.txt`, `front_re.txt`, `front_inter.txt` and `front_union.txt` | core |
| `consensus` | The consensus networks of the REA front at 33%, 50% and 67% support. The 50% network is the network of the paper. The support tables of the five fronts, the gene clusterings of the 15 consensus networks and the GO enrichment tests of the communities of the paper network | core |
| `communities` | The gene communities of the paper network: per-community values, members and mean profiles, the status of each clustered gene, the hyperLOPIT and regulator enrichment tests, a small extract of the clustering matrices, and the fixed inputs of Fig 4D | core |
| `annotation` | The functional annotation of the genes and the communities (variant "final" of the analysis): the calls of the Functional Annotator, the gene-level calls, the community compositions, the tightness summaries with their matched null, the run settings and the GO ancestor closure | core |
| `coregulation` | The regulator-similarity outputs of the Functional Annotator Suite (variant "final"): closeness of each factor pair in each window, its null and call, and the pairs of the integrated network | core |
| `curated` | Fixed inputs with no upstream analysis in this repository: the software table of the manuscript (`software_versions.current.tsv`, curated by hand) and the *P. falciparum* stage-marker list from the Malaria Cell Atlas (`sctype_pfal_stage_markers_mca.csv`, external) | core |
| `supp_figures` | Fixed inputs of the single-cell Supplementary Methods figures (stage 18h), one folder per figure: extracts of the work tables of the original figure builds (QC barcodes, clock rerun, label transfer to scATAC-seq, UMI profiles), each with a `manifest.json` of its sources | core |
| `common` | `factors.csv` (25 factors with their gene IDs and aliases, including the 21 knockdown factors), `genes.tsv.gz` (gene annotation) and `gene_sets.tsv` (curated gene sets, of which the paper uses the budding set BUD) | core |
| `reference` | The published workbooks (`.xlsx`) of the 24 tables that the stages rebuild. TSV copies of the tables of stages 17b and 17c only. The data of the published main-figure panels (folder `figures`, with the panel images and the figure JSON of the plotly panels), the panel data of the Supplementary Methods figure builds (one subfolder of `figures` per build) and the Fig 3C data. The stored source data of the Supplementary Methods panels (folder `seminar`). Open the `.xlsx` files in a spreadsheet program. The `verify.py` scripts compare with these files | core |
| `sra` | Table of the SRA accessions | core |

### Open the data

In Python (`uv run python`):

```python
import anndata as ad
import pandas as pd

# The scRNA-seq data of the 22 libraries. backed="r" keeps the counts on disk until you select cells
adata = ad.read_h5ad("data/scrna/tgrn_scrna.h5ad", backed="r")

# One library: its cells, then its genes. X holds the raw counts
lib = "AP2XII-8_RH.KD.2h"
kd = adata[adata.obs["library"] == lib].to_memory()
kd = kd[:, kd.varm["in_library"][lib].to_numpy()]

# Remove the doublets, as the paper did
singlets = kd[kd.obs["singlet"]]
# The singlets with a phase and a time
timed = kd[kd.obs["time"].notna()]
# The cells of the pooled DE and the networks: singlets with a time error below 0.25 h
de_cells = kd[kd.obs["used_in_networks"]]

# Pooled DE table. The file starts with lines that begin with "#"
de = pd.read_csv("data/de/pooled20/AP2XII-8_RH.KD.2h.filtered10.annotations.nodupsPureCCA.de_pooled_time.csv.gz", comment="#")
```

In R:

```r
de <- read.csv("data/de/pooled20/AP2XII-8_RH.KD.2h.filtered10.annotations.nodupsPureCCA.de_pooled_time.csv.gz", comment.char = "#")
```

The DE tables start with a preamble of `#` lines. Use `comment="#"` in pandas and `comment.char="#"` in R. The TSV files that the stages write have the same form: the text of the `Info` sheet is in `#` lines above the table. Read them with `pd.read_csv(path, sep="\t", comment="#")` or `read.delim(path, comment.char="#")`.

## Run

Requirements:

- Linux or macOS.
- [uv](https://docs.astral.sh/uv/). It installs Python 3.14 and the packages.
- For stages 18c, 18e, 18f, 18g and 18h only: Chrome, for the image export (kaleido starts it headless). If kaleido does not find Chrome, run `uv run kaleido_get_chrome`. Without Chrome, `run.py --no-images` writes the TSV (and JSON) files only.
- For stages 05 and 18b only: R with the Bioconductor packages limma and edgeR. In R, run:

  ```r
  install.packages("BiocManager")
  BiocManager::install(c("limma", "edgeR"))
  ```

  The stages call `Rscript` from your `PATH`. To use another executable, set `RSCRIPT`.

Steps:

1. Install the environment: `uv sync`.
2. [Get the data](#get-the-data).
3. Run a stage and then its check. For example, for stage 11:

   ```bash
   uv run python stages/11_pareto_front/run.py
   uv run python stages/11_pareto_front/verify.py
   ```

   The check prints `PASS` on its last line when the results match the published values. The results are in `outputs/<folder>/`.

To run every stage that needs only the core part (about 15 minutes):

```bash
for s in 11_pareto_front 17a_tables_bundled 17b_tables_cutrun 17c_tables_scrna 18a_seminar_grn_caches 17d_tables_communities 17e_tables_annotation 17f_tables_curated 18c_figure_panels_main 18d_figure_panels_methods 18e_figure_panels_communities 18f_figure_panels_cutrun 18g_figure_panels_profiles 18h_figure_panels_scrna; do
  uv run python stages/$s/run.py && uv run python stages/$s/verify.py || break
done
```

Stage 18a reads a result of stage 11, and stage 17d reads a result of stage 18a. Run them in this order: 11, 18a, 17d. Stage 17f reads the tables of stages 11 and 17a to 17e. Run it after them. Stage 18c reads a result of stage 11. Stage 18d reads results of stages 11, 17b and 18a. Stage 18e reads a result of stage 17e. Stage 18h reads results of stage 17c. The stages do not depend on each other otherwise.

Resources:

- Disk: 1.41 GB for the core part, 0.26 GB more for the scrna part, and about 0.7 GB for all outputs. You can delete the bundle files after `deploy`.
- Memory: about 2.4 GB at most (stage 18a). A laptop with 8 GB is enough.
- Time: about 15 minutes for the stages without R. Stages 05 and 18b add about 75 minutes together.

Folders:

| Folder | Contents |
|---|---|
| `stages/` | One folder per stage, with `run.py`, `verify.py` and a `README.md` |
| `data/` | The data from the bundles |
| `outputs/` | Results of the stages |
| `src/tgrn_paper/` | Code that more than one stage uses |

## Tests

```bash
uv run python -m unittest discover -s tests
```

The test of a stage runs the stage and its check. It is skipped when the data of the stage or R are missing. The test of stage 18c is also skipped when kaleido cannot start Chrome. The tests of stages 18e, 18f, 18g and 18h then run with `--no-images`. The test of stage 05 runs one factor and takes about 4 minutes. Set `TGRN_TEST_FULL=1` to run all 21 factors (about 1.5 hours).

## Raw data and related resources

- BioProject [PRJNA1573244](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1573244) holds the new sequencing data of the paper. `data/sra/sra_accessions_PRJNA1573244.tsv` lists the library names and accessions.
- BioProject [PRJNA1002574](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1002574) holds data that were published before: the AP2XII-8 scRNA-seq run SRR25532658 and the IgG CUT&RUN control SRR25532654.
- Processed data bundles: the Zenodo record (see [Get the data](#get-the-data)).
- Full analysis from the earliest inputs: the repository `tgrn-full-code` (planned).

## Cite and license

Citation: to be added.

The code is licensed under GPL-3.0-or-later (see `LICENSE`). The file `src/tgrn_paper/NOTICE` gives the origin and the license of code that comes from other projects.

Data availability: the processed data are in the Zenodo bundles (see [Get the data](#get-the-data)). The raw sequencing data are in the BioProjects above.

## For maintainers

Input bundles, manifests, releases and the roadmap are in [docs/MAINTAINERS.md](docs/MAINTAINERS.md). Notes on each stage are in `stages/<folder>/NOTES.md`.
