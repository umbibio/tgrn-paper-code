# tgrn-paper-code

Code and processed data for the paper on a time-course single-cell RNA-seq study of 21 transcription-factor knockdowns in *Toxoplasma gondii*. The paper also covers CUT&RUN, gene regulatory networks over the cell cycle, consensus networks and gene communities.

Source: https://github.com/umbibio/tgrn-paper-code

## Start here

- **Find a figure or table of the paper.** Look it up by its title in [Paper items](#paper-items). Each row gives the stage folder and the command that rebuilds it.
- **Open the data.** [Get the data](#get-the-data), then follow [Open the data](#open-the-data). Most files open without running any code.
- **Rerun and check.** Follow [Run](#run). Each stage has a check that prints `PASS` when its results match the published values.

The repository starts from processed files. It does not rerun read alignment and the earliest processing steps. Some processed files are [fixed inputs](docs/DATA.md#fixed-inputs): the repository uses them as they are. A second repository, `tgrn-full-code`, will run the full analysis from the earliest inputs.

## Paper items

Each stage folder has a `run.py` that builds the results in `outputs/<folder>/` and a `verify.py` that checks them. To check a result, run the command of the row with `verify.py` in place of `run.py`. Some stages read the results of other stages. The README of each stage says which. [Run all stages](#run-all-stages) runs them in a working order. The time and the needs of each stage are in [`stages/README.md`](stages/README.md).

The stages draw the data panels of the figures. Each panel comes as PDF and PNG, with its plotted values as TSV. The page layout of the figures is not in this repository.

### Main figures

The panel letters follow version 8 of the manuscript.

| Figure | Panels built | Panels not in this repository | Stage folder | Command |
|---|---|---|---|---|
| Fig 1. Experimental strategy and characterization of 21 *T. gondii* regulators | A, B and the UMAP plots of F (stage 18g). G and H (stage 18c) | C, D and E: plaque assays, fitness scores, protein IFA and division phenotypes of the experimental team. The drawings in A and F | [`stages/18g_figure_panels_profiles`](stages/18g_figure_panels_profiles/README.md), [`stages/18c_figure_panels_main`](stages/18c_figure_panels_main/README.md) | `uv run python stages/18g_figure_panels_profiles/run.py`<br>`uv run python stages/18c_figure_panels_main/run.py` |
| Fig 2. Transcriptional responses and cell-cycle distributions after factor depletion | A and B | None | [`stages/18c_figure_panels_main`](stages/18c_figure_panels_main/README.md) | `uv run python stages/18c_figure_panels_main/run.py` |
| Fig 3. Construction of a time-resolved consensus regulatory map | A (stage 18f). C and D (stage 18c). E and F (stage 18e) | B: a drawn flow diagram | [`stages/18f_figure_panels_cutrun`](stages/18f_figure_panels_cutrun/README.md), [`stages/18c_figure_panels_main`](stages/18c_figure_panels_main/README.md), [`stages/18e_figure_panels_communities`](stages/18e_figure_panels_communities/README.md) | `uv run python stages/18f_figure_panels_cutrun/run.py`<br>`uv run python stages/18c_figure_panels_main/run.py`<br>`uv run python stages/18e_figure_panels_communities/run.py` |
| Fig 4. Regulatory fingerprints resolve a timed transcriptional cascade and nominate gene functions | A, B, C, D, F and H | E, G and I: microscopy | [`stages/18e_figure_panels_communities`](stages/18e_figure_panels_communities/README.md) | `uv run python stages/18e_figure_panels_communities/run.py` |
| Fig 5. The splicing factors Cdc5 and SNIP1 depend on each other for promoter occupancy | A | B to O: a figure of the collaborating teams | [`stages/18e_figure_panels_communities`](stages/18e_figure_panels_communities/README.md) | `uv run python stages/18e_figure_panels_communities/run.py` |
| Fig 6. AAF1 is required for AP2XI-5 promoter occupancy and associates with AP2X-5 | None | All: a figure of the collaborating teams | None | None |
| Fig 7. Promoter state, co-bound factors and sequence motifs predict promoter occupancy | None | All: a figure of a collaborating team | None | None |

Stage 18f also draws a panel of the CUT&RUN peaks and target genes per factor. It comes from an earlier layout of Fig 3. The current Fig 3 does not show it.

### Supplementary figures

The figures are named by key and title.

| Figure | Panels built | Panels not in this repository | Stage folder | Command |
|---|---|---|---|---|
| `supp_scrna_qc`: Single-cell RNA-seq processing | A, B, C and D | None | [`stages/18h_figure_panels_scrna`](stages/18h_figure_panels_scrna/README.md) | `uv run python stages/18h_figure_panels_scrna/run.py` |
| `supp_clock`: Cell-cycle clock | A to F | None | [`stages/18h_figure_panels_scrna`](stages/18h_figure_panels_scrna/README.md) | `uv run python stages/18h_figure_panels_scrna/run.py` |
| `supp_density`: Cell-cycle density and deviation from WT | A, B and C | None | [`stages/18h_figure_panels_scrna`](stages/18h_figure_panels_scrna/README.md) | `uv run python stages/18h_figure_panels_scrna/run.py` |
| `supp_window_de`: Differential expression within time windows | A to D (stage 18d). Stage 18b reruns the per-seed DE of AP2XII-8 behind these panels | The pooling schematic under B: a drawing | [`stages/18d_figure_panels_methods`](stages/18d_figure_panels_methods/README.md), [`stages/18b_de_perseed_ap2xii8`](stages/18b_de_perseed_ap2xii8/README.md) | `uv run python stages/18d_figure_panels_methods/run.py`<br>`uv run python stages/18b_de_perseed_ap2xii8/run.py` |
| `supp_profiles`: scATAC processing, expression and accessibility profiles | A, B, C and D | None | [`stages/18h_figure_panels_scrna`](stages/18h_figure_panels_scrna/README.md) | `uv run python stages/18h_figure_panels_scrna/run.py` |
| `supp_cutrun_edges`: CUT&RUN processing, peak calling, peak-gene assignment and the edge rule | A, C and E (stage 18d). Stage 18a makes their source data | B and D: drawings | [`stages/18a_seminar_grn_caches`](stages/18a_seminar_grn_caches/README.md), [`stages/18d_figure_panels_methods`](stages/18d_figure_panels_methods/README.md) | `uv run python stages/18a_seminar_grn_caches/run.py`<br>`uv run python stages/18d_figure_panels_methods/run.py` |
| `supp_clustering`: Ensemble clustering and gene communities | A to F | None | [`stages/18e_figure_panels_communities`](stages/18e_figure_panels_communities/README.md) | `uv run python stages/18e_figure_panels_communities/run.py` |
| `supp_sweep_consensus`: Parameter sweep and consensus networks | A, B, E, F and G (stage 18d). Stage 18a makes their source data | C and D: the GO recall example. No stage makes its data yet | [`stages/18a_seminar_grn_caches`](stages/18a_seminar_grn_caches/README.md), [`stages/18d_figure_panels_methods`](stages/18d_figure_panels_methods/README.md) | `uv run python stages/18a_seminar_grn_caches/run.py`<br>`uv run python stages/18d_figure_panels_methods/run.py` |
| `supp_annotator`: Community identity (Functional Annotator) | D and E | A, B and C: drawn schematics | [`stages/18e_figure_panels_communities`](stages/18e_figure_panels_communities/README.md) | `uv run python stages/18e_figure_panels_communities/run.py` |
| `supp_regulator_similarity`: Regulator similarity | A, B and C | None | [`stages/18e_figure_panels_communities`](stages/18e_figure_panels_communities/README.md) | `uv run python stages/18e_figure_panels_communities/run.py` |

The other supplementary figures show data of the experimental team and of the collaborating teams: the parasite lines, plaque assays, microscopy, the splicing and *P. falciparum* analyses, the AAF1 analyses and the motif analysis. They are not in this repository.

### Supplementary tables

A table is named by its title and its key. The key is the file name of the workbook: `outputs/<folder>/<key>.xlsx`, and `data/reference/<key>.xlsx` for the published workbook.

<!-- table_index:start -->
The stages rebuild 24 supplementary tables. They are in the order of the paper.

| Table | Key | Stage folder | Command |
|---|---|---|---|
| scRNA-seq quality-control summary | `scrna_qc_summary` | [`stages/17c_tables_scrna`](stages/17c_tables_scrna/README.md) | `uv run python stages/17c_tables_scrna/run.py` |
| Daughter-cell budding gene set | `budding_gene_set` | [`stages/17d_tables_communities`](stages/17d_tables_communities/README.md) | `uv run python stages/17d_tables_communities/run.py` |
| CUT&RUN libraries of the network | `cutrun_samples` | [`stages/17b_tables_cutrun`](stages/17b_tables_cutrun/README.md) | `uv run python stages/17b_tables_cutrun/run.py` |
| Software and versions | `software_versions` | [`stages/17f_tables_curated`](stages/17f_tables_curated/README.md) | `uv run python stages/17f_tables_curated/run.py` |
| scRNA-seq filter parameters | `scrna_filter_parameters` | [`stages/17c_tables_scrna`](stages/17c_tables_scrna/README.md) | `uv run python stages/17c_tables_scrna/run.py` |
| scRNA-seq per-cell tables | `per_cell_tables` | [`stages/17c_tables_scrna`](stages/17c_tables_scrna/README.md) | `uv run python stages/17c_tables_scrna/run.py` |
| Differential expression time windows | `de_windows` | [`stages/17a_tables_bundled`](stages/17a_tables_bundled/README.md) | `uv run python stages/17a_tables_bundled/run.py` |
| Pooled differential expression tables | `pooled_de_files` | [`stages/17a_tables_bundled`](stages/17a_tables_bundled/README.md) | `uv run python stages/17a_tables_bundled/run.py` |
| Differential expression summary | `de_summary` | [`stages/17a_tables_bundled`](stages/17a_tables_bundled/README.md) | `uv run python stages/17a_tables_bundled/run.py` |
| *Plasmodium falciparum* stage markers | `pf_stage_markers` | [`stages/17f_tables_curated`](stages/17f_tables_curated/README.md) | `uv run python stages/17f_tables_curated/run.py` |
| CUT&RUN libraries not selected | `cutrun_not_selected` | [`stages/17b_tables_cutrun`](stages/17b_tables_cutrun/README.md) | `uv run python stages/17b_tables_cutrun/run.py` |
| CUT&RUN library selection check | `cutrun_selection_check` | [`stages/17b_tables_cutrun`](stages/17b_tables_cutrun/README.md) | `uv run python stages/17b_tables_cutrun/run.py` |
| Parameter grid and Pareto front | `rea_pareto_front` | [`stages/11_pareto_front`](stages/11_pareto_front/README.md) | `uv run python stages/11_pareto_front/run.py` |
| Consensus network edges | `consensus_edges` | [`stages/17a_tables_bundled`](stages/17a_tables_bundled/README.md) | `uv run python stages/17a_tables_bundled/run.py` |
| Consensus network sensitivity | `consensus_sensitivity` | [`stages/17d_tables_communities`](stages/17d_tables_communities/README.md) | `uv run python stages/17d_tables_communities/run.py` |
| Gene communities | `gene_communities` | [`stages/17d_tables_communities`](stages/17d_tables_communities/README.md) | `uv run python stages/17d_tables_communities/run.py` |
| Community GO enrichment | `community_go` | [`stages/17d_tables_communities`](stages/17d_tables_communities/README.md) | `uv run python stages/17d_tables_communities/run.py` |
| Community hyperLOPIT enrichment | `community_hyperlopit` | [`stages/17d_tables_communities`](stages/17d_tables_communities/README.md) | `uv run python stages/17d_tables_communities/run.py` |
| Binding and knockdown response overlap | `binding_response` | [`stages/17a_tables_bundled`](stages/17a_tables_bundled/README.md) | `uv run python stages/17a_tables_bundled/run.py` |
| Community regulators | `community_regulators` | [`stages/17d_tables_communities`](stages/17d_tables_communities/README.md) | `uv run python stages/17d_tables_communities/run.py` |
| Functional Annotator calls | `annotator_calls` | [`stages/17e_tables_annotation`](stages/17e_tables_annotation/README.md) | `uv run python stages/17e_tables_annotation/run.py` |
| Community functional composition | `community_compositions` | [`stages/17e_tables_annotation`](stages/17e_tables_annotation/README.md) | `uv run python stages/17e_tables_annotation/run.py` |
| Community tightness summaries | `community_summaries` | [`stages/17e_tables_annotation`](stages/17e_tables_annotation/README.md) | `uv run python stages/17e_tables_annotation/run.py` |
| Sequencing libraries and accessions | `sequencing_accessions` | [`stages/17f_tables_curated`](stages/17f_tables_curated/README.md) | `uv run python stages/17f_tables_curated/run.py` |
<!-- table_index:end -->

The titles are a list in the script `scripts/table_index.py`. The script checks the list against the stages and the published workbooks, and writes this table from it. To write the table again, run `uv run python scripts/table_index.py --write`. To check this table and the table lists of the stage READMEs, run it with `--check`.

Stage 05 recomputes the 42 pooled DE tables that the table "Pooled differential expression tables" describes. The data also hold these tables (`data/de/pooled20/`), so the other stages do not need stage 05.

The other supplementary tables of the paper hold data of the experimental team and of the collaborating teams, for example the parasite strains, plasmids, antibodies and the differential expression of the *P. falciparum* knockdown. They are not in this repository.

## Get the data

The data are not in git. They are in two bundle files on Zenodo.

Zenodo DOI: [10.5281/zenodo.25420754](https://doi.org/10.5281/zenodo.25420754).

The record opens when the paper is published. Until then, the files are available to reviewers through the link in the cover letter.

| Part | Needed for | Bundle file | Download | On disk |
|---|---|---|---|---|
| `core` (required) | All stages. It holds 775 files | `tgrn-paper-code-data-core-7f627519.tar.gz` | 1.28 GB | 1.41 GB |
| `scrna` (optional) | Stages 05 and 18b only. It holds one file, `scrna/tgrn_scrna.h5ad`: the counts and the per-cell values of the 22 filtered scRNA-seq libraries | `tgrn-paper-code-data-scrna-bb601333.tar.gz` | 0.23 GB | 0.26 GB |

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

   Add `--quick` to compare only the file sizes.

To print the bundle names that this version of the repository needs, run `python3 scripts/inputs.py id`.

The `deploy` command can also download the bundles. Copy `.env.example` to `.env` and set `TGRN_PAPER_DATA_URL` to the base URL of the files of the Zenodo record. The variable is empty until the record is published. With no argument, `deploy` downloads only the core bundle. To download the scrna bundle, run `python3 scripts/inputs.py deploy scrna`.

## Open the data

Start with the combined scRNA-seq object, `data/scrna/tgrn_scrna.h5ad` (scrna part). It holds the 249,877 cells of the 22 filtered libraries, with their raw counts and the per-cell values of the paper. In Python (`uv run python`):

```python
import anndata as ad

adata = ad.read_h5ad("data/scrna/tgrn_scrna.h5ad", backed="r")   # the counts stay on disk
lib = "AP2XII-8_RH.KD.2h"
kd = adata[adata.obs["library"] == lib].to_memory()               # the cells of one library
kd = kd[:, kd.varm["in_library"][lib].to_numpy()]                  # the genes of that library
singlets = kd[kd.obs["singlet"]]                                    # remove the doublets, as the paper did
```

The object holds the genes of all 22 libraries. A gene outside the gene filter of a library holds 0 in that library, and `varm["in_library"]` marks the genes of each library (see the [data guide](docs/DATA.md#cells-and-genes)). The [data guide](docs/DATA.md#the-scrna-seq-object-tgrn_scrnah5ad) describes each field, the cell selections of the paper and the normalization.

The pooled DE tables are in `data/de/pooled20/`. Each table starts with a preamble of `#` lines:

```python
import pandas as pd

de = pd.read_csv("data/de/pooled20/AP2XII-8_RH.KD.2h.filtered10.annotations.nodupsPureCCA.de_pooled_time.csv.gz", comment="#")
```

In R:

```r
de <- read.csv("data/de/pooled20/AP2XII-8_RH.KD.2h.filtered10.annotations.nodupsPureCCA.de_pooled_time.csv.gz", comment.char = "#")
```

The TSV files that the stages write have the same form. The text of the `Info` sheet of the table is in `#` lines above the table. Read them with `pd.read_csv(path, sep="\t", comment="#")` in Python or `read.delim(path, comment.char = "#")` in R. The [data guide](docs/DATA.md#open-the-files) tells how to open the other file types.

## What is in the data

Each folder below is in `data/`. The [data guide](docs/DATA.md) explains the file names, the key columns and the terms of the tables.

| Folder | Contents | Part |
|---|---|---|
| `scrna/tgrn_scrna.h5ad` | One AnnData file with the 249,877 cells of the 22 filtered scRNA-seq libraries: 21 knockdowns and the RH wild type (WT). It holds the raw counts, and per cell the library, the QC values, the doublet calls, the phase and time, the flags of the paper and the embeddings. The doublets are in the file | scrna |
| `scrna/annotations` | Per cell (singlets only): cell-cycle phase, pseudotime, time in hours and time error | core |
| `scrna/embedding` | Per cell: the shared scVI embedding of the 22 samples (10 dimensions). A fixed input of Fig 2A | core |
| `scrna/phase_scores` | Stored arrays of Fig 1A and 2A: the cell-cycle phase scores of RH and of each knockdown (a fixed input), and the arrays that stage 18c compares | core |
| `scrna/h5ad_extract` | Small extract of the filtered objects (obs columns and gene-count values). Stage 17c reads it in place of `scrna/tgrn_scrna.h5ad` | core |
| `scrna/doublets`, `umap`, `cellranger`, `processing` | Doublet calls, UMAP coordinates, Cell Ranger metrics, per-cell alignment QC and filter summaries. `umap/fig1f` holds the UMAPs of the Fig 1F plots (a fixed input) | core |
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
| `supp_figures` | Fixed inputs of the single-cell supplementary figures (stage 18h), one folder per figure: extracts of the work tables of the original figure builds (QC barcodes, clock rerun, label transfer to scATAC-seq, UMI profiles), each with a `manifest.json` of its sources | core |
| `common` | `factors.csv` (25 factors with their gene IDs and aliases, including the 21 knockdown factors), `genes.tsv.gz` (gene annotation) and `gene_sets.tsv` (curated gene sets, of which the paper uses the budding set BUD) | core |
| `reference` | The published workbooks (`.xlsx`) of the 24 tables that the stages rebuild. TSV copies of the tables of stages 17b and 17c only. The data of the published main-figure panels (folder `figures`, with the panel images and the figure JSON of the plotly panels), the panel data of the supplementary figure builds (one subfolder of `figures` per build) and the Fig 3C data. The stored source data of the supplementary panels of stages 18a and 18b (folder `seminar`, a historical name: the files were first made for a seminar). Open the `.xlsx` files in a spreadsheet program. The `verify.py` scripts compare with these files | core |
| `sra` | Table of the SRA accessions | core |

## Run

Requirements:

- Linux or macOS.
- [uv](https://docs.astral.sh/uv/). It installs Python 3.14 and the packages.
- For stages 18c, 18e, 18f, 18g and 18h only: Chrome, for the image export (kaleido starts it headless). If kaleido does not find Chrome, run `uv run kaleido_get_chrome`. Without Chrome, `run.py --no-images` writes the TSV (and JSON) files only. Then check them with `verify.py --no-images`. If Chrome does not start in 60 seconds, the stage stops with the message "Chrome did not start". To wait longer, set `TGRN_CHROME_TIMEOUT` to a number of seconds.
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

### Run all stages

Run the loop below. It runs the stages in a working order. These stages need only the core part (about 15 minutes):

```bash
for s in 11_pareto_front 17a_tables_bundled 17b_tables_cutrun 17c_tables_scrna 18a_seminar_grn_caches 17d_tables_communities 17e_tables_annotation 17f_tables_curated 18c_figure_panels_main 18d_figure_panels_methods 18e_figure_panels_communities 18f_figure_panels_cutrun 18g_figure_panels_profiles 18h_figure_panels_scrna; do
  flags=""
  case $s in 18c_*|18e_*|18f_*|18g_*|18h_*) [ "${NO_IMAGES:-0}" = 1 ] && flags="--no-images" ;; esac
  uv run python stages/$s/run.py $flags && uv run python stages/$s/verify.py $flags || break
done
```

Without Chrome, run `export NO_IMAGES=1` before the loop. Then the stages 18c, 18e, 18f, 18g and 18h write and check their TSV and JSON files, but no images.

Stages 05 and 18b also need the scrna part and R. They take about 75 minutes together:

```bash
for s in 05_pooled_de 18b_de_perseed_ap2xii8; do
  uv run python stages/$s/run.py && uv run python stages/$s/verify.py || break
done
```

Resources:

- Disk: 1.41 GB for the core part, 0.26 GB more for the scrna part, and about 0.7 GB for all outputs. You can delete the bundle files after `deploy`.
- Memory: about 2.4 GB at most (stage 18a). A laptop with 8 GB is enough.

Folders:

| Folder | Contents |
|---|---|
| `stages/` | One folder per stage, with `run.py`, `verify.py` and a `README.md` |
| `data/` | The data from the bundles |
| `outputs/` | Results of the stages |
| `src/tgrn_paper/` | Code that more than one stage uses |
| `scripts/` | `inputs.py` (the data bundles) and `table_index.py` (the table index of this README) |

## Tests

```bash
uv run python -m unittest discover -s tests
```

The test of a stage runs the stage and its check. It is skipped when the data of the stage or R are missing. When kaleido cannot start Chrome, the tests of stages 18c, 18e, 18f, 18g and 18h run with `--no-images`. The test of stage 05 runs one factor and takes about 4 minutes. Set `TGRN_TEST_FULL=1` to run all 21 factors (about 1.5 hours).

## Raw data and related resources

- BioProject [PRJNA1573244](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1573244) holds the new sequencing data of the paper. `data/sra/sra_accessions_PRJNA1573244.tsv` lists the library names and accessions.
- BioProject [PRJNA1002574](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1002574) holds data that were published before: the AP2XII-8 scRNA-seq run SRR25532658 and the IgG CUT&RUN control SRR25532654.
- Processed data bundles: the Zenodo record (see [Get the data](#get-the-data)).
- Full analysis from the earliest inputs: the repository `tgrn-full-code` (planned).

## Cite and license

Citation: to be added.

Data: [10.5281/zenodo.25420754](https://doi.org/10.5281/zenodo.25420754).

The code is under GPL-3.0-or-later. See [LICENSE](LICENSE). The file `src/tgrn_paper/NOTICE` gives the origin and the license of code that comes from other projects.

The data bundles are under CC-BY-4.0 (see the Zenodo record).

## For maintainers

Input bundles, manifests, releases and the roadmap are in [docs/MAINTAINERS.md](docs/MAINTAINERS.md). Notes on each stage are in `stages/<folder>/NOTES.md`.
