# Stage 17c: scRNA-seq QC tables

This stage makes three supplementary tables. It starts from the processed single-cell files in the input bundle.

| Key | Sheets | Contents |
|---|---|---|
| `scrna_qc_summary` | `Info`, `Data` (22 rows) | One row for each library: SRA accessions, chemistry, Cell Ranger version, filter thresholds, cell numbers, medians, genes detected, BAM-QC counts and 13 Cell Ranger metrics |
| `scrna_filter_parameters` | `Info`, `Data` (22 rows) | One row for each library: filter parameters, cell numbers at each step and the status of the re-run of the filter |
| `per_cell_tables` | `Info`, `Summary` (22 rows), `Per cell` (249,877 rows) | Cell numbers of each library, and one row for each cell with q > 0.9 |

## Inputs

`<library>` is one of the 22 libraries in `decisions/libraries.tsv`.

| Path | Contents | Used for |
|---|---|---|
| `data/scrna/h5ad/<library>.filtered10.h5ad` | Filtered objects (cells with q > 0.9): quality score, UMI and gene counts, counts layer | All |
| `data/scrna/doublets/<library>.filtered10.doublets.csv.gz` | Scrublet and scDblFinder calls | All |
| `data/scrna/annotations/<library>.filtered10.annotations.nodupsPureCCA.csv.gz` | Transferred phase, pseudotime and time | All |
| `data/scrna/umap/shared_umap_cells.csv.gz` | Shared UMAP of the 22 libraries (the cache of Fig 2) | All |
| `data/scrna/umap/per_library/<library>.csv` | UMAP of each library alone | `per_cell_tables` |
| `data/scrna/cellranger/<library>.metrics_summary.csv` | Cell Ranger metrics | `scrna_qc_summary`, `scrna_filter_parameters` |
| `data/scrna/cellranger/<library>.bam_qc_per_cell.csv.gz` | Per-barcode BAM-QC table | `scrna_qc_summary` |
| `data/scrna/h5_metadata.tsv` | Header values of the raw Cell Ranger matrices: chemistry, version, barcodes, features | `scrna_qc_summary`, `scrna_filter_parameters` |
| `data/scrna/processing/prefilter10_summary.tsv` | Parameters and counts of the prefilter step (nb00) | `scrna_qc_summary`, `scrna_filter_parameters` |
| `data/scrna/processing/filter10_summary.tsv` | Cell numbers by quality score (nb01) | `scrna_qc_summary`, `scrna_filter_parameters` |
| `data/scrna/processing/validation/*.tsv` | Results of the re-run of the filter from the raw matrices: `stage_counts`, `barcode_sets`, `n_components_test`, `qc_score_comparison` | `scrna_qc_summary`, `scrna_filter_parameters` |
| `data/common/factors.csv` | Factor names, gene IDs and aliases | All |
| `data/sra/sra_accessions_PRJNA1573244.tsv` | SRA accessions of BioProject PRJNA1573244 | All |
| `decisions/*.tsv` (in this folder) | The decisions of the authors (see below) | All |
| `text/<key>.info.json` (in this folder) | The text of the `Info` sheet of each table | All |

The Cell Ranger files of each library come from the Cell Ranger run of that library. `run.py` checks the match: the BAM-QC table must give the `n_reads` of each cell of the filtered object.

Only `verify.py` reads the references: the published workbooks and TSV files in `data/reference/`. They are the revision of 2026-12-05 with the SRA columns.

## Decisions of the authors

The published tables include decisions that are not in the processed files. The folder `decisions/` gives them as small tables. `run.py` applies them.

| File | Decision |
|---|---|
| `libraries.tsv` | The 22 libraries in table order (the WT library first, then the knockdown libraries in name order), and the SRA mapping. The SRA library_ID is `<factor>_2hIAA_scRNA`, with the canonical factor names (EPL1, Cdc5, DMAP1). The WT library is RH_WT_scRNA. AP2XII-8 is not in PRJNA1573244. Its row gives run SRR25532658 of BioProject PRJNA1002574, with no library_ID and no BioSample |
| `filter_parameters.tsv` | Min UMIs and Min score of each library. The authors read these values from the threshold lines of the nb00 figures, because nb00 did not print them. `run.py` checks them against the prefilter summary |
| `columns.tsv` | The published columns of each sheet in order, the field of each column, the number format and the number of significant digits. The per-cell values have 7 significant digits, as in the files of the first build |
| `value_maps.tsv` | The published form of some values: qc_lvl as a number (0.9 and 0.95, decision of 2026-10-28), and yes or no for singlet and used_in_networks |
| `text_values.tsv` | The fixed text of some cells: Reference, Mismatch cap, Density features, Component kept, and the wording of Re-run status and Re-run detail |

The first build also made columns and sheets that the authors did not publish, for example the notes of each library, the path of each metrics file, a totals sheet and the column definitions as sheets. On 2026-10-28, the authors also removed the column Deposited file from the `Summary` sheet of `per_cell_tables`. The stage does not make these. `columns.tsv` lists only the published columns.

## Method

**Libraries.** The factor of a library is the first part of its name, as the canonical name of `factors.csv`. The factor of the WT library is RH. The gene ID comes from `factors.csv`.

**Per cell.** For each library, the rows are the cells of the filtered object, in the order of the object. qc_score, qc_lvl, total_counts and n_genes_by_counts come from the object. The doublet calls come from the doublet file, and the phase, pseudotime, time and errors from the annotation file. A cell is used in the networks when it is a singlet with time_error < 0.25 h. The shared and per-library UMAP coordinates come from the two UMAP files. The cells of the two files must be the same. shared_space_status is in_shared_space for these cells, doublet_removed for a doublet, and singlet_not_in_scVI_embedding for the other singlets.

**`scrna_qc_summary`.** Chemistry, Cell Ranger version and Raw barcodes come from `h5_metadata.tsv`. The raw barcodes must agree with the re-run. The reference text gives the number of features of the raw matrix. Min reads comes from the prefilter summary. Mixture components is 2 when the re-run confirms it: n_components = 2 gives the q > 0.8 and final cell sets and the prefilter count closest to the stored count, within 1%. Candidate cells, Cells q > 0.8 and Cells q > 0.9 come from the filter summary. They must agree with the filtered object and the prefilter summary. The singlet, doublet and time-filtered numbers and the medians come from the per-cell rows. Genes detected counts the genes with at least one UMI in the counts layer of the cells. The BAM-QC columns give the rows and the sum of `n_reads` of the BAM-QC table. The Cell Ranger columns come from `metrics_summary.csv`. Valid UMIs is empty when the file does not have it (Cell Ranger 7.2.0).

**`scrna_filter_parameters`.** Barcodes in density fit comes from the prefilter summary. It must agree with the re-run. Re-run status is "reproduced exactly" when all stage counts of the re-run agree with the stored counts. It is "within tolerance" when only the prefilter count differs. Re-run detail gives the largest difference of the quality score and the Jaccard index of the final barcode set, and the prefilter counts when they differ.

**`per_cell_tables`.** The `Summary` sheet counts the per-cell rows of each library. Cells with phase and time counts the singlets with a time.

**Text.** The text of the `Info` sheets was edited by hand. It exists only in the published workbooks. `extract_info.py` copied it to `text/`, and `run.py` writes it back without changes. The TSV files get the same text as comment lines. `run.py` stops if the sheet, the row number or the column names in this text do not agree with the data. It also stops if the data do not agree with these statements of the text: Min UMIs 100, Min score 0 and 2 mixture components in all libraries, no SRA library_ID only for AP2XII-8, Valid UMIs empty for the 15 libraries of Cell Ranger 7.2.0, 8,778 genes in the reference, and 249,877 cells with q > 0.9.

## Outputs

The stage writes to `outputs/17c_tables_scrna/`.

| File | Contents |
|---|---|
| `<key>.xlsx` | The workbook of each table, with the sheet `Info` first |
| `scrna_qc_summary.tsv`, `scrna_filter_parameters.tsv` | The `Data` sheet as TSV. The text of the `Info` sheet is in the comment lines that start with `#` |
| `per_cell_tables_summary.tsv`, `per_cell_tables_per_cell.tsv` | The two data sheets of `per_cell_tables` as TSV |

## Run

```bash
uv run python stages/17c_tables_scrna/run.py
uv run python stages/17c_tables_scrna/verify.py
```

To make or verify only some tables, add `--key KEY` one or more times. `run.py` reads all 22 libraries for each table. It takes about 90 seconds and uses about 800 MB of memory. `verify.py` takes about 2.5 minutes and uses about 150 MB.

## Verification

`verify.py` compares each workbook with its reference. The sheets must be the same, in the same order. In each sheet, the `Info` sheet included, each cell must have the same value, the same type (text or number) and the same number format. The script compares each TSV file cell by cell with its sheet of the reference workbook, and byte for byte with the reference TSV file. It reads each file once, as a stream. It reports the workbooks that are identical byte for byte. To make a workbook with different bytes a failure, add `--bytes`.

At present, the three workbooks and the four TSV files are identical byte for byte to the references.

## Layout of the workbooks

The layout comes from the table script of the SRA revision (`write_xlsx` in `src/tgrn_paper/supp_table.py`, with `InfoStyle(info_first=True)`). This script filled the `Info` sheet before the data sheets. The column widths are the widths of the published workbooks.

## Start points and gaps

These values are inputs of the stage. The stage does not calculate them again:

- The quality score, the doublet calls and the annotations. They come from the processing notebooks.
- The shared UMAP and the per-library UMAP. The per-library UMAP is the UMAP (umap-learn, the parameters of Fig 2) of the shared scVI latent of the cells of one library. The shared scVI embedding cannot be made again. No published value needs the latent itself, so the bundle has only the two UMAP files.
- Chemistry, Cell Ranger version and Raw barcodes. They come from `h5_metadata.tsv`, a table of the header values of the raw matrices. The raw matrices (about 740 MB) are not in the bundle. The values of `h5_metadata.tsv` agree with the headers of the 22 raw matrices.
- Barcodes in density fit. This is the count that nb00 printed. A count from the BAM-QC table (n_reads > min_reads and mean_nm < 1) gives other numbers in 15 of 22 libraries, for example 20,294 in place of 20,272 for the WT library. nb00 counted only the barcodes of its count matrix, which comes from the raw matrix. The stage cannot calculate this count from the bundle. It checks the printed count against the re-run.
- Min UMIs and Min score. The authors read them from the nb00 figures (`decisions/filter_parameters.tsv`).

## Differences from the original procedure

- The original procedure had four steps: the build scripts of 2026-10-05, a workbook step that was not kept, edits by hand on 2026-10-28, and the script of 2026-12-05, which added the SRA columns to the workbooks of 2026-10-27. The stage does all steps from the processed files. The decisions are in `decisions/` and `text/`.
- The first build read the library list and the factor names from the figure code of Fig 2. The stage reads them from `decisions/libraries.tsv` and `factors.csv`.
- The first build calculated the per-library UMAP. The stage reads the coordinates of that run.

## Code origin

The code comes from two sources that have no version control:

- The scRNA-seq supplementary scripts of the methods work (`single-cell-data/supplementary/scripts/`): `02_build_tables.py` (the per-cell rows and the per-library values) and `04_filter_parameters.py` (the filter parameters and the status of the re-run).
- The scRNA table script of the SRA revision of the supplementary tables (2026-12-05, `scripts/scrna/build.py`): the SRA mapping and the workbook layout.
