# scRNA-seq quality-control tables

Stage folder: `stages/17c_tables_scrna/`

This stage makes three supplementary tables on the quality control of the 22 scRNA-seq libraries (21 knockdowns and the RH wild type). It starts from the processed single-cell files in the data.

| Key | Title | Contents | Sheets |
|---|---|---|---|
| `scrna_qc_summary` | scRNA-seq quality-control summary | Single-cell RNA-seq quality-control summary of the 22 libraries | `Info`, `Data` (22 rows) |
| `scrna_filter_parameters` | scRNA-seq filter parameters | Filter parameters and cell numbers of the 22 libraries | `Info`, `Data` (22 rows) |
| `per_cell_tables` | scRNA-seq per-cell tables | Per-cell tables of the 22 libraries (cells with quality score q > 0.9) | `Info`, `Summary` (22 rows), `Per cell` (249,877 rows) |

## Run

```bash
uv run python stages/17c_tables_scrna/run.py
uv run python stages/17c_tables_scrna/verify.py
```

- Time: `run.py` about 2 minutes, `verify.py` about 2.5 minutes. Memory: about 1.4 GB and 150 MB.
- Needs: the core part of the data. No other stage. No R. The scrna part is optional. If it is in `data/`, `run.py` also checks the extract of the filtered objects against the objects.
- To make or check some tables only, add `--key KEY` one or more times. `run.py` reads all 22 libraries for each table.
- Stages 17f and 18h read the tables of this stage.

## Expected

`verify.py` prints `PASS`. Each workbook matches the published workbook:

- The same sheets, in the same order.
- In every sheet, the `Info` sheet included, each cell has the same value, the same type (text or number) and the same number format.

Each TSV file matches the published TSV file.

## Outputs

The stage writes to `outputs/17c_tables_scrna/`.

| File | Paper item | Contents |
|---|---|---|
| `<key>.xlsx` | Table `<key>` | The workbook, with the sheet `Info` first |
| `scrna_qc_summary.tsv`, `scrna_filter_parameters.tsv` | The tables with the same key | The `Data` sheet as TSV. The text of the `Info` sheet is in `#` lines |
| `per_cell_tables_summary.tsv`, `per_cell_tables_per_cell.tsv` | Table `per_cell_tables` | The sheets `Summary` and `Per cell` as TSV |

## Inputs

`<library>` is one of the 22 libraries in `decisions/libraries.tsv`. Paths are in `data/`.

| Path | Contents |
|---|---|
| `scrna/h5ad_extract/` | Extract of the 22 filtered objects: quality score, UMI and gene counts per cell, and per-library values that need the counts layer |
| `scrna/doublets/<library>.filtered10.doublets.csv.gz` | Scrublet and scDblFinder doublet calls |
| `scrna/annotations/<library>.filtered10.annotations.nodupsPureCCA.csv.gz` | Phase, pseudotime and time of each cell |
| `scrna/umap/shared_umap_cells.csv.gz` | The shared UMAP of the 22 libraries (Fig 2) |
| `scrna/umap/per_library/<library>.csv` | The UMAP of each library alone |
| `scrna/cellranger/<library>.metrics_summary.csv` | Cell Ranger metrics |
| `scrna/cellranger/<library>.bam_qc_per_cell.csv.gz` | Alignment QC of each barcode |
| `scrna/h5_metadata.tsv` | Header values of the raw Cell Ranger matrices: chemistry, version, barcodes and features |
| `scrna/processing/prefilter10_summary.tsv`, `filter10_summary.tsv` | Parameters and cell numbers of the two filter steps |
| `scrna/processing/validation/*.tsv` | Results of a rerun of the filter from the raw matrices |
| `common/factors.csv` | Factor names, gene IDs and aliases |
| `sra/sra_accessions_PRJNA1573244.tsv` | SRA accessions |
| `decisions/*.tsv` (in this stage folder) | Choices of the authors that the processed files do not hold, such as the library list and the filter thresholds |

`run.py` checks that the Cell Ranger files match the filtered objects: the alignment QC table must give the read count of each cell of the object.

Only `verify.py` reads the published workbooks and TSV files in `reference/`.

## Method

See the Methods, "Single-cell RNA-seq data processing". Here "q" is the quality score of a barcode.

1. Libraries. The factor of a library is the first part of its name, as the canonical name in `factors.csv`. The factor of the WT library is RH.
2. Per cell. For each library, the rows are the cells of the filtered object, in the order of the object. The quality score, `qc_lvl`, total counts and genes detected come from the object. The doublet calls come from the doublet file, and the phase, pseudotime, time and errors from the annotation file. A cell is used in the networks when it is a singlet with a time error below 0.25 h. The UMAP coordinates come from the two UMAP files. The cells of the two files must be the same. `shared_space_status` is `in_shared_space` for these cells, `doublet_removed` for a doublet, and `singlet_not_in_scVI_embedding` for the other singlets.
3. `scrna_qc_summary`. Chemistry, Cell Ranger version and Raw barcodes come from `h5_metadata.tsv`. Min reads comes from the prefilter summary. Mixture components is 2 when the filter rerun confirms it. Candidate cells, Cells q > 0.8 and Cells q > 0.9 come from the filter summary and must agree with the filtered object. The singlet, doublet and time-filtered numbers and the medians come from the per-cell rows. Genes detected counts the genes with at least one UMI in the cells. The alignment QC columns give the number of rows and the sum of the read counts of the alignment QC table. The Cell Ranger columns come from `metrics_summary.csv`. Valid UMIs is empty when the file does not have it (Cell Ranger 7.2.0).
4. `scrna_filter_parameters`. Barcodes in density fit comes from the prefilter summary and must agree with the rerun. Re-run status is "reproduced exactly" when all counts of the rerun agree with the stored counts. It is "within tolerance" when only the prefilter count differs. Re-run detail gives the largest difference of the quality score, the Jaccard index of the final barcode set, and the prefilter counts when they differ.
5. `per_cell_tables`. The `Summary` sheet counts the per-cell rows of each library. Cells with phase and time counts the singlets with a time.

## Notes for readers

The stage reads these values. It does not calculate them again:

- The quality score, the doublet calls and the phase and time annotations. They come from the processing steps of the paper.
- The shared UMAP and the per-library UMAP. The shared embedding that they come from is not rebuilt here.
- Chemistry, Cell Ranger version and Raw barcodes. They come from the header values of the raw matrices. The raw matrices are not in the data.
- Barcodes in density fit. The stage checks the stored count against the filter rerun.
- Min UMIs and Min score. The authors read them from the threshold lines of the filter figures.

AP2XII-8 is not in BioProject PRJNA1573244. Its row in the tables has no SRA library ID and no BioSample.
