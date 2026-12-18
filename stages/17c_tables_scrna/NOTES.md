# Notes on stage 17c (for maintainers)

## References and verification

- `verify.py` reads the published workbooks and TSV files in `data/reference/`. They are the revision of 2026-12-05 with the SRA columns.
- `verify.py` compares each workbook cell by cell (value, type and number format), and each TSV file cell by cell with its sheet of the reference workbook and byte for byte with the reference TSV file. It reads each file once, as a stream. It reports the workbooks that are identical byte for byte. Add `--bytes` to make a workbook with different bytes a failure. At the last check, the three workbooks and the four TSV files were identical byte for byte.
- `run.py` uses the extract `data/scrna/h5ad_extract/` (core part), which `extract_h5ad.py` writes from the 22 filtered objects. When the combined object `data/scrna/tgrn_scrna.h5ad` (scrna part) is in `data/`, `run.py` checks that the extract agrees exactly with the cells and counts of each library in it. These are the cells and counts of the filtered objects (`scripts/build_scrna_h5ad.py --check`). To make the extract again, deploy or link the scrna part, then run `uv run python stages/17c_tables_scrna/extract_h5ad.py` and update the core manifest (see `docs/MAINTAINERS.md`).
- The test of this stage takes about 3 minutes.

## Decisions of the authors (`decisions/`)

| File | Decision |
|---|---|
| `libraries.tsv` | The 22 libraries in table order (the WT library first, then the knockdown libraries in name order), and the SRA mapping. The SRA library_ID is `<factor>_2hIAA_scRNA`, with the canonical factor names (EPL1, Cdc5, DMAP1). The WT library is RH_WT_scRNA. AP2XII-8 is not in PRJNA1573244. Its row gives run SRR25532658 of BioProject PRJNA1002574, with no library_ID and no BioSample |
| `filter_parameters.tsv` | Min UMIs and Min score of each library. The authors read these values from the threshold lines of the nb00 figures, because nb00 did not print them. `run.py` checks them against the prefilter summary |
| `columns.tsv` | The published columns of each sheet in order, the field of each column, the number format and the number of significant digits. The per-cell values have 7 significant digits, as in the files of the first build |
| `value_maps.tsv` | The published form of some values: qc_lvl as a number (0.9 and 0.95, decision of 2026-10-28), and yes or no for singlet and used_in_networks |
| `text_values.tsv` | The fixed text of some cells: Reference, Mismatch cap, Density features, Component kept, and the wording of Re-run status and Re-run detail |

The first build also made columns and sheets that the authors did not publish, for example the notes of each library, the path of each metrics file, a totals sheet and the column definitions as sheets. On 2026-10-28, the authors also removed the column Deposited file from the `Summary` sheet of `per_cell_tables`. The stage does not make these. `columns.tsv` lists only the published columns.

## Method details

- Raw barcodes must agree with the filter rerun. The reference text gives the number of features of the raw matrix (8,778).
- Mixture components is 2 when the rerun confirms it: n_components = 2 gives the q > 0.8 and final cell sets and the prefilter count closest to the stored count, within 1%.
- Candidate cells, Cells q > 0.8 and Cells q > 0.9 must agree with the filtered object and the prefilter summary (nb00 and nb01 are the notebooks of the prefilter and the final filter).
- Re-run status: all stage counts of the rerun agree with the stored counts ("reproduced exactly"), or only the prefilter count differs ("within tolerance").
- Info text: the text of the `Info` sheets was edited by hand and exists only in the published workbooks. `extract_info.py` copied it to `text/<key>.info.json`. `run.py` writes it back without changes. The TSV files get the same text as `#` lines. `run.py` stops if the sheet, the row number or the column names in this text do not agree with the data. It also stops if the data do not agree with these statements of the text: Min UMIs 100, Min score 0 and 2 mixture components in all libraries, no SRA library_ID only for AP2XII-8, Valid UMIs empty for the 15 libraries of Cell Ranger 7.2.0, 8,778 genes in the reference, and 249,877 cells with q > 0.9.

## Start points and gaps

- The per-library UMAP is the UMAP (umap-learn, the parameters of Fig 2) of the shared scVI latent of the cells of one library. The shared scVI embedding cannot be made again. No published value needs the latent itself, so the bundle has only the two UMAP files.
- `h5_metadata.tsv` holds the header values of the raw matrices. The raw matrices (about 740 MB) are not in the bundle. The values agree with the headers of the 22 raw matrices.
- Barcodes in density fit is the count that nb00 printed. A count from the BAM-QC table (n_reads > min_reads and mean_nm < 1) gives other numbers in 15 of 22 libraries, for example 20,294 in place of 20,272 for the WT library. nb00 counted only the barcodes of its count matrix, which comes from the raw matrix. The stage cannot calculate this count from the bundle. It checks the printed count against the rerun.
- Min UMIs and Min score: the authors read them from the nb00 figures (`decisions/filter_parameters.tsv`).

## Layout of the workbooks

The layout comes from the table script of the SRA revision (`write_xlsx` in `src/tgrn_paper/supp_table.py`, with `InfoStyle(info_first=True)`). This script filled the `Info` sheet before the data sheets. The column widths are the widths of the published workbooks.

## Differences from the original procedure

- The original procedure had four steps: the build scripts of 2026-10-05, a workbook step that was not kept, edits by hand on 2026-10-28, and the script of 2026-12-05, which added the SRA columns to the workbooks of 2026-10-27. The stage does all steps from the processed files. The decisions are in `decisions/` and `text/`.
- The first build read the library list and the factor names from the figure code of Fig 2. The stage reads them from `decisions/libraries.tsv` and `factors.csv`.
- The first build calculated the per-library UMAP. The stage reads the coordinates of that run.

## Code origin

The code comes from two sources that have no version control:

- The scRNA-seq supplementary scripts of the methods work (`single-cell-data/supplementary/scripts/`): `02_build_tables.py` (the per-cell rows and the per-library values) and `04_filter_parameters.py` (the filter parameters and the status of the re-run).
- The scRNA table script of the SRA revision of the supplementary tables (2026-12-05, `scripts/scrna/build.py`): the SRA mapping and the workbook layout.
