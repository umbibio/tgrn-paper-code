# Notes on stage 17f (for maintainers)

## References and verification

- `verify.py` reads the published workbooks `data/reference/<key>.xlsx`. `software_versions` and `pf_stage_markers` are the workbooks of the table set of 2026-10-27, with the hand edits of 2026-10-28. `sequencing_accessions` is the workbook of 2026-12-07 (`supp_tables/sequencing_accessions/`). The three files are identical byte for byte to the files of the v5 staging set (`MAPPING.tsv`).
- The v8 manuscript (2026-12-17) makes the gene communities Figure 4 (it was Figure 5). On 2026-12-18 two reference copies were replaced. `software_versions` is a fixed copy with the new figure label: only the cell Data A78 differs ("Figure 2, Figure 3 and Figure 5" to "Figure 2, Figure 3 and Figure 4"). `sequencing_accessions` is the revision of 2026-12-18: the four reciprocal CUT&RUN runs now link to the target tables `cdc5_snip1_targets` and `aaf1_ap2xi5_targets`, not to the CUT&RUN GO and Venn tables. Only the Tables cells of these four runs differ (Data K49, K51, K52 and K53). The revision also has a new creation time (`CREATED` in `run.py`).
- `verify.py` compares each workbook cell by cell (value, type and number format) and each TSV file cell by cell with its sheet of the reference workbook. In the TSV file, a text cell of the workbook must have the same text, and a number cell the same number. Thus a version such as 2.10 stays text. Add `--bytes` to make a workbook with different bytes a failure. At the last check (2026-12-18), the three workbooks were identical byte for byte.
- The bundle has no reference TSV files for this stage. When the stage was built, `software_versions.tsv` and `pf_stage_markers.tsv` were identical byte for byte to the TSV files of the table set of 2026-10-27 (`tsv/`). The TSV file of 2026-12-07 (`supp_tables/sequencing_accessions/sequencing_accessions.tsv`) is another product: Pandoc cells (italic species) and `@tbl` keys in the Tables column. The stage does not make it. Its TSV file has the cells of the workbook.
- `run.py` takes about 11 seconds and 470 MB. Most of it is the token scan of the TSV files of the other stages (the per-cell TSV of stage 17c has 62 MB). `verify.py` takes about 2 seconds and 130 MB.

## software_versions

### Source

Two candidate sources were checked against the staged workbook:

- `software_versions.current.tsv` (table set of 2026-10-27): the export of the manuscript table `tbl:software_versions` on main after commit afe7998beda4 (2026-10-25). It has the four published columns. The Reference column has the citation keys of the manuscript.
- `internal/software_versions_evidence.tsv`: the same 82 rows with the columns Environment and steps, Tool, Version, Evidence and Record. It has no Reference column. Evidence and Record are internal notes that are not for publication (author decision 2026-10-28). It has 11 of the version fills, but not the six author statements of 2026-10-28 and not the figure numbers.

The source of the stage is `software_versions.current.tsv` (`data/curated/`). With the edits of 2026-10-28 in `decisions/`, it gives the staged workbook byte for byte. The evidence file cannot give the Reference column, and it holds internal notes, so it is not bundled.

### Decisions of the authors (`decisions/sv_*.tsv`)

| File | Decision |
|---|---|
| `sv_cell_edits.tsv` | 16 cells, each with the row, the tool, the source text and the published text. 14 Version cells: author statements of 2026-10-28 (sclab 0.4.2 in rows 9, 40 and 46, bbknn 1.6.0, ALRA 0.0.0.9000, velocyto 0.17.17, scVelo 0.3.4, the dynamicTreeCut port), environment records (igraph 0.11.8, umap-learn 0.5.12, the gene-communities and figure-test rows) and the reconstructed best guesses that the authors accepted, in five cells (scikit-learn 1.6.1, SciPy 1.15.1 in two rows, scanpy 1.11.5, the Pf display row, the peak-gene row). Two Reference cells: "this study" added to the dynamicTreeCut port, and the placeholder `[citation]` of the Functional Annotator row set to "this study" |
| `sv_text_replacements.tsv` | The figure keys `@fig:...` of the column Environment and steps written as Figure 2, 3 and 4 (Figure 4 since the v8 manuscript). "SI13" written as "Supplementary Information on motifs" |
| `sv_reference_keys.tsv` | Author decision 2026-10-28: a citation is a plain PMID or DOI, else a software URL. The prefixes `pmid:`, `doi:` and `arxiv:` (an arXiv key is its arXiv DOI), and the 24 named keys of the bibliography with their published form |

The row numbers of `sv_cell_edits.tsv` count the header as row 1, as the notes of the table set do. `run.py` stops if a cell does not have the source text of the decision, if a replacement finds nothing or if a citation key has no decision.

`run.py` checks these statements of the Info text: the first row has an environment (a blank cell continues the group above), every Reference part is a PMID, a DOI, a URL or "this study", and no placeholder or citation key remains.

### Layout

The published workbook was written by xlsxwriter (created 2026-10-28 14:49:48) and then saved again by openpyxl 3.1.5 (2026-10-28 23:24:05 UTC) after the Reference conversion. The stage writes it in the same two steps:

1. `write_xlsx` with `InfoStyle(header="bold", wrap_all=True, plain_name_columns=True)`.
2. openpyxl loads the workbook and saves it again. The creator field is set to `openpyxl`, the save time to `SV_SAVED` and the time of the zip members to `SV_ZIP_TIME` (local time, 2-second resolution). The stage also reads every cell of `Info` once, as the edit did. This gives the blank rows 2 and 5 an empty row element.

These constants are in `run.py`, with the column widths (`WIDTHS`). The xlsxwriter width 60.7 gives the published width 61.42578125.

## pf_stage_markers

### Source

`data/curated/sctype_pfal_stage_markers_mca.csv` is the marker list that the notebook `KD.prefilter.ipynb` of the *Pf*Cdc5 analysis gives to `classify_cells` of sclab (cell 37). It comes from differential expression between the annotated stages of the Malaria Cell Atlas (author statement 2026-10-18, Dogga et al. 2024, PMID 38696552). No script or object of this differential expression is in the project or in this repository. The test, the P-value adjustment, the origin of the 7,408 cells and the selection rule are not recorded (open item of the table set, `RETOUCH_LATER.md` item 5).

### Decisions (`decisions/pf_*.tsv`)

| File | Decision |
|---|---|
| `pf_columns.tsv` | The published name of each source column, in order. The decimal values have 16 significant digits, the whole numbers are integers (the UMI counts are decimals in the source) |
| `pf_stages.tsv` | The stage order of the rows |

The Significant column of the first version (yes in all rows) was dropped on 2026-10-28 (author decision). The source has no such column, so no decision is needed.

### Float parsing

The published values come from `pandas.read_csv` with its default parser up to pandas 3.0 ("high", `precise_xstrtod`). That parser keeps at most 17 digits and can be one unit in the last place away from the nearest double. pandas 3.1 (the version of the uv environment) reads the nearest double, and the option `float_precision` no longer changes it. With pandas 3.1, 3,250 cells differ in the 16th digit. `run.py` therefore has a port of `precise_xstrtod`. On 2026-12-10 the port gave the same double as pandas 3.0.6 for all 18,824 decimal values of the file. The workbook then matches byte for byte. The TSV file has the 16-digit values of the workbook (rounding with `significant16`).

### Checks of the Info text

`run.py` stops if the data do not agree with these statements: 1,448 rows and 1,371 distinct genes, Adj. P below 0.05, absolute logFC above 1.9, detection of at least 0.10 in the group where the gene is higher, Marker sign equal to the sign of logFC, Mean equal to UMIs divided by Cells, and gene IDs of the forms PF3D7, Pf3D7lncRNA and TCONS.

### Info text and the data

- The Info text says that each stage "was compared with all other cells of the atlas dataset". The group sizes (Cells divided by Detected) give 7,408 cells in each of the six contrasts (for example ring 1,364 and 6,044). The atlas has more cells. The comparison was thus against the other cells of a subset of 7,408 cells, whose origin is not recorded.
- The Data description still has the word "complete", which the Info review of 2026-10-28 marked as undefined.

### Layout

`write_xlsx` with `InfoStyle(plain_name_columns=True, title_height=48)`. The option `title_height` was added to the shared writer for this workbook (see below).

## sequencing_accessions

### Builder

The table was built by `build_seq_acc.py` (`supp_tables/sequencing_accessions/`, sha256 bbd6b52e..., no version control). The stage follows it step by step:

1. Runs: the 56 data rows of the SRA list, then the two reused runs of BioProject PRJNA1002574 (`seq_reused_runs.tsv`).
2. Lab names: `Library` to `Lab name` of `cutrun_samples` (stage 17b), `SRA library_ID` to `Library` of `scrna_qc_summary` (stage 17c), and the two tag-matched IgG1 controls (`seq_lab_names.tsv`, the names of `stages/17b_tables_cutrun/decisions/library_names.tsv`, which `run.py` checks).
3. Description: the first rule of `seq_library_rules.tsv` whose pattern matches the whole library name. The builder had these rules in code. The rule for the reciprocal CUT&RUN and the rule for the untreated CUT&RUN are each split into two rows (with a tag and with no tag). The result is the same.
4. Tables: a run is linked to a table when its library name, lab name or run accession is a token of the TSV files of the table (`seq_scanned_tables.tsv`). A token is a part of a line split at tabs, commas, semicolons, spaces and parentheses, with `.:'"` stripped at both ends. Then the links of `seq_manual_links.tsv` are added.
5. Order: the row groups of `group()` in `run.py` (wild-type scRNA-seq, knockdown scRNA-seq, CUT&RUN of the factors, IgG controls, reciprocal CUT&RUN, scATAC-seq and multiome, *P. falciparum*), then the library name (or the lab name of a reused run).
6. Tables column: the table numbers of `table_numbers.tsv`, in number order.

The builder read the TSV files of the table sets of 2026-10-27 and 2026-12-05. The stage reads the TSV files that stages 11 and 17a to 17f write. On 2026-12-10 all 30 TSV files that the builder read were identical byte for byte to the outputs of the stages, so the token sets are the same.

### Token match and the Info text

The builder read all lines of the TSV files, the `#` lines of the Info text included. The stage does the same. One link comes only from the Info text: IgG_CnR (SRR25532654) is linked to `cutrun_selection_check`, because the definition of its Candidates column names IgG_CnR. No data row of that table names IgG_CnR. With the data rows only, the Tables cell of IgG_CnR loses the number of `cutrun_selection_check` and the check fails in one cell. `run.py` prints each link that comes only from the Info text. The authors can decide whether this link stays.

### Tables outside this repository

The builder reads no table that is outside this repository. Its links to the four collaborator tables `pfcdc5_ring_degs`, `pfcdc5_schizont_degs`, `cdc5_snip1_targets` and `aaf1_ap2xi5_targets` were written by hand from the manuscript text (2026-12-07). On 2026-12-18 (v8 manuscript), the links of the four reciprocal CUT&RUN runs changed from `cdc5_snip1_cnr_go_venn` and `aaf1_ap2xi5_cnr_go_venn` to the target tables. The collaborator tables were not searched. Its links of the three *P. falciparum* runs to `pf_stage_markers` were also written by hand, because the marker table names no library. These 11 links are in `seq_manual_links.tsv` (library name and key only). No collaborator workbook is in the bundle.

### Table numbers

The Tables column of the published table prints table numbers. They are published content. `decisions/table_numbers.tsv` maps each key to its number (the numbers of the v5 staging set and of the final key list of 2026-12-07, checked again on 2026-12-18). When the numbering of the manuscript changes, change this file and the reference workbook together. Then the stage makes the new table. The public documents of the repository name the tables by key only.

### Checks

`run.py` checks the 58 rows (56 runs of the SRA list and 2 reused runs), 58 distinct run accessions, the PRJNA1573244 rows against the SRA list, and the five runs that no table uses (RH_WT_scATAC, the two multiome runs, and the two reciprocal CUT&RUN runs of AAF1 and AP2III-2).

### Layout

The workbook has one sheet, `Data`, and no `Info` sheet. The column definitions exist only in the notes of the builder (`sequencing_accessions.notes.md`). `write_data_only` in `run.py` has the layout of the builder: shared strings (no constant memory), a bold, frozen header row, every cell as text, no column widths and no autofilter. The creation time of the published file is in `CREATED`.

## Inputs

All inputs are in the core part. Size added to the core part: 0.66 MB (5 files). The core part now has 494 files (1.28 GB on disk), manifest id 296e2223. The core bundle was packed again: `tgrn-paper-code-data-core-296e2223.tar.gz`, 1,160,552,261 bytes (1.16 GB).

| Input | Size | Note |
|---|---|---|
| `curated/software_versions.current.tsv` | 6,647 B | Fixed input. From the table set of 2026-10-27 |
| `curated/sctype_pfal_stage_markers_mca.csv` | 373,533 B | Fixed input. From the *Pf*Cdc5 project (`pfalciparum/CEF1_v2/`) |
| `reference/software_versions.xlsx` | 10,159 B | |
| `reference/pf_stage_markers.xlsx` | 260,024 B | |
| `reference/sequencing_accessions.xlsx` | 9,298 B | |

The SRA list `sra/sra_accessions_PRJNA1573244.tsv` was already in the bundle. Its data rows are identical to the list that the builder read.

## Changes of the shared writer

Two changes of `src/tgrn_paper/supp_table.py` (2026-12-10):

- `InfoStyle(title_height=...)`: the title is merged across Info columns A to C, bold, aligned to the top and wraps, in a row of this height (`pf_stage_markers`).
- `tsv_value`: a text with a double quote, a tab or a line break is quoted as the csv module quotes it. One cell of `software_versions` has double quotes ("Curated"). The TSV files of the table set of 2026-10-27 quote it.

The defaults give the earlier output. After the change, stages 17a to 17e were run again and their checks passed, with the same bytes as before for all their workbooks and TSV files.

## Code origin

- `run.py` was written for this repository. The `sequencing_accessions` part follows `build_seq_acc.py`: the token rule, the row groups and the workbook layout are copied, and the description rules, reused runs, lab names, links and numbers moved to `decisions/` (see `src/tgrn_paper/NOTICE`).
- `precise_xstrtod` in `run.py` is a port of the function of the same name of pandas (`pandas/_libs/src/parser/tokenizer.c`). BSD 3-Clause License, see `LICENSE-pandas` in this folder.
- `verify.py` is the script of stage 17e, with the keys of this stage and a text comparison of the TSV cells. `extract_info.py` is the script of stage 17e, with the two keys that have an `Info` sheet.
