# Stage 17b: CUT&RUN library tables

This stage makes three supplementary tables. It starts from the processed CUT&RUN QC files in the input bundle.

| Key | Sheets | Contents |
|---|---|---|
| `cutrun_samples` | `Info`, `Data` (21 rows) | The selected library of each of the 21 network factors, with the SRA accessions, the metadata, the sequencing run and the QC values |
| `cutrun_not_selected` | `Info`, `Data` (22 rows) | The 22 library pairs that were not selected, with their QC values next to the QC values of the selected library |
| `cutrun_selection_check` | `Info`, `Data` (42 rows) | The candidate libraries of each factor at q = 0.05 and q = 0.075, and whether the selected library has the most fragments, the highest SNR ratio and the most peaks |

## Inputs

| Path | Contents | Used for |
|---|---|---|
| `data/cnr/qc/macs2_peaks_2026-08-11_nodups_q<q>_fe1.0_all_peak_calling_qc.csv` | Peak-calling QC of all library pairs at q = 0.025, 0.05, 0.075, 0.10 and 0.125 | All |
| `data/cnr/selected_CnR_PeakFiles_2026-08-11_nodups_q0.125_fe1.0.csv` | Network map: the peak file of each of the 21 factors | All |
| `data/cnr/all_PRJ_MJ_lab_metadata.tsv` | Metadata of the CUT&RUN libraries | `cutrun_samples` |
| `data/cnr/instrument_info.txt` | Instrument, flowcell, lanes, read length and first header of each FASTQ file | `cutrun_samples` |
| `data/cnr/fastqc/<library>/<library>_R<1,2>_001_fastqc_data.txt` | FastQC reports of the 21 selected libraries and of IgG_CnR | `cutrun_samples` |
| `data/sra/sra_accessions_PRJNA1573244.tsv` | SRA accessions of BioProject PRJNA1573244 | `cutrun_samples` |
| `decisions/*.tsv` (in this folder) | The decisions of the authors (see below) | All |
| `text/<key>.info.json` (in this folder) | The text of the `Info` sheet of each table | All |

The original run had eight network map files with the same contents. The bundle has one of them. The instrument columns come from the FASTQ headers. `instrument_info.txt` gives these values for each FASTQ file. Thus, the FASTQ files are not in the bundle.

Only `verify.py` reads the references: the published workbooks and TSV files `data/reference/<key>.xlsx` and `data/reference/<key>.tsv`. They are the revision of 2026-12-05 with the SRA names. `cutrun_samples` also has the changes of 2026-12-07 (SRA names of the controls in Metadata controls and the MiSeq note).

## Decisions of the authors

The published tables include decisions that are not in the processed files. The folder `decisions/` gives them as small tables. `run.py` applies them.

| File | Decision |
|---|---|
| `library_names.tsv` | The table name of a library when it is not the lab name. With the basis "SRA library_ID", the name is the library_ID of BioProject PRJNA1573244: 9 selected libraries and the 2 IgG1 controls in Metadata controls. With the basis "prep sheet", the name comes from the prep sheet, because the library is not in the deposit: AAF1_CnR is AAF1-Ty_CnR, AP2XII-2_CnR is AP2XII-2-Ty_CnR and ASF1_CnR is ASF1_CnR_2024 |
| `relabel.tsv` | AP2XI-5_CnR_rep2 is a library of AP2IX-5. Its FASTQ index agrees with the prep-sheet row of AP2IX-5 (prep 2024-02-29). The experimenter confirmed this on 2026-11-17. Its table name is AP2IX-5_CnR_rep3, and it is a candidate of AP2IX-5, not of AP2XI-5 |
| `not_selected.tsv` | The library pairs of `cutrun_not_selected` in table order, with the factor, the control and the text of Kind. The two pairs with a tag-matched IgG1 control have a date in the column `removed` (decision of 2026-10-28). `run.py` does not write these pairs |
| `columns.tsv` | The published columns of each table in order, the field of each column, and the number of decimals |

The original build of `cutrun_samples` also had the fields Perturbation (none in all 21 rows), Use and Labmate_Group (co-occupancy analysis) and Note (empty in all 21 rows), and 26 co-occupancy pairs. The authors removed these columns and rows on 2026-10-28, because co-occupancy is not part of the study. The stage does not make them. It stops if a selected library is a perturbation library, because the Info text says that there is none.

## Method

**Network map.** Each factor has one peak file, `<library>_Vs_<control>_peaks.narrowPeak`. The library is the selected library of the factor. The control is IgG_CnR for all 21 factors.

**`cutrun_samples`.** The table has one row for each factor, in the order of the network map. Target, Tag, Antibody and Metadata controls come from the metadata. The names in Metadata controls change as `library_names.tsv` gives. Assay is CUT&Tag when the library name ends in `_CnT`, else CUT&RUN. Read pairs and Read len come from the FastQC report of read 1. The reports of read 1 and read 2 must agree. The FASTQ files of a library are the files that its FastQC reports name. Their rows in `instrument_info.txt` give Instrument, Flowcell, Seq run (instrument:run) and Read len (FASTQ). The model is NextSeq 1000/2000 for an instrument ID that starts with VH. It is MiSeq/MiniSeq for an ID that starts with M, with "MiSeq-style flowcell" when the flowcell has the form 000000000-XXXXX. The QC file at q = 0.075 gives Fragments, Control fragments, Peaks q0.075, FRiP (four decimals) and Density SNR (two decimals). The peak numbers of the five QC files give Min peaks, Max peaks and Peaks q0.025–0.125. SRA run and BioSample come from the SRA table.

**Candidates.** The candidates of a factor are the narrowPeak pairs against IgG_CnR whose library name contains none of the words mAID, KD, Extracellular, CnT, IgG and positive. The factor of a library is its name without -Myc, -V5 or -Ty and without the text from the first underscore, with the aliases in `run.py` (for example MYBX is Cdc5). This is the pre-filter of the network notebook. `relabel.tsv` gives the factor of a relabeled library.

**`cutrun_selection_check`.** For each q value (0.05 and 0.075) and factor, the table gives the candidates and the candidate with the most fragments, the highest SNR ratio and the most peaks. The SNR ratio is the column `Target_Control_Density_SNR_Ratio` of the QC file, to three decimals. A candidate dominates the selected library when it has the same or more fragments and the same or a higher SNR ratio, and more of one of the two.

**`cutrun_not_selected`.** For each pair of `not_selected.tsv`, the table gives the QC values at q = 0.075 of the pair and of the selected library of the factor. FRiP has four decimals and the SNR ratio has three. More peaks, More fragments and Higher SNR are yes when the value of the pair is higher. In candidate set is yes when the control is IgG_CnR and the library is a candidate at q = 0.075.

**Text.** The text of the `Info` sheets was edited by hand. It exists only in the published workbooks. `extract_info.py` copied it to `text/`, and `run.py` writes it back without changes. The TSV files get the same text as comment lines. `run.py` stops if the sheet, the row number or the column names in this text do not agree with the data. It also stops if the data do not agree with these statements of the text: the QC values of IgG_CnR in the notes of `cutrun_samples`, the 17 factors of `cutrun_not_selected`, and the two notes on the peaks and on AP2IX-5 in `cutrun_selection_check`.

## Outputs

The stage writes to `outputs/17b_tables_cutrun/`.

| File | Contents |
|---|---|
| `<key>.xlsx` | The workbook of each table, with the sheet `Info` first |
| `<key>.tsv` | The `Data` sheet as TSV. The text of the `Info` sheet is in the comment lines that start with `#` |

## Run

```bash
uv run python stages/17b_tables_cutrun/run.py
uv run python stages/17b_tables_cutrun/verify.py
```

To make or verify only some tables, add `--key KEY` one or more times. Each script takes about one second and uses less than 100 MB of memory.

## Verification

`verify.py` compares each workbook with its reference. The sheets must be the same, in the same order. In each sheet, the `Info` sheet included, each cell must have the same value, the same type (text or number) and the same number format. The script compares each TSV file cell by cell with the `Data` sheet of the reference workbook, and byte for byte with the reference TSV file. It reports the workbooks that are identical byte for byte. To make a workbook with different bytes a failure, add `--bytes`.

At present, the three workbooks and the three TSV files are identical byte for byte to the references.

## Layout of the workbooks

The layout comes from the CUT&RUN table writer of the SRA revision (`write_xlsx_info_first` in `src/tgrn_paper/supp_table.py`). The width of a data column is the length of its longest text plus 2, from 8.7 to 62. In `cutrun_samples`, the column Metadata controls has the width 25. The authors set this width before the controls got their SRA names.

The authors changed `cutrun_samples` on 2026-12-07 with openpyxl 3.1.5. Thus, `run.py` writes this workbook with xlsxwriter, then opens it and saves it again with openpyxl. It uses the creation time (2026-12-05) and the save time (2026-12-07) of the published workbook. Byte identity needs the versions of xlsxwriter and openpyxl in `uv.lock`.

## Differences from the original procedure

- The original procedure had three steps: the build script, edits by hand on 2026-10-28, and the scripts of 2026-12-05, which started from the workbooks of 2026-10-27. The stage does all steps from the processed files. The decisions are in `decisions/` and `text/`.
- The original build mapped all FASTQ files of `instrument_info.txt` to libraries, with three methods. The stage maps only the FASTQ files of the 22 libraries that it uses: the files that their FastQC reports name. It checks that each file name agrees with the library name. Thus, the bundle has only 44 FastQC reports.
- The original build rounded FRiP to six decimals and Density SNR to four decimals. The published tables give them to four and two decimals. The stage rounds the values of the QC file one time. The values are the same in all rows.

## Code origin

The code comes from two sources that have no version control:

- The CUT&RUN table build script of the methods work (`cut-and-run/supplementary/scripts/build_cnr_tables.py`): the network map, the candidates, the FastQC and instrument values, and the rows of the three tables.
- The CUT&RUN scripts of the SRA revision of the supplementary tables (2026-12-05, `scripts/cutrun/`): the renames, the relabel and the recalculation of `cutrun_selection_check` (`build.py`, `calc.py`, `recompute.py`), and the workbook layout (`write.py`).
