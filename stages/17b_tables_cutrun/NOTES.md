# Notes on stage 17b (for maintainers)

## References

`verify.py` reads the published workbooks and TSV files `data/reference/<key>.xlsx` and `data/reference/<key>.tsv`. They are the revision of 2026-12-05 with the SRA names. `cutrun_samples` also has the changes of 2026-12-07: the SRA names of the controls in Metadata controls and the MiSeq note.

`verify.py` compares each TSV cell by cell with the `Data` sheet and byte for byte with the reference TSV. It reports the workbooks that are identical byte for byte. Add `--bytes` to make a workbook with different bytes a failure. At the last check, the three workbooks and the three TSV files were identical byte for byte.

## Inputs

- The original run had eight network map files with the same contents. The bundle has one of them.
- The instrument columns come from the FASTQ headers. `instrument_info.txt` gives these values for each FASTQ file, so the FASTQ files are not in the bundle.
- The stage maps only the FASTQ files of the 22 libraries that it uses (the files that their FastQC reports name). It checks that each file name agrees with the library name. Thus the bundle has only 44 FastQC reports.

## Decisions of the authors (`decisions/`)

| File | Decision |
|---|---|
| `library_names.tsv` | The table name of a library when it is not the lab name. With the basis "SRA library_ID", the name is the library_ID of BioProject PRJNA1573244: 9 selected libraries and the 2 IgG1 controls in Metadata controls. With the basis "prep sheet", the name comes from the prep sheet, because the library is not in the deposit: AAF1_CnR is AAF1-Ty_CnR, AP2XII-2_CnR is AP2XII-2-Ty_CnR and ASF1_CnR_2024 is the name of ASF1_CnR |
| `relabel.tsv` | AP2XI-5_CnR_rep2 is a library of AP2IX-5. Its FASTQ index agrees with the prep-sheet row of AP2IX-5 (prep 2024-02-29). The experimenter confirmed this on 2026-11-17. Its table name is AP2IX-5_CnR_rep3, and it is a candidate of AP2IX-5, not of AP2XI-5 |
| `not_selected.tsv` | The library pairs of `cutrun_not_selected` in table order, with the factor, the control and the text of Kind. The two pairs with a tag-matched IgG1 control have a date in the column `removed` (decision of 2026-10-28). `run.py` does not write these pairs |
| `columns.tsv` | The published columns of each table in order, the field of each column, and the number of decimals |

The original build of `cutrun_samples` also had the fields Perturbation (none in all 21 rows), Use and Labmate_Group (co-occupancy analysis) and Note (empty in all 21 rows), and 26 co-occupancy pairs. The authors removed these columns and rows on 2026-10-28. The stage does not make them. It stops if a selected library is a perturbation library, because the Info text says that there is none.

## Method details

- Candidate factor aliases are in `run.py` (for example MYBX is Cdc5). `relabel.tsv` gives the factor of a relabeled library. This is the pre-filter of the network notebook.
- Library names in Metadata controls change as `library_names.tsv` gives.
- A MiSeq instrument ID gets the text "MiSeq-style flowcell" when the flowcell has the form 000000000-XXXXX.
- FRiP has four decimals and Density SNR has two. The SNR ratio has three. The stage rounds the values of the QC file one time. The original build rounded FRiP to six decimals and Density SNR to four decimals, and the values are the same in all rows.
- The FASTQ files of a library are the files that its FastQC reports name.
- Info text: the text was edited by hand and exists only in the published workbooks. `extract_info.py` copied it to `text/<key>.info.json`. `run.py` writes it back without changes. The TSV files get the same text as `#` lines. `run.py` stops if the sheet, the row number or the column names in this text do not agree with the data. It also stops if the data do not agree with these statements of the text: the QC values of IgG_CnR in the notes of `cutrun_samples`, the 17 factors of `cutrun_not_selected`, and the two notes on the peaks and on AP2IX-5 in `cutrun_selection_check`.

## Layout of the workbooks

The layout comes from the CUT&RUN table writer of the SRA revision (`write_xlsx_info_first` in `src/tgrn_paper/supp_table.py`). The width of a data column is the length of its longest text plus 2, from 8.7 to 62. In `cutrun_samples`, the column Metadata controls has the width 25. The authors set this width before the controls got their SRA names.

The authors changed `cutrun_samples` on 2026-12-07 with openpyxl 3.1.5. Thus `run.py` writes this workbook with xlsxwriter, then opens it and saves it again with openpyxl. It uses the creation time (2026-12-05) and the save time (2026-12-07) of the published workbook. Byte identity needs the versions of xlsxwriter and openpyxl in `uv.lock`.

## Differences from the original procedure

- The original procedure had three steps: the build script, edits by hand on 2026-10-28, and the scripts of 2026-12-05, which started from the workbooks of 2026-10-27. The stage does all steps from the processed files. The decisions are in `decisions/` and `text/`.
- The original build mapped all FASTQ files of `instrument_info.txt` to libraries, with three methods.

## Code origin

The code comes from two sources that have no version control:

- The CUT&RUN table build script of the methods work (`cut-and-run/supplementary/scripts/build_cnr_tables.py`): the network map, the candidates, the FastQC and instrument values, and the rows of the three tables.
- The CUT&RUN scripts of the SRA revision of the supplementary tables (2026-12-05, `scripts/cutrun/`): the renames, the relabel and the recalculation of `cutrun_selection_check` (`build.py`, `calc.py`, `recompute.py`), and the workbook layout (`write.py`).
