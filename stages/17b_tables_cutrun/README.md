# CUT&RUN library tables

Stage folder: `stages/17b_tables_cutrun/`

This stage makes three supplementary tables on the CUT&RUN libraries. It starts from the processed CUT&RUN QC files in the data.

| Key | Title | Contents | Sheets |
|---|---|---|---|
| `cutrun_samples` | CUT&RUN libraries of the network | The 21 analyzed (library, control) pairs of the network, one library per network factor | `Info`, `Data` (21 rows) |
| `cutrun_not_selected` | CUT&RUN libraries not selected | The 22 (library, control) pairs not selected for 17 of the 21 network factors, with QC at q = 0.075 | `Info`, `Data` (22 rows) |
| `cutrun_selection_check` | CUT&RUN library selection check | Candidate libraries per network factor at q = 0.05 and 0.075, and whether the selected library has the most fragments, the highest SNR ratio and the most peaks | `Info`, `Data` (42 rows) |

## Run

```bash
uv run python stages/17b_tables_cutrun/run.py
uv run python stages/17b_tables_cutrun/verify.py
```

- Time: about 1 second for each script. Memory: less than 100 MB.
- Needs: the core part of the data. No other stage. No R.
- Stages 17f and 18d read the tables of this stage.
- To make or check some tables only, add `--key KEY` one or more times.

## Expected

`verify.py` prints `PASS`. Each workbook matches the published workbook:

- The same sheets, in the same order.
- In every sheet, the `Info` sheet included, each cell has the same value, the same type (text or number) and the same number format.

Each TSV file matches the published TSV file.

## Outputs

The stage writes to `outputs/17b_tables_cutrun/`.

| File | Paper item | Contents |
|---|---|---|
| `<key>.xlsx` | Table `<key>` | The workbook, with the sheet `Info` first |
| `<key>.tsv` | Table `<key>` | The `Data` sheet as TSV. The text of the `Info` sheet is in `#` lines |

## Inputs

Paths are in `data/`.

| Path | Contents |
|---|---|
| `cnr/qc/macs2_peaks_2026-08-11_nodups_q<q>_fe1.0_all_peak_calling_qc.csv` | Peak-calling QC of all library pairs at q = 0.025, 0.05, 0.075, 0.10 and 0.125 |
| `cnr/selected_CnR_PeakFiles_2026-08-11_nodups_q0.125_fe1.0.csv` | The peak file of each of the 21 factors (the network map) |
| `cnr/all_PRJ_MJ_lab_metadata.tsv` | Metadata of the CUT&RUN libraries |
| `cnr/instrument_info.txt` | Instrument, flowcell, lanes, read length and first header of each FASTQ file |
| `cnr/fastqc/<library>/<library>_R<1,2>_001_fastqc_data.txt` | FastQC reports of the 21 selected libraries and of IgG_CnR |
| `sra/sra_accessions_PRJNA1573244.tsv` | SRA accessions |
| `decisions/*.tsv` (in this stage folder) | Choices of the authors that the processed files do not hold, such as library names and the list of pairs that were not selected |

The FASTQ files are not in the data. `instrument_info.txt` gives their header values.

Only `verify.py` reads the published workbooks and TSV files `reference/<key>.xlsx` and `reference/<key>.tsv`.

## Method

1. Network map. Each factor has one peak file, `<library>_Vs_<control>_peaks.narrowPeak`. The library is the selected library of the factor. The control is IgG_CnR for all 21 factors.
2. `cutrun_samples`. The table has one row for each factor, in the order of the network map. Target, Tag, Antibody and Metadata controls come from the metadata. Assay is CUT&Tag when the library name ends in `_CnT`, else CUT&RUN. Read pairs and Read len come from the FastQC report of read 1. The reports of read 1 and read 2 must agree. Instrument, Flowcell, Seq run and Read len (FASTQ) come from `instrument_info.txt`. The instrument model is NextSeq 1000/2000 for an instrument ID that starts with VH. It is MiSeq/MiniSeq for an ID that starts with M. The QC file at q = 0.075 gives Fragments, Control fragments, `Peaks q0.075`, FRiP and Density SNR. The peak numbers of the five QC files give Min peaks, Max peaks and `Peaks q0.025–0.125`. SRA run and BioSample come from the SRA table.
3. Candidates. The candidates of a factor are the peak files against IgG_CnR whose library name contains none of the words mAID, KD, Extracellular, CnT, IgG and positive. The factor of a library is its name without `-Myc`, `-V5` or `-Ty` and without the text from the first underscore.
4. `cutrun_selection_check`. For each q value (0.05 and 0.075) and factor, list the candidates and the candidate with the most fragments, the highest SNR ratio and the most peaks. The SNR ratio is the column `Target_Control_Density_SNR_Ratio` of the QC file. A candidate dominates the selected library when it has the same or more fragments and the same or a higher SNR ratio, and more of one of the two.
5. `cutrun_not_selected`. For each pair that was not selected, give the QC values at q = 0.075 of the pair and of the selected library of the factor. More peaks, More fragments and Higher SNR are yes when the value of the pair is higher. In candidate set is yes when the control is IgG_CnR and the library is a candidate at q = 0.075.

## Notes for readers

- The library `AP2XI-5_CnR_rep2` is a library of AP2IX-5. Its FASTQ index agrees with the prep-sheet row of AP2IX-5, and the experimenter confirmed this. The tables name it `AP2IX-5_CnR_rep3` and count it as a candidate of AP2IX-5, not of AP2XI-5.
- Nine selected libraries and the two IgG1 controls carry the SRA library ID as their name. Three selected libraries are not in the SRA deposit. They carry the name of the prep sheet: `AAF1-Ty_CnR`, `AP2XII-2-Ty_CnR` and `ASF1_CnR_2024`.
- The table `cutrun_samples` has no co-occupancy columns, because co-occupancy is not part of the study.
