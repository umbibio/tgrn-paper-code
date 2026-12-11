# Supplementary tables from curated and external inputs

Stage folder: `stages/17f_tables_curated/`

This stage makes three supplementary tables. Two of them come from fixed inputs that were curated by hand or that come from an external source. The repository has no upstream analysis for these two tables. The stage only assembles the workbooks. The third table lists the sequencing runs of the paper and the tables that use each run.

| Key | Title | Sheets | Source |
|---|---|---|---|
| `software_versions` | Software and versions | `Info`, `Data` (82 rows) | Curated by hand: the software table of the manuscript |
| `pf_stage_markers` | *Plasmodium falciparum* stage markers | `Info`, `Data` (1,448 rows) | External: stage markers from the Malaria Cell Atlas |
| `sequencing_accessions` | Sequencing libraries and accessions | `Data` (58 rows) | The SRA accession list and the other tables of this repository |

## Run

Run the other table stages first. Stage 17f reads their TSV files to find the tables that use each sequencing run.

```bash
for s in 11_pareto_front 17a_tables_bundled 17b_tables_cutrun 17c_tables_scrna 18a_seminar_grn_caches 17d_tables_communities 17e_tables_annotation; do
  uv run python stages/$s/run.py || break
done
uv run python stages/17f_tables_curated/run.py
uv run python stages/17f_tables_curated/verify.py
```

- Time: `run.py` about 10 seconds, `verify.py` about 2 seconds. Memory: about 470 MB and 130 MB.
- Needs: the core part of the data, and the outputs of stages 11, 17a, 17b, 17c, 17d and 17e. No R.
- To make or check some tables only, add `--key KEY` one or more times, for example `--key pf_stage_markers`. Only `sequencing_accessions` needs the outputs of the other stages. It also reads the TSV files of the two other tables of this stage, so make them first.

## Expected

`verify.py` prints `PASS`. Each of the three workbooks matches the published workbook:

- The same sheets, in the same order.
- In every sheet, the `Info` sheet included, each cell has the same value, the same type (text or number) and the same number format.

The script also compares each TSV file with its sheet of the published workbook.

## Outputs

The stage writes to `outputs/17f_tables_curated/`.

| File | Paper item | Contents |
|---|---|---|
| `<key>.xlsx` | Table `<key>` | The workbook. `software_versions` and `pf_stage_markers` have the sheet `Info` first. `sequencing_accessions` has no `Info` sheet |
| `software_versions.tsv`, `pf_stage_markers.tsv` | Tables `software_versions` and `pf_stage_markers` | The `Data` sheet as TSV. The text of the `Info` sheet is in `#` lines |
| `sequencing_accessions.tsv` | Table `sequencing_accessions` | The `Data` sheet as TSV, with no `#` lines |

## Inputs

Paths are in `data/`.

| Path | Contents | Used for |
|---|---|---|
| `curated/software_versions.current.tsv` | The software table of the manuscript (export of 2026-10-25): environment and steps, tool, version and the citation keys of the manuscript. A fixed input, curated by hand | `software_versions` |
| `curated/sctype_pfal_stage_markers_mca.csv` | The stage-marker genes of the sc-type stage labels of the *Pf*Cdc5 knockdown. They come from differential expression between the annotated stages of the Malaria Cell Atlas (Dogga et al. 2024). A fixed input from an external source | `pf_stage_markers` |
| `sra/sra_accessions_PRJNA1573244.tsv` | The library name, run and BioSample of each of the 56 runs of BioProject PRJNA1573244 | `sequencing_accessions` |
| `decisions/*.tsv` (in this stage folder) | Choices of the authors that the inputs do not hold: the edits of the software table, the form of each reference, the marker columns and stage order, the description of each library, the two reused runs, the links from the manuscript text and the table numbers | All tables |

`sequencing_accessions` also reads the TSV files that stages 11 and 17a to 17f write in `outputs/`.

Only `verify.py` reads the published workbooks in `reference/`.

## Method

1. `software_versions`. The stage reads the manuscript table. It applies the edits of the authors of 2026-10-28: versions that were filled in, two references, and figure keys written as figure numbers. It then writes each citation key of the manuscript as a PMID, a DOI or a software URL.
2. `pf_stage_markers`. The stage reads the marker list and renames its columns. It orders the rows by stage (ring, trophozoite, schizont, developing gametocyte, female gametocyte, male gametocyte), then positive before negative markers, then adjusted P. The decimal values have 16 significant digits, as in the published table.
3. `sequencing_accessions`. The table has one row for each of the 56 runs of BioProject PRJNA1573244 and for the two published runs of BioProject PRJNA1002574 that the paper uses again. The stage describes each run from its library name. The Tables column lists the tables that name the library, its lab name or its run accession. Some links come from the manuscript text, because the table that uses the run does not name it. The column gives the table numbers of the manuscript.

## Notes for readers

- The stage does not calculate the stage markers again. The test, the P-value adjustment and the selection rule of the markers are not recorded in the source.
- Some versions of `software_versions` are best guesses that the authors accepted. No run record exists for them.
