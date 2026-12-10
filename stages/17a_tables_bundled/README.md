# Stage 17a: supplementary tables from the bundled files

This stage makes five supplementary tables. It starts from processed files in the input bundle and from the run records of stage 05.

| Key | Sheets | Contents |
|---|---|---|
| `de_windows` | `Info`, `Data` (24 rows) | The 24 time windows of the DE contrasts |
| `pooled_de_files` | `Info`, `Data` (21 rows) | The pooled DE tables of the 21 factors, with the SRA accessions of the knockdown libraries |
| `de_summary` | `Info`, `Data` (21 rows) | DE counts of each factor, in bulk and along the cycle, split into direct and indirect targets |
| `consensus_edges` | `Info`, `Edges` (308,098 rows), `Summary` (22 rows) | The edges of the consensus network, and a summary for each factor |
| `binding_response` | `Info`, `Data` (5,292 rows) | Overlap of the CUT&RUN targets of each factor with the DEGs of each knockdown, by phase |

## Inputs

| Path | Contents | Used for |
|---|---|---|
| `data/de/pooled20/<stem>.de_pooled_{time,bulk}.csv.gz` | The 42 delivered pooled DE tables | `de_windows`, `de_summary`, `binding_response` |
| `outputs/05_pooled_de/<stem>.run.json` | Run records of stage 05: cells, seeds, partitions, rows | `pooled_de_files`, `de_summary` |
| `data/sra/sra_accessions_PRJNA1573244.tsv` | SRA accessions of BioProject PRJNA1573244 | `pooled_de_files` |
| `data/cnr/network_CnR_2026-08-11_nodups_q0.075_fe1.0.csv.gz` | CUT&RUN promoter targets of each factor, q 0.075 | `de_summary`, `binding_response` |
| `data/cnr/TSS_1000bpUp_1000bpDown.bed` | Promoter windows (TSS -1 kb to +1 kb) of the 8,178 chromosomal genes | `binding_response` |
| `data/consensus/front_rea__cons50/network_wide.csv.gz` | Consensus network of the REA front at a support of 31 of 61 | `consensus_edges` |
| `data/consensus/front_rea__cons50/consensus/support.csv.gz` | Support of each edge (front members that contain it) | `consensus_edges` |
| `text/<key>.info.json` (in this folder) | The text of the `Info` sheet of each table | All |

`<stem>` is `<library>.filtered10.annotations.nodupsPureCCA`. Run stage 05 before this stage.

The text of the `Info` sheets was edited by hand. It exists only in the published workbooks. `extract_info.py` copied it to `text/`, and `run.py` writes it back without changes. `run.py` stops if the sheets, row numbers or column names in this text do not agree with the data.

Only `verify.py` reads the references: the published workbooks `data/reference/<key>.xlsx`. For `pooled_de_files`, the reference is the revision of 2026-12-05 with the SRA columns.

## Method

The DE gene (DEG) rule of the paper is in `src/tgrn_paper/de_criteria.py`: p_adj < 0.05, |Qbar| > 1 and detection fraction > 0.05. The detection fraction is the larger of the KD and WT fractions of cells that express the gene. Up means Qbar > 0. A window is in the WT phase that contains its center: G1a 0 to 1.6 h, G1b 1.6 to 3.7 h, S 3.7 to 4.9 h, M/C 4.9 to 6 h.

**`de_windows`.** Read the window label of each contrast, for example `interval_3:150m_to_210m`. The center is the start plus 30 min. The stage checks that the 24 windows are the same in the 21 time tables.

**`pooled_de_files`.** Read the seeds, the number of partitions, the cells and the rows of the two tables from the run record of each factor. The stage checks that each contrast kept only the genes tested under all 20 seeds (the intersection variant). The SRA library_ID of a factor is `<factor>_2hIAA_scRNA`. AP2XII-8 is not in BioProject PRJNA1573244. Its raw data are run SRR25532658 of BioProject PRJNA1002574, with no library_ID and no BioSample in the table.

**`de_summary`.** For each factor, count the bulk DEGs, the DEGs and genes tested in each window, and the union of the window DEGs. B/T is the column `V_between_frac`. Its median is given to four decimals in bulk and to three decimals per window. A bulk DEG is direct when the factor binds its promoter, else indirect. The two percentages are given to one decimal.

**`consensus_edges`.** Each value in the consensus network is an edge. The support of the edge comes from the support table. The weight is given to five decimals, and its sign gives the effect. The edges are sorted by window, factor and gene. The summary has one row for each factor, sorted by the number of edges, and a last row for all factors. The median absolute weight is calculated from the weights at five decimals.

**`binding_response`.** The universe is the 8,178 genes with a promoter window. The stage keeps only the genes of the universe in each set. For each knockdown and phase, a gene is a DEG when it is a DEG in one or more windows of the phase. Its direction is the sign of Qbar in its DEG window with the largest |Qbar|. The set `any` is the union of `down` and `up`. For each pair of factors, phase and direction, the stage calculates the overlap, the Jaccard index, the overlap coefficient, the expected overlap, the log2 enrichment and the one-sided hypergeometric P. Adj. P is min(1, 168 x P) for the 168 same-factor `down` and `up` rows. Significant is yes when Adj. P < 0.05.

The original run of `binding_response` wrote these values to a CSV file with six significant digits, then read them back and rounded them. The stage does the same two steps, so it gets the same values in all cells. See the function `_sig6` in `run.py`.

## Outputs

The stage writes to `outputs/17a_tables_bundled/`.

| File | Contents |
|---|---|
| `<key>.xlsx` | The workbook of each table, with the sheet `Info` first |
| `<key>.tsv` | The `Data` sheet as TSV. The text of the `Info` sheet is in the comment lines that start with `#` |
| `consensus_edges_edges.tsv`, `consensus_edges_summary.tsv` | The two data sheets of `consensus_edges` as TSV |

## Run

```bash
uv run python stages/17a_tables_bundled/run.py
uv run python stages/17a_tables_bundled/verify.py
```

To make or verify only some tables, add `--key KEY` one or more times, for example `--key de_windows`.

`run.py` takes about 30 seconds and uses about 360 MB of memory. `verify.py` takes about 45 seconds and uses about 200 MB.

## Verification

`verify.py` compares each workbook with its reference. The sheets must be the same, in the same order. In each sheet, the `Info` sheet included, each cell must be the same. Numbers must agree to a relative difference of 1e-12. Strings must be identical. The script also compares each TSV, cell by cell, with its sheet of the reference workbook. It reports the workbooks that are identical byte for byte.

At present, all five workbooks are identical byte for byte to the published workbooks. The seven TSV files are identical to the TSV files of the published table set.

## Differences from the original procedure

- The original run of `binding_response` removed the genes on the unplaced KE scaffolds. It found these genes in the deepTools matrices of the CUT&RUN samples. The stage keeps the genes of the promoter window file instead. The original run checked that each gene of a set is either on a KE scaffold or in this file. Thus, the two methods give the same sets, and the matrices are not in the bundle.
- The original run of `binding_response` also checked the CUT&RUN target table against the promoter intersection table of each sample. The stage does not repeat this check.
- The cell counts come from the run records of stage 05, not from the `pooled.meta.json` files of the original run. The values are the same.

## Code origin

The code comes from the figure code of the paper (tgrn-figures), which has no version control:

- Windows, phases and the counts of `de_summary`: `supp/scripts/de_timecourse_core.py` and `supp/scripts/build_de_timecourse_calls_all.py`.
- Direct and indirect targets of `de_summary`: `fig1/scripts/fig1_data.py`.
- `binding_response`: `fig3/scripts/build_cnr_de_overlap.py` (the function `compute`, with the default options).

No script was kept for the assembly of the workbooks. The assembly here reproduces the published workbooks.
