# Supplementary tables on DE windows, pooled DE files, DE summary, consensus network and CUT&RUN binding

Stage folder: `stages/17a_tables_bundled/`

This stage makes five supplementary tables from the processed files in the data.

| Key | Title | Contents | Sheets |
|---|---|---|---|
| `de_windows` | Differential expression time windows | Time windows of the differential-expression contrasts | `Info`, `Data` (24 rows) |
| `pooled_de_files` | Pooled differential expression tables | Pooled differential-expression results of the 21 factors | `Info`, `Data` (21 rows) |
| `de_summary` | Differential expression summary | Differential-expression summary per factor | `Info`, `Data` (21 rows) |
| `consensus_edges` | Consensus network edges | Consensus network, with a per-factor summary | `Info`, `Edges` (308,098 rows), `Summary` (22 rows) |
| `binding_response` | Binding and knockdown response overlap | Overlap between each factor's promoter-bound genes and the genes that decreased or increased in its knockdown, by cell-cycle phase | `Info`, `Data` (5,292 rows) |

## Run

```bash
uv run python stages/17a_tables_bundled/run.py
uv run python stages/17a_tables_bundled/verify.py
```

- Time: `run.py` about 30 seconds, `verify.py` about 45 seconds. Memory: about 360 MB and 200 MB.
- Needs: the core part of the data. No other stage. No R. You do not need to run stage 05 first.
- Stage 17f reads the TSV files of this stage.
- To make or check some tables only, add `--key KEY` one or more times, for example `--key de_windows`.

## Expected

`verify.py` prints `PASS`. Each of the five workbooks matches the published workbook:

- The same sheets, in the same order.
- The same value in every cell of every sheet, the `Info` sheet included.
- Numbers within a relative difference of 1e-12. Identical text.

The script also compares each TSV file with its sheet of the published workbook.

If you ran stage 05, `verify.py` also checks that its run records agree with the records in the data.

## Outputs

The stage writes to `outputs/17a_tables_bundled/`.

| File | Paper item | Contents |
|---|---|---|
| `<key>.xlsx` | Table `<key>` | The workbook, with the sheet `Info` first |
| `de_windows.tsv`, `pooled_de_files.tsv`, `de_summary.tsv`, `binding_response.tsv` | The tables with the same key | The `Data` sheet as TSV. The text of the `Info` sheet is in `#` lines |
| `consensus_edges_edges.tsv`, `consensus_edges_summary.tsv` | Table `consensus_edges` | The sheets `Edges` and `Summary` as TSV |

## Inputs

Paths are in `data/`.

| Path | Contents | Used for |
|---|---|---|
| `de/pooled20/<sample>.filtered10.annotations.nodupsPureCCA.de_pooled_{time,bulk}.csv.gz` | The 42 pooled DE tables | `de_windows`, `de_summary`, `binding_response` |
| `de/pooled20_runs/<sample>.filtered10.annotations.nodupsPureCCA.run.json` | The run record of each factor: cells, seeds, partitions and row counts | `pooled_de_files`, `de_summary` |
| `sra/sra_accessions_PRJNA1573244.tsv` | SRA accessions of the knockdown libraries | `pooled_de_files` |
| `cnr/network_CnR_2026-08-11_nodups_q0.075_fe1.0.csv.gz` | CUT&RUN targets of each factor (promoter peaks at q = 0.075) | `de_summary`, `binding_response` |
| `cnr/TSS_1000bpUp_1000bpDown.bed` | Promoter windows (TSS -1 kb to +1 kb) of the 8,178 chromosomal genes | `binding_response` |
| `consensus/front_rea__cons50/network_wide.csv.gz` | The consensus network of the paper (an edge needs 31 of the 61 front networks) | `consensus_edges` |
| `consensus/front_rea__cons50/consensus/support.csv.gz` | The number of front networks that carry each edge | `consensus_edges` |

Only `verify.py` reads the published workbooks `reference/<key>.xlsx`.

## Method

The DE gene rule of the paper applies throughout: `p_adj` < 0.05, absolute `Qbar` above 1, and a detection fraction above 0.05. The detection fraction is the larger of the KD and WT fractions of cells that express the gene. A gene is up when `Qbar` > 0. A window belongs to the WT phase that holds its center. The phases are G1a (0 to 1.6 h), G1b (1.6 to 3.7 h), S (3.7 to 4.9 h) and M/C (4.9 to 6 h). See the Methods, "Differential expression within time windows" and "Differentially expressed genes". The [data guide](../../docs/DATA.md#columns-of-the-pooled-de-tables) explains the columns.

1. `de_windows`. Read the window label of each contrast, for example `interval_3:150m_to_210m`. The center is the start plus 30 min, modulo 360 min. The stage checks that the 24 windows are the same in the 21 time tables.
2. `pooled_de_files`. Read the seeds, the number of partitions, the cells and the rows of the two tables of each factor from its run record. The stage checks that each contrast kept only the genes tested under all 20 seeds. The SRA library ID of a factor is `<factor>_2hIAA_scRNA`.
3. `de_summary`. For each factor, count the bulk DE genes, the DE genes and the tested genes in each window, and the union of the window DE genes. B/T is the column `V_between_frac`: B is the variance between the 20 seeds (`V_between`) and T the total variance (`V_total`). Its median is given to four decimals in bulk and to three decimals per window. A bulk DE gene is direct when the factor binds its promoter, and indirect if not. The two percentages have one decimal.
4. `consensus_edges`. Each value in the consensus network is an edge. Its support is the number of front networks that carry it. The weight has five decimals, and its sign gives the effect. The edges are sorted by window, factor and gene. The summary has one row for each factor, sorted by the number of edges, and a last row for all factors. The median absolute weight uses the weights at five decimals.
5. `binding_response`. The universe is the 8,178 genes with a promoter window. Keep only the genes of the universe in each set. For each knockdown and phase, a gene is a DE gene when it is a DE gene in one or more windows of the phase. Its direction is the sign of `Qbar` in its DE window with the largest absolute `Qbar`. The set `any` is the union of `down` and `up`. For each pair of factors, phase and direction, calculate the overlap, the Jaccard index, the overlap coefficient, the expected overlap, the log2 enrichment and the one-sided hypergeometric P. Adj. P is min(1, 168 x P) for the 168 same-factor `down` and `up` rows. Significant is yes when Adj. P < 0.05.

## Notes for readers

- AP2XII-8 is not in BioProject PRJNA1573244. Its raw data are run SRR25532658 of BioProject PRJNA1002574. In `pooled_de_files`, this factor has no SRA library ID and no BioSample.
- The P values of the pooled DE tables rank genes. They are not calibrated P values. See the [data guide](../../docs/DATA.md#columns-of-the-pooled-de-tables).
