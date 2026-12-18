# Data panels of the Supplementary Methods figures (first set)

Stage folder: `stages/18d_figure_panels_methods/`

This stage draws the data panels of three Supplementary Methods figures again from the data. For each panel it writes the image (PDF and PNG) and the plotted values (TSV). The page layout of the figures (panel letters, placement, scale) is not in this repository. The drawn schematics are not in it either.

| Figure | Title | Panels made | Panels not made |
|---|---|---|---|
| `supp_window_de` | Time-course DE windows | A, B, C, D | The pooling schematic under panel B (a drawing) |
| `supp_cutrun_edges` | CUT&RUN edges | A, C, E | B and D (drawings) |
| `supp_sweep_consensus` | Parameter sweep, Pareto front and consensus network | A, B, E, F, G | C and D (the GO recall example, see [Notes for readers](#notes-for-readers)) |

## Run

Run stages 11, 17b and 18a first. This stage reads their results.

```bash
uv run python stages/11_pareto_front/run.py
uv run python stages/17b_tables_cutrun/run.py
uv run python stages/18a_seminar_grn_caches/run.py
uv run python stages/18d_figure_panels_methods/run.py
uv run python stages/18d_figure_panels_methods/verify.py
```

- Time: `run.py` about 20 seconds, `verify.py` about 1 second. Memory: about 0.5 GB at peak.
- Needs: the core part of the data and the results of stages 11, 17b and 18a. No R and no Chrome. The images use matplotlib.
- To make some panels only, add `--panel NAME` one or more times. NAME is a panel, for example `supp_window_de_C`, or a figure, for example `supp_cutrun_edges`. `supp_sweep_consensus_A` makes the two parts of panel A.
- To write the TSV files only, with no images, add `--no-images`. Then run `verify.py --no-images`.

## Expected

`verify.py` prints `PASS` on its last line. It compares the plotted values of each panel with the panel data of the original figure build:

- Counts, flags, names and the row order are identical.
- Other numbers agree to a relative difference of 1e-12. The UMAP coordinates and the cell times of `supp_window_de` B are identical after rounding to 6 significant digits, because the reference file has 6 digits.
- `supp_cutrun_edges` A: the original panel read the CUT&RUN tables of 2026-10-25. This stage reads the tables of stage 17b. FRiP agrees to an absolute difference of 5e-5, because stage 17b gives 4 decimals. `verify.py` lists the known changes of stage 17b and does not fail on them: 12 library names, the kind texts, one library that now belongs to AP2IX-5 (see below), and two rows with a tag-matched IgG1 control that the tables no longer have. Any other difference is a failure.

The script also checks that each PDF and PNG file is there and that each PNG has the size of its panel.

## Outputs

The stage writes to `outputs/18d_figure_panels_methods/`. Each panel has a PDF file, a PNG file and one or more TSV files. Each TSV file starts with `#` lines that describe its columns. Read it with `pd.read_csv(path, sep="\t", comment="#")`.

| Files | Figure | Panel | Contents |
|---|---|---|---|
| `supp_window_de_A.{pdf,png,tsv}` | Time-course DE windows | A | AP2XII-8 and WT cells per 15 min segment of transferred time, and the 24 windows of 60 min in four sets. The 150-210 min window is marked |
| `supp_window_de_A_windows.tsv` | Time-course DE windows | A | The cells of each of the 24 windows |
| `supp_window_de_B.{pdf,png,tsv}` | Time-course DE windows | B | The WT and AP2XII-8 cells in the shared UMAP, with the cells of the 150-210 min window marked |
| `supp_window_de_B_counts.tsv` | Time-course DE windows | B | The cell counts in the titles |
| `supp_window_de_C.{pdf,png,tsv}` | Time-course DE windows | C | Time-course DE genes, down and up in the knockdown, for each of the 21 factors and each window |
| `supp_window_de_D.{pdf,png,tsv}` | Time-course DE windows | D | The DE gate of the edge rule for AP2XII-8 in the 150-210 min window: one row per gene tested |
| `supp_window_de_D_counts.tsv` | Time-course DE windows | D | The gene counts at each step of the gate |
| `supp_cutrun_edges_A.{pdf,png,tsv}` | CUT&RUN edges | A | QC of each CUT&RUN library at q = 0.075: fragments, FRiP, SNR ratio and peaks. The library of the network is marked |
| `supp_cutrun_edges_C.{pdf,png,tsv}` | CUT&RUN edges | C | MYB3: the fold enrichment of the assigned peak of each target gene, its robust z, and the genes that the low-signal trim removes |
| `supp_cutrun_edges_C_summary.tsv` | CUT&RUN edges | C | The statistics of the MYB3 peak file (median, trim line) |
| `supp_cutrun_edges_E.{pdf,png,tsv}` | CUT&RUN edges | E | AP2XII-8 in the 150-210 min window: bound or not against DE or not (2 x 2 table), and the edges |
| `supp_sweep_consensus_A_grid.{pdf,png,tsv}` | Parameter sweep, Pareto front and consensus network | A, top | The levels of the four thresholds of the parameter grid |
| `supp_sweep_consensus_A_size.{pdf,png,tsv}` | Parameter sweep, Pareto front and consensus network | A, bottom | Network size when one threshold moves and the other three stay at the representative setting |
| `supp_sweep_consensus_A_size_all.tsv` | Parameter sweep, Pareto front and consensus network | A, bottom | The edges of all 630 settings, with the horizontal jitter of the points |
| `supp_sweep_consensus_B.{pdf,png,tsv}` | Parameter sweep, Pareto front and consensus network | B | Target genes against edges of the 630 networks |
| `supp_sweep_consensus_E.{pdf,png,tsv}` | Parameter sweep, Pareto front and consensus network | E | The 630 networks in the three pairwise views of the objectives, with the 61 front members |
| `supp_sweep_consensus_F.{pdf,png,tsv}` | Parameter sweep, Pareto front and consensus network | F | Front members at each level of each threshold |
| `supp_sweep_consensus_G_vote.{pdf,png,tsv}` | Parameter sweep, Pareto front and consensus network | G, top | Six AP2XII-8 edges against the 61 front members, and the vote of each edge |
| `supp_sweep_consensus_G_vote_members.tsv`, `supp_sweep_consensus_G_vote_order.tsv` | Parameter sweep, Pareto front and consensus network | G, top | The cells of the six rows, and the order and thresholds of the 61 columns |
| `supp_sweep_consensus_G_support.{pdf,png,tsv}` | Parameter sweep, Pareto front and consensus network | G, bottom | Support of the candidate edges over the 61 front members |
| `supp_sweep_consensus_G_support_curve.tsv` | Parameter sweep, Pareto front and consensus network | G, bottom | Edges and target genes kept against the minimum support |

The PNG files have 600 dpi at the print size of the panel. The two panels of `supp_window_de` A and B have 300 dpi, as in the original build.

## Inputs

Paths are in `data/` or in `outputs/`.

| Path | Contents | Panels |
|---|---|---|
| `scrna/annotations/`, `scrna/doublets/` | Cell-cycle time of each cell, and the doublet calls (WT and AP2XII-8) | `supp_window_de` A, B |
| `scrna/umap/shared_umap_cells.csv.gz` | The shared UMAP of Fig 2 | `supp_window_de` B |
| `outputs/18b_de_perseed_ap2xii8/AP2XII-8.stage5_cells.csv.gz` | The cells of the per-seed DE of stage 18b, for a check of the cells and window labels. When stage 18b has not run, the stage uses the stored copy in `reference/seminar/` | `supp_window_de` A, B |
| `de/pooled20/*.de_pooled_time.csv.gz` | The pooled time-window DE tables of the 21 knockdowns | `supp_window_de` C, `supp_sweep_consensus` G |
| `common/factors.csv` | Factor names and aliases | `supp_window_de` C |
| `outputs/18a_seminar_grn_caches/` | The DE and CUT&RUN gates of AP2XII-8, its edges per window, the parameter grid, the sweep, the MYB3 trim, and the consensus support tables (stage 18a) | `supp_window_de` D, `supp_cutrun_edges` C, E, `supp_sweep_consensus` |
| `cnr/network_CnR_2026-08-11_nodups_q*_fe1.0.csv.gz` | CUT&RUN peak-gene tables | `supp_window_de` D, `supp_cutrun_edges` C, E |
| `common/genes.tsv.gz` | Gene names | `supp_cutrun_edges` C, `supp_sweep_consensus` G |
| `outputs/17b_tables_cutrun/` | The tables `cutrun_samples`, `cutrun_not_selected` and `cutrun_selection_check` (stage 17b) | `supp_cutrun_edges` A |
| `outputs/11_pareto_front/fig3c_pareto_points.csv` | The 630 networks with the front flag (stage 11) | `supp_sweep_consensus` E, F, G |
| `consensus/front_rea__cons50/` | The consensus network of the paper | `supp_sweep_consensus` G |

Only `verify.py` reads the panel data of the original build in `reference/figures/` (one folder per figure item).

## Method

The panels are those of the original figure code. Most panels are a region of a larger figure of that code. The stage draws the full figure with the original code and size, and then writes the region of the panel.

1. `supp_window_de` A and B. Keep the singlet cells with a time error below 0.25 h (2,891 AP2XII-8 and 6,924 WT cells). Count the cells per 15 min segment. Make 24 windows of 60 min, as four sets of six windows that start 15 min apart. Show the cells of the 150-210 min window in the shared UMAP.
2. `supp_window_de` C. For each factor and window, count the time-course DE genes: `p_adj` < 0.05, absolute `Qbar` above 1 and detection fraction above 0.05 (see the [data guide](../../docs/DATA.md#columns-of-the-pooled-de-tables)).
3. `supp_window_de` D. The DE gate of the edge rule at the representative setting (q = 0.075, L = 0.25, P = 0.05, c = 95): `p_adj` at most 0.05, absolute `Qbar` at least L, detection fraction at least P and absolute t at least 2.
4. `supp_cutrun_edges` A. For each factor, the library of the network and the other libraries, with their QC values at q = 0.075 against IgG.
5. `supp_cutrun_edges` C. For each peak file, the robust z of the fold enrichment x: z = (x - median) / (1.4826 MAD). The low-signal trim c = 95 removes the target genes with z at or below -1.645.
6. `supp_cutrun_edges` E. In the 150-210 min window, a gene is an AP2XII-8 edge when it passes the DE gate and the CUT&RUN gate (bound after the trim).
7. `supp_sweep_consensus`. The 630 networks of the parameter grid (5 x 7 x 9 x 2 levels of q, L, P and c), the Pareto front of reach, one-step stability and GO recall (61 networks), and the consensus vote: an edge is kept when at least 31 of the 61 front members have it.

## Notes for readers

- The images use the font Arial. When Arial is not installed, the panels use Liberation Sans or DejaVu Sans. `run.py` prints the font that it uses.
- `supp_cutrun_edges` A has two library points fewer than the panel of the draft of 2026-10-25. The tables of stage 17b do not list the two libraries with a tag-matched IgG1 control. Also, the library `AP2XI-5_CnR_rep2` is a library of AP2IX-5 (see [stage 17b](../17b_tables_cutrun/README.md)). The panel shows it in the AP2IX-5 column, and not in the AP2XI-5 column.
- `supp_sweep_consensus` C and D (the GO recall example) are not made. They need GO recall data of the sweep that no stage makes yet.
- Some text in the panels comes unchanged from the original figure code. In `supp_window_de` C, the note "Rows in the Fig. 1B order" comes from the original code. The rows are in the order of the sample names (the names of the DE files), and not in the row order of Fig 1G. In `supp_cutrun_edges` C, the note "per gene in peak_gene_signal.csv" refers to the file of the original build. In this stage, the same values are in `supp_cutrun_edges_C.tsv`.
