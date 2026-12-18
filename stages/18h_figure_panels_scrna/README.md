# Data panels of the single-cell supplementary figures

Stage folder: `stages/18h_figure_panels_scrna/`

This stage draws the data panels of four supplementary figures again from the data. For each panel it writes the image (PDF and PNG) and the plotted values (TSV). The page layout of the figures (panel letters, placement, scale) is not in this repository.

| Figure | Title | Panels made | Panels not made |
|---|---|---|---|
| `supp_scrna_qc` | Single-cell RNA-seq processing | A, B, C, D | None |
| `supp_clock` | Cell-cycle clock | A, B, C, D, E, F | None |
| `supp_density` | Cell-cycle density and deviation from WT | A, B, C | None |
| `supp_profiles` | scATAC processing, expression and accessibility profiles | A, B, C, D | None |

## Run

Run stage 17c first. This stage reads its tables.

```bash
uv run python stages/17c_tables_scrna/run.py
uv run python stages/18h_figure_panels_scrna/run.py
uv run python stages/18h_figure_panels_scrna/verify.py
```

- Time: `run.py` about 35 seconds, `verify.py` about 3 seconds. Memory: about 0.9 GB at peak.
- Needs: the core part of the data and the tables of stage 17c. No other stage. No R. The scrna part (`scrna/tgrn_scrna.h5ad`, the counts of the filtered objects) is not necessary. When it is in `data/`, `verify.py` also compares the UMI counts of `supp_profiles` B and D with the counts of the WT library.
- `supp_density` A is a plotly figure. Its images need Chrome (see the [README of the repository](../../README.md)). The other panels use matplotlib only.
- To make some panels only, add `--panel NAME` one or more times. NAME is a panel, for example `supp_clock_F`, or a figure, for example `supp_density`. `supp_scrna_qc_C` makes the two parts of panel C.
- To write the TSV (and JSON) files only, with no images, add `--no-images`. Then run `verify.py --no-images`. Use this when Chrome cannot start. If Chrome does not start in 60 seconds, `run.py` stops with the message "Chrome did not start". To wait longer, set `TGRN_CHROME_TIMEOUT` to a number of seconds.

## Expected

`verify.py` prints `PASS` on its last line. It compares the plotted values of each panel with the panel data of the original figure build:

- Counts, flags, names and the row order are identical.
- Other numbers agree to a relative difference of 1e-12. Where the original table has rounded values (6 significant digits, or a fixed number of decimals), the stage values are identical after the same rounding.
- Each TSV file reads whole with `comment="#"`.
- Each PDF and PNG file is there, and each PNG has the size of its panel.

## Outputs

The stage writes to `outputs/18h_figure_panels_scrna/`. Each panel has a PDF file, a PNG file and one or more TSV files. `supp_density_A` also has a JSON file: the full plotly figure. Open it with `plotly.io.read_json(path)`. Each TSV file starts with `#` lines that describe its columns. Read it with `pd.read_csv(path, sep="\t", comment="#")`. In the TSV files with colors, the text fields are in quotes, because the colors start with `#`.

| Files | Panel | Contents |
|---|---|---|
| `supp_scrna_qc_A.*` | `supp_scrna_qc` A | The filter steps, and the barcodes that remain after each step in WT, AP2IX-5 and AP2X-7 |
| `supp_scrna_qc_B.*` | `supp_scrna_qc` B | The 20,272 WT barcodes that pass the read gate, in two planes of the BAM QC features (soft-clipped fraction, base quality), colored by the quality score q |
| `supp_scrna_qc_C_plane.*`, `_components.tsv`, `_summary.tsv` | `supp_scrna_qc` C | q against the UMI count of the gated barcodes of the three libraries, colored by outcome, with the two mixture components and the cuts |
| `supp_scrna_qc_C_key.*` | `supp_scrna_qc` C, key | The key of the colors and lines of panel C. On the page, it is under panels B and C |
| `supp_scrna_qc_D.*`, `_summary.tsv` | `supp_scrna_qc` D | Scrublet and scDblFinder scores of the cells with q > 0.9, by call, with the thresholds |
| `supp_clock_A.*`, `_curve.tsv`, `_hours.tsv` | `supp_clock` A | The 6,985 WT cells on PC1 to PC3, colored by assigned time, with the clock curve and the whole hours |
| `supp_clock_B.*` | `supp_clock` B | The normalized signal-to-noise ratio of PC1 to PC20 (PC1 to PC4 are kept) |
| `supp_clock_C.*`, `_composition.tsv`, `_curve.tsv`, `_hours.tsv`, `_phase_summary.tsv` | `supp_clock` C | The WT cells on PC1 and PC2, colored by phase label, and the phase composition per 0.25 h |
| `supp_clock_D_profiles.*`, `_fits.tsv`, `_stats.tsv` | `supp_clock` D, top | Cosinor fits of five example genes along pseudotime |
| `supp_clock_D_heatmap.*` | `supp_clock` D, bottom | z-scored expression of the 5,377 periodic genes along assigned time |
| `supp_clock_E.*`, `_neighbors.tsv`, `_numbers.tsv` | `supp_clock` E | The transfer of time to the knockdown cells: one AP2XII-8 cell and its 20 WT neighbors in the joint UMAP |
| `supp_clock_F.{pdf,png}`, `_self_mapping.tsv`, `_self_mapping_bins.tsv`, `_libraries.tsv` | `supp_clock` F | The WT self-mapping, and the singlets kept in each library (time error below 0.25 h) |
| `supp_density_A.*`, `_difference.tsv`, `_intervals.tsv`, `_peaks.tsv`, `_phases.tsv` | `supp_density` A | The cell-cycle density of HDAC3 and AAF1 against WT (85% band at a nominal n of 2,000), with the accumulation and depletion intervals |
| `supp_density_B.*`, `_regions.tsv`, `_phases.tsv`, `_summary.tsv` | `supp_density` B | The knockdown minus WT density of the 21 factors when both are cut at q above 0.90, 0.925, 0.95 and 0.975 |
| `supp_density_C.*`, `_summary.tsv` | `supp_density` C | The deviation from WT at equal time (delta_i) in the shared embedding: WT and HDAC3 cells, with the medians |
| `supp_profiles_A.{pdf,png}`, `_numbers.tsv`, `_time_error.tsv`, `_time.tsv` | `supp_profiles` A | The transfer of phase and time from WT scRNA-seq through the WT multiome to the scATAC-seq cells: the counts, the time errors, and the time of the kept scATAC cells |
| `supp_profiles_B.{pdf,png}`, `_expression_*.tsv`, `_accessibility_*.tsv`, `_numbers.tsv` | `supp_profiles` B | AP2XII-9 from the cells to its expression and promoter accessibility profiles: normalized, imputed, window means with the spline, scaled |
| `supp_profiles_C.{pdf,png}`, `_expression.tsv`, `_accessibility.tsv`, `_numbers.tsv` | `supp_profiles` C | The scaled expression profiles (6,469 genes) and accessibility profiles (8,154 promoter windows), ordered by peak time. The TSV files give the rows and their order. The values are the rows of `data/profiles/*_scaled_v2.csv.gz` |
| `supp_profiles_D.*`, `_fit.tsv`, `_window_means.tsv`, `_factors.tsv`, `_total_fit.tsv`, `_total_window_means.tsv` | `supp_profiles` D | UMIs per cell of the 21 factors along the cell cycle (fit, 95% bootstrap band, detection), and the total UMIs per cell |

The PNG files have 600 dpi at the print size of the panel. The panels of the items `cc-clock-overview` and `cc-clock-periodic-genes` (`supp_clock` A, B, D top and E) have 300 dpi, as in the original build. `supp_density_A.png` has a scale of 3.2 (307 dpi).

## Inputs

Paths are in `data/` or in `outputs/`.

| Path | Contents | Panels |
|---|---|---|
| `outputs/17c_tables_scrna/` | The QC summary and the filter parameters of each library (stage 17c) | `supp_scrna_qc` A, `supp_clock` F |
| `scrna/cellranger/*.bam_qc_per_cell.csv.gz` | BAM QC features of each barcode | `supp_scrna_qc` B, C |
| `supp_figures/supp_scrna_qc/` | The barcodes that pass the read gate in three libraries, with their UMI count, q and mixture label, and the mixture components | `supp_scrna_qc` B, C |
| `scrna/h5ad_extract/filtered10_obs.tsv.gz` | q and the counts of each filtered cell | `supp_scrna_qc` B, C, `supp_density` A, B |
| `scrna/doublets/`, `scrna/annotations/` | Doublet calls, and phase and time of each cell (22 libraries) | `supp_scrna_qc` D, `supp_clock`, `supp_density`, `supp_profiles` B, D |
| `scrna/embedding/` | The shared embedding (scVI) | `supp_density` C |
| `supp_figures/supp_clock/` | The clock rerun (cells on the PCs, the curve, the SNR), the joint UMAP of the transfer, the cosinor results of five genes, the heat map of the periodic genes and the stored WT reference table | `supp_clock` |
| `supp_figures/supp_profiles/` | Extracts of the label tables of the transfer to scATAC-seq, the tables of the worked example of AP2XII-9, and the UMI profiles of the 21 factors | `supp_profiles` A, B, D |
| `profiles/rnaexpr_scaled_v2.csv.gz`, `profiles/chraccs_scaled_v2.csv.gz` | The scaled expression and accessibility profiles | `supp_profiles` B, C |
| `common/factors.csv`, `common/genes.tsv.gz` | Factor names, aliases, gene names | `supp_clock` F, `supp_profiles` D |

Only `verify.py` reads the panel data of the original build in `reference/figures/` (one folder per figure item). `data/supp_figures/*/manifest.json` gives the source, the size and the sha256 of each extract.

## Method

The panels are those of the original figure code. Many panels are a region of a larger figure of that code. The stage draws the full figure with the original code and size, and then writes the region of the panel.

1. `supp_scrna_qc`. The barcodes that pass the read gate (enough reads, a low mismatch rate) go into a 3-D density of three BAM QC features. The quality score q is the scaled log density. A mixture of two components on q and the UMI count separates cells from background. The cells with q above 0.9 go on to the doublet calls of Scrublet and scDblFinder.
2. `supp_clock`. The WT clock is a closed curve in the space of the first principal components. Each WT cell gets a position on the curve (pseudotime). The density of the cells along the curve maps pseudotime to hours. The knockdown cells get their time from their WT neighbors in a joint embedding. Periodic genes have a cosinor fit with an FDR of at most 0.05.
3. `supp_density`. The density of the cells along the 6 h cycle is a von Mises kernel density (bandwidth 0.5 h). An interval is an accumulation or a depletion when the knockdown minus WT density is outside the summed 85% bands. delta_i is the distance of a cell from the WT trajectory at the time of the cell, in the shared embedding.
4. `supp_profiles`. The expression profile of a gene is the spline of the window means of the imputed expression along the cycle, then scaled (see `supp_profiles_B_numbers.tsv`). The accessibility profile uses the scATAC-seq cells, with the time that the transfer gives them.

## Notes for readers

- The files in `data/supp_figures/` are [fixed inputs](../../docs/DATA.md#fixed-inputs). This repository does not run the steps that made them: the clock rerun (sclab), the mixture fit of the QC filter (scikit-learn), the label transfer to scATAC-seq and the worked example of `supp_profiles` B (imputation in R and the scATAC-seq object).
- The images use the font Arial. When Arial is not installed, the panels use Liberation Sans or DejaVu Sans. `run.py` prints the font that it uses.
- Some values are drawn as the original code read them from its tables: 6 significant digits for the per-cell values, and q with 10 digits. The TSV files give the full values. The doublet histogram counts the scores after rounding to 6 digits, as the original did. Without that rounding, some Scrublet scores (such as 0.29999...) fall in the bin below.
- The UMI count of a cell in the filtered objects can be lower than the count in `supp_scrna_qc` C, because a later step removes genes.
- `supp_density` C uses the cells of the shared embedding (WT 6,910, HDAC3 7,287). `supp_density` A and B use all singlets with a time error below 0.25 h (WT 6,924, HDAC3 8,261).
- `supp_profiles` A starts from the earlier WT clock (RH_221220, 16,810 cells), which was the start of the transfer to scATAC-seq.
- `supp_profiles` B shows the expression profile of the final 6,985-cell build. `supp_profiles` C shows `rnaexpr_scaled_v2`, for the 6,469 genes that are also in that build.
