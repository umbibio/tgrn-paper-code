# Data panels of the main figures (first set)

Stage folder: `stages/18c_figure_panels_main/`

This stage draws six data panels of the main figures again from the data. For each panel it writes the image (PDF and PNG) and the plotted values (TSV). The page layout of the figures (panel letters, placement, schematics) is not in this repository.

| Panel | Contents |
|---|---|
| Fig 1G | DE genes of each factor in the pooled bulk test, split by direction (repressed, activated) and by CUT&RUN binding (direct, indirect) |
| Fig 1H | Direction of the direct targets of each factor against their number |
| Fig 2A | Transcriptomic deviation from RH along the cell cycle: one polar plot per factor, with the DE rings and the accumulation ring |
| Fig 2B | Where along the cell cycle the knockdown cells accumulate or are depleted, compared with RH |
| Fig 3C | The 630 networks of the parameter grid in the three objective planes, with the Pareto front |
| Fig 3D | Edges of the consensus network in each time window |

## Run

Run stage 11 first. Fig 3C uses its result.

```bash
uv run python stages/11_pareto_front/run.py
uv run python stages/18c_figure_panels_main/run.py
uv run python stages/18c_figure_panels_main/verify.py
```

- Time: `run.py` about 5 minutes (Fig 2A takes 3 of them), `verify.py` about 1 second. Memory: about 1.4 GB at peak.
- Needs: the core part of the data and the result of stage 11. No R.
- The images need Chrome. The export uses kaleido, which starts a headless Chrome. If kaleido does not find Chrome, run `uv run kaleido_get_chrome` one time.
- To make some panels only, add `--panel NAME` one or more times, for example `--panel fig1g --panel fig1h`. The names are `fig1g`, `fig1h`, `fig2a`, `fig2b`, `fig3c` and `fig3d`. Fig 2A uses the tables of Fig 2B. When you make `fig2a` alone, make `fig2b` before it.
- To write the TSV files only, with no images, add `--no-images`. This does not need Chrome. Then run `verify.py --no-images`. Use this when Chrome cannot start. If Chrome does not start in 60 seconds, `run.py` stops with the message "Chrome did not start". To wait longer, set `TGRN_CHROME_TIMEOUT` to a number of seconds.

## Expected

`verify.py` prints `PASS` on its last line. It compares the plotted values of each panel with the data of the published panel:

- Counts, flags, names and the row order are identical.
- Other numbers agree to a relative difference of 1e-12, with these exceptions. The KD minus RH densities of Fig 2B and of the accumulation ring of Fig 2A agree to an absolute difference of 1e-12 (1/h). The cells of Fig 2A and the RH band agree with the stored arrays to 1e-12 + 1e-12 times the value. The positions of the points and labels of Fig 1H agree to 1e-9 px.
- Fig 3C has 630 networks and 61 front members. The representative setting is a front member with reach 0.708, one-step stability 0.816 and GO recall 0.267.
- Fig 3D has 308,098 edges in 24 windows, as the consensus network.

The script also checks that each PDF and PNG file is there and that each PNG has the size of the panel. It reports which PNG files have the same bytes as the published images. A difference there is not a failure: the pixels depend on the version of Chrome and on the fonts of the computer.

## Outputs

The stage writes to `outputs/18c_figure_panels_main/`. Each TSV file starts with `#` lines that describe its columns. Read it with `pd.read_csv(path, sep="\t", comment="#")`.

| File | Panel | Contents |
|---|---|---|
| `fig1g.pdf`, `fig1g.png` | Fig 1G | The panel |
| `fig1g.tsv` | Fig 1G | One row per factor: CUT&RUN targets, repressed and activated DE genes (direct and indirect), and the percent activated |
| `fig1h.pdf`, `fig1h.png` | Fig 1H | The panel |
| `fig1h.tsv` | Fig 1H | One row per factor: direct targets, percent activated, whether the factor has a point, and the position of the point and its label |
| `fig2a.pdf`, `fig2a.png` | Fig 2A | The panel. The PDF holds the dense layers as embedded images, and the text and lines as vectors |
| `fig2a.tsv` | Fig 2A | One row per factor: cells, deviation summaries and DE totals |
| `fig2a_cells.tsv` | Fig 2A | The cells in each polar plot: time, deviation (X_shift) and point density |
| `fig2a_rings.tsv` | Fig 2A | The DE ring counts of the 24 windows and the 128 sectors of the accumulation ring |
| `fig2a_rh_band.tsv` | Fig 2A | The gray band: the deviation of the RH cells from their own trajectory |
| `fig2b.pdf`, `fig2b.png` | Fig 2B | The panel |
| `fig2b.tsv` | Fig 2B | KD minus RH cell-time density of each factor on a 513-point grid, with the band and the accumulation and depletion flags |
| `fig2b_rows.tsv` | Fig 2B | One row per factor, in the order of the panel: peak, trough and the hours of accumulation and depletion |
| `fig2b_phase_bar.tsv` | Fig 2B | The cell-cycle phase bar under the rows |
| `fig3c.pdf`, `fig3c.png` | Fig 3C | The panel |
| `fig3c.tsv` | Fig 3C | The 630 networks: thresholds, the three objectives, the front flag and the representative setting |
| `fig3d.pdf`, `fig3d.png` | Fig 3D | The panel |
| `fig3d.tsv` | Fig 3D | One row per window: edges, positive and negative edges, factors and genes |

The PNG files have a scale of 3.2 (307 dpi at the print size of the panel).

## Inputs

Paths are in `data/`.

| Path | Contents | Panels |
|---|---|---|
| `de/pooled20/*.de_pooled_bulk.csv.gz` | The pooled bulk DE tables of the 21 knockdowns | Fig 1G, 1H |
| `de/pooled20/*.de_pooled_time.csv.gz` | The pooled time-window DE tables | Fig 2A |
| `cnr/network_CnR_2026-08-11_nodups_q0.075_fe1.0.csv.gz` | CUT&RUN peak-gene table at q = 0.075 | Fig 1G, 1H |
| `common/factors.csv` | Factor names and aliases | Fig 1G, 1H, 2A, 2B |
| `scrna/annotations/`, `scrna/doublets/` | Cell-cycle time of each cell, and the doublet calls | Fig 2A, 2B |
| `scrna/embedding/` | The shared scVI embedding of the 22 samples (10 dimensions). A [fixed input](../../docs/DATA.md#fixed-inputs): the training of the scVI model is not in this repository | Fig 2A |
| `scrna/phase_scores/panelC_nodupsPureCCA_v3.npz` | Stored arrays of Fig 2A. The stage reads the cell-cycle phase scores of RH and of each knockdown from it. The other arrays are only for the check | Fig 2A |
| `consensus/front_rea__cons50/network_wide.csv.gz` and `consensus/meta.json` | The consensus network of the paper and the record of its run | Fig 3D |
| `outputs/11_pareto_front/fig3c_pareto_points.csv` | The 630 networks with the front flag, from stage 11 | Fig 3C |
| `decisions/fig1_rows.tsv` (in this stage folder) | The row order and the family of each factor in Fig 1 | Fig 1G |

Only `verify.py` reads the published panel data in `reference/figures/`, `reference/fig3_scores.csv` and `reference/seminar/grn_s6_summary.json`.

## Method

The DE gene rule is the rule of the paper: `p_adj` < 0.05, absolute `Qbar` above 1 and detection fraction above 0.05 (see the [data guide](../../docs/DATA.md#columns-of-the-pooled-de-tables)).

1. Fig 1G and 1H. For each factor, take the DE genes of the bulk test. A DE gene with `Qbar` > 0 (up in the knockdown) is repressed. A DE gene with `Qbar` < 0 is activated. A DE gene is direct when the factor binds it in CUT&RUN, and indirect otherwise. Fig 1H shows the factors with at least 25 CUT&RUN targets and at least one direct target. Its labels are placed by a search with a fixed random seed.
2. Fig 2B. For each sample, estimate the density of the cell times on the cycle (0 to 6 h) with a periodic kernel (bandwidth 0.5 h). Subtract the density of RH. A time is in accumulation when the difference is above its 85% band, and in depletion when it is below. The rows show the factors with a peak (earliest first), then the factors with no peak.
3. Fig 2A. Fit a smooth periodic trajectory through the RH cells in the shared embedding. For each cell, X_shift is its distance to the trajectory at its own time. Each polar plot shows the cells of one knockdown (angle: time, radius: X_shift, color: point density), the RH band, two rings of DE gene counts per window and the accumulation ring of Fig 2B. The key shows the cell-cycle phase scores of RH.
4. Fig 3C. Draw the 630 networks in the three planes of the objectives. Mark the Pareto front and the representative setting.
5. Fig 3D. Count the edges of the consensus network in each window. Color each bar by the cell-cycle phase of its window.

## Notes for readers

- The images use the font Arial. When Arial is not installed, the panels show another font. The layout code measures text with Arial or with Liberation Sans, which has the same character widths.
- The cell-cycle phase scores of Fig 2A are fixed inputs. To make them again, you need the filtered scRNA-seq objects (scrna part) and the sc-type scoring of the analysis. This stage does not do that.
