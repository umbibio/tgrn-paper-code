# Cell-cycle profile panels of Fig 1

Stage folder: `stages/18g_figure_panels_profiles/`

This stage draws the cell-cycle panels of Fig 1 again from the data: the phase scores of the wild type (Fig 1A), the mRNA profiles of the 21 factors (Fig 1B) and the UMAP elements of the workflow drawing (Fig 1F). For each panel it writes the image (PDF and PNG), the full plotly figure (JSON) and the plotted values (TSV). The page layout of the figure (panel letters, placement, captions, the drawings of Fig 1A and 1F) is not in this repository.

| Panel | Figure title | Contents |
|---|---|---|
| Fig 1A | Experimental strategy and characterization of 21 T. gondii regulators | The cell-cycle phase scores of the wild-type (RH) cells along the 0 to 6 h clock. One ring per phase, G1a inside to C outside. The shade of a ring is the score on one shared scale. A dark tick marks the peak of each phase |
| Fig 1B | Experimental strategy and characterization of 21 T. gondii regulators | The mRNA profiles of the 21 knockdown factors in the wild type along the cell cycle, scaled per gene from 0 to 1. The bar at the top marks the cell-cycle phases |
| Fig 1F (UMAP elements) | Experimental strategy and characterization of 21 T. gondii regulators | The cells of the wild type (−IAA) and of the AP2XII-8 knockdown (+IAA) in a UMAP, colored by phase. Two embeddings: the UMAP stored in the filtered object, and a UMAP of the stored PCA of each library. Fig 1F is a drawing of the workflow. These elements are its UMAP plots |

The panel letters follow the manuscript version 8. The other panels of Fig 1 are in other stages or not in this repository:

- Fig 1G and 1H: stage [18c](../18c_figure_panels_main/README.md).
- Fig 1C (plaques and fitness), 1D (protein expression) and 1E (knockdown phenotypes): microscopy and plaque data of the experimental team. They are not in this repository.

## Run

```bash
uv run python stages/18g_figure_panels_profiles/run.py
uv run python stages/18g_figure_panels_profiles/verify.py
```

- Time: `run.py` about 30 seconds, `verify.py` about 4 seconds. Memory: about 0.7 GB at peak, plus Chrome for the images.
- Needs: the core part of the data. No other stage. No R.
- The images need Chrome. The export uses kaleido, which starts a headless Chrome. If kaleido does not find Chrome, run `uv run kaleido_get_chrome` one time.
- To make one panel only, add `--panel NAME`. The names are `fig1a`, `fig1b` and `fig1f` (the four UMAP elements).
- To write the JSON and TSV files only, with no images, add `--no-images`. Then run `verify.py --no-images`. Use this when Chrome cannot start. If Chrome does not start in 60 seconds, `run.py` stops with the message "Chrome did not start". To wait longer, set `TGRN_CHROME_TIMEOUT` to a number of seconds.

## Expected

`verify.py` prints `PASS` on its last line. It compares each panel with the panel data of the original figure build (`data/reference/figures/fig1/`):

- The figure JSON, value by value: the traces, the shapes, the text, the layout and the embedded raster images (the rings of Fig 1A and the points of Fig 1F). Numbers agree to a relative difference of 1e-12. Text and images must be identical. In this release all numbers are identical.
- `fig1a.tsv` and `fig1a_phases.tsv` against the phase-score tables of the original build. The script draws the rings again from the `alpha` column and compares the image with the image of the original figure, byte for byte. The peak ticks and the phase names must be at the hours and positions of `fig1a_phases.tsv`.
- `fig1b.tsv` against the heat map of the original figure: the values, the row order and the time axis. `fig1b_phase_bar.tsv` against the phase bar of the original build.
- `fig1f_umap_cells.tsv`: the script draws the points of each element again from the table and compares the image with the image of the original element, byte for byte.
- The fixed numbers of the data: 361 clock points, 6,910 RH cells for the phase scores, 21 factors x 257 time points, and 6,985 RH cells and 3,049 AP2XII-8 cells with a phase call.

The script also checks that each PDF and PNG file is there and that each PNG has the size of its panel. It reports which PNG files have the same bytes as the original images. In this release, with Chrome and kaleido 1.4, all six PNG files have the same bytes. A difference there is not a failure: the pixels depend on the version of Chrome and on the fonts of the computer.

## Outputs

The stage writes to `outputs/18g_figure_panels_profiles/`. Each TSV file starts with `#` lines that describe its columns. Read it with `pd.read_csv(path, sep="\t", comment="#")`. In `fig1a_phases.tsv` and `fig1b_phase_bar.tsv` the text fields are in quotes, because the colors start with `#`. Open a JSON file with `plotly.io.read_json(path)`.

| Files | Panel | Contents |
|---|---|---|
| `fig1a.{json,pdf,png}` | Fig 1A | The panel |
| `fig1a.tsv` | Fig 1A | One row per phase and clock point (0 to 6 h in steps of 1 min): the phase score, clipped at 0, and the shade of the ring (score divided by the shared maximum) |
| `fig1a_phases.tsv` | Fig 1A | One row per phase: the ring radii, the peak hour, the colors, the highest score, the shared maximum, the number of RH cells and the position of the phase name |
| `fig1b.{json,pdf,png}` | Fig 1B | The panel |
| `fig1b.tsv` | Fig 1B | One row per factor and time point (257 points from 0 to 6 h): the row, the name, the family, the gene, the value of the profile file and the plotted value (scaled per gene from 0 to 1) |
| `fig1b_phase_bar.tsv` | Fig 1B | The phase bar: the start and end hour and the color of each phase |
| `fig1f_umap_<s>_<e>.{json,pdf,png}` | Fig 1F | One UMAP element. `<s>` is `wt` (RH, −IAA) or `kd` (AP2XII-8 knockdown, +IAA). `<e>` is `stored` or `own` |
| `fig1f_umap_cells.tsv` | Fig 1F | One row per element and cell, in the order of the drawing: the barcode, the phase, the coordinates after the rotation, and the position in the element |
| `fig1f_umap_elements.tsv` | Fig 1F | One row per element: the sample, the embedding, the number of cells, the scale, the point size and the opacity |

The PNG files of Fig 1A and 1B have a scale of 3.2 (307 dpi at the print size of the panel). The PNG files of Fig 1F have 600 dpi.

## Inputs

Paths are in `data/`.

| Path | Contents | Panels |
|---|---|---|
| `scrna/phase_scores/panelC_nodupsPureCCA_v3.npz` | The stored phase scores of the RH cells: the sc-type score of each phase, fitted along the time with a periodic spline (a fixed input, also read by stage 18c) | Fig 1A |
| `profiles/rnaexpr_scaled_v2_factors.csv.gz` | The expression profiles of the factor genes in the wild type: one row per gene, 257 time points from 0 to 6 h. An extract of the profile table of the paper | Fig 1B |
| `common/factors.csv` | The gene of each factor | Fig 1B |
| `scrna/umap/fig1f/fig1F_own_wt.csv.gz`, `fig1F_own_kd.csv.gz` | One row per cell of RH and of the AP2XII-8 knockdown with a phase call: the phase, the time, the stored UMAP and UMAPs of the stored PCA (a fixed input) | Fig 1F |

Only `verify.py` reads the panel data of the original build in `reference/figures/fig1/`.

## Method

Fig 1A:

1. Read the stored phase scores: five curves (G1a, G1b, S, M and C) on 361 points from 0 to 6 h.
2. Clip each score at 0. Divide all scores by the highest score of all five phases. This gives the shade of each ring, from white (0) to the phase color (1).
3. The tick of a phase is at the point of its highest shade.

Fig 1B:

1. Take the profile of the gene of each of the 21 factors.
2. Scale each profile from 0 (its minimum, red) to 1 (its maximum, blue).
3. The rows are in the order of the earlier Fig 1 (`decisions/fig1_rows.tsv`). The name colors give the family of the factor. The phase bar shows the fixed RH phase boundaries of the figures.

Fig 1F:

1. Take the cells of RH and of the AP2XII-8 knockdown with a phase call, in one embedding.
2. Rotate or reflect the cells so that the phase centers point in the directions of the earlier Fig 1 (orthogonal Procrustes). The axes of a UMAP have no meaning, so this changes only the view.
3. The two samples of one embedding share one scale. The points are drawn in a random order (numpy seed 0), so that no phase covers another.

## Notes for readers

- The images use the font Arial. When Arial is not installed, the panels show another font. `run.py` prints the font that it uses.
- The phase scores (Fig 1A) and the UMAPs of Fig 1F are fixed inputs. They need sclab and scanpy and the filtered objects, which this repository does not use for these panels.
- The profile table of the paper has 9,185 genes. This repository holds the rows of the 25 factor genes of `common/factors.csv` only.
- In Fig 1B the rows keep the order of the earlier Fig 1. This order follows the peak time of the profiles, with one exception: SNIP1 (peak at 4.34 h) comes after DMAP1, IX-5 and XII-2 (peaks at 4.41 to 4.45 h).
