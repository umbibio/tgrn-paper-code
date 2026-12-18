# Notes on stage 18c (for maintainers)

## Which version is the published one

- The references are the panel data of the figure build in `tgrn-figures/fig*/out/` (panels of 2026-10-24, Fig 1 counts of 2026-10-19). The PNG files of that build have the same md5 as the panels of the figure export `figures_2026-11-24` (its `MANIFEST.csv`). The export of 2026-12-07 uses the same artwork.
- Fig 1 of the manuscript is an image that the figure owner assembled from an older render. Only the data panels G and H are reproduced here, against the current `fig1/out/fig1_counts.csv`. The counts use the DE rule of 2026-10-19 (`p_adj` < 0.05, absolute `Qbar` > 1, detection > 0.05). The older Fig 1 used `p_adj` < 1e-6.
- Fig 3C uses the points of stage 11. `data/reference/fig3_scores.csv` is identical to `fig3/out/fig3_scores.csv`.

## Verification (2026-12-17)

- All panel data match. Observed differences: Fig 2B `diff` and `band` up to 1.9e-16 (1/h, about half of the values are identical), Fig 2A cell arrays up to 3.8e-15, Fig 2A summaries and RH band below 1e-14 relative, Fig 1H positions up to 2.8e-14 px. All counts, flags, row orders and the phase bar are identical. The small float differences are probably from pandas 3.1 (exact CSV parsing) against pandas 3.0.5 of the original environment, as in stage 18a. This was not tested with pandas 3.0.5.
- The six PNG files are byte-identical to the published panel images. The PDF files differ from the published PDF files only in `/CreationDate` and `/ModDate` (16 bytes).
- `verify.py` was also run with one count changed in `fig1g.tsv` and one `diff` value changed by 1e-11 in `fig2b.tsv`. It failed on both.
- Run time on the development computer: 289 s for all panels outside the agent sandbox (Fig 2A about 3 minutes, most of it the point KDE). Inside the agent sandbox, the Fig 2A arrays alone took 6 minutes. Peak memory 1.44 GB. `verify.py` takes about 1 second and 150 MB.

## Renderer

- plotly 5.24.1, kaleido 1.4.0 and choreographer 1.3.0, the versions of the original environment. They install on Python 3.14. Pillow 12.3.0 measures text. `uv add` also brought orjson, simplejson, tenacity, logistro and platformdirs 4.15.1 (the original had platformdirs 4.11.8).
- plotly < 6 does not talk to kaleido 1.x. `src/tgrn_paper/figures/kaleido_compat.py` routes `write_image` and `to_image` to kaleido 1.x, as in the original. Every module that exports imports it.
- Chrome: kaleido uses the Chrome for Testing that choreographer downloads (`~/.local/share/choreographer/deps/chrome-linux64`, version 142.0.7444.175 here). `uv run kaleido_get_chrome` downloads it.
- The agent sandbox of the development computer blocks the sockets that Chrome needs (`socket() failed: Operation not permitted`). Before 2026-12-18, kaleido then waited with no end. Now `kaleido_compat` puts a time limit on the start of Chrome and the first export (60 s, `TGRN_CHROME_TIMEOUT`) and stops with "Chrome did not start". It also stops at once when the kaleido server thread ends (Chrome closed at the start), which is what happens in the sandbox. Tested on 2026-12-18: in the sandbox, each of the stages 18c, 18e, 18f, 18g and 18h stopped with the message in 2 to 22 s. Outside the sandbox, all PNG files were byte-identical to the earlier outputs and `verify.py` passed.
- `run.py --no-images` writes the TSV files with no Chrome. Before 2026-12-18 it still started Chrome: `fig2a_polar_deviation.build` made the hybrid PDF figure (raster layers from kaleido) also with no images. Now `build(..., hybrid=False)` skips it. `verify.py --no-images` skips the image checks. The test runs the stage with `--no-images` when its Chrome probe fails (it was skipped before).
- Fonts: the panels name the family Arial. Chrome uses the Arial of the system (msttcorefonts 2.82 here, `/usr/share/fonts/truetype/msttcorefonts`). The layout code measures text with the Arial file, else Liberation Sans (same advance widths), else an estimate. The label layout of Fig 1H and the overlap checks depend on these widths. With the estimate, the layout can differ from the published panel, and the check of the Fig 1H label positions then fails. `run.py` prints the font that it uses.
- Byte-identical PNG files need the same Chrome and the same fonts. Another Chrome version can change the antialiasing or the text rendering. That is not a failure.

## Determinism

- Fig 1H: the label placement tries 300 orders. The shuffles use `random.Random(1)`, as in the original.
- Fig 2A: the cells drawn for a factor with more than 4,000 cells are a sample with `numpy.random.default_rng(0)`, as in the original. The sample order follows the sample list (sorted file names), so the draws are the same.

## Differences from the original scripts

- Fig 1G and 1H: only the bulk count set. The timed sets S1 to S3 of `fig1_counts.csv` are not drawn and not made. The verification uses the bulk rows only. The row order and the families are in `decisions/fig1_rows.tsv`. The alias names of the DE files (HP1, MYBX, MYBY) map to the factor names through `factors.csv`, not through a fixed table. Panel B (mRNA heat map) is in stage 18g.
- Fig 2B: only the panel of the assembled figure (version nodupsPureCCA, 85% band). The exploratory strip and grid plots and the 98% outputs are not made. The samples come from the annotation files, not from the embedding files.
- Fig 2A:
  - The interpolated sc-type phase scores come from the stored arrays `panelC_nodupsPureCCA_v3.npz` (2026-09-17). The original computes them with sclab 0.4.2 and scanpy from the filtered h5ad objects, the marker table `fig2/assets/sctype_markers_cc_phase.csv.gz` and NDBSpline. sclab, scanpy and the marker table are not in this repository. A later stage that uses the scrna part can make them again.
  - The other arrays of the npz file (X_shift, densities, the cells drawn, the RH band) are computed again and compared with the file.
  - The DE counts are computed again with no cache, and compared with the published DE cache (`panelC_de_nodupsPureCCA_p0.05_l1_e0.05.npz`).
  - The accumulation ring and the order of the polar plots come from the Fig 2B tables of this stage, not from the files of the original build.
  - The command-line options are fixed at the values of the published panel. The SVG, HTML and JSON outputs are not written.
- Fig 3C: only `pareto_row_figure`. The selection flow (panel B), the schematic, the corner layout and the parameter heat maps (supplementary) are not made. The fixed values 0.708, 0.816 and 0.267 of the representative setting are checked in `run.py` and in `verify.py`.
- Fig 3D: the original checked its totals against `fig3/out/fig3_consensus_levels_numbers.json` and the planning table `planning/fig34_rework_2026-10-17/links_per_window.csv`. The planning table is byte-identical to `fig3/out/fig3_links_per_window.csv` (the published panel data), so it is not in the bundle. The stage counts the edges from the consensus network and checks them against the record of the consensus run (`consensus/meta.json`: accepted edges, kept genes and factors, minimum support, edges per window) and against fixed values. `verify.py` compares the table with the published panel data and the totals with `reference/seminar/grn_s6_summary.json`.

## Inputs added for this stage (core part)

| Path | Size | Role |
|---|---|---|
| `scrna/embedding/*.shared_embedding.csv.gz` (22 files) | 10.8 MB | Fixed input of Fig 2A (scVI run A, cannot be made again) |
| `scrna/phase_scores/panelC_nodupsPureCCA_v3.npz` | 2.2 MB | Fixed input of Fig 2A (phase scores), and reference for the computed arrays |
| `reference/figures/` (14 files) | 4.6 MB | Published panel data, the published plotly JSON of Fig 1H and Fig 2B (positions, row order, phase bar), the DE counts of Fig 2A and the six published PNG files |

## Not in this stage

- Other main-figure panels: Fig 1A and 1B (stage 18g), Fig 3A (CUT&RUN profiles, stage 18f), Fig 3B (selection flow), Fig 3E and 3F, and the panels of Fig 4 and Fig 5. Stages 18e, 18f and 18g make the data panels among them. The others are drawings, microscopy or figures of the collaborating teams. The letters are those of the manuscript version 8.
