# Notes on stage 18g (for maintainers)

## Which version is the reference

- The references in `data/reference/figures/fig1/` are the files of the original build in `tgrn-figures/fig1/out/`:
  - `fig1_A_polar.{json,png}` and `fig1_F_umap_{wt,kd}_{own,stored}.{json,png}` (2026-10-24 11:56 to 11:57, `fig1/scripts/build_panels_af.py`, last changed 2026-10-08).
  - `fig1_B_mrna.{json,png}` (2026-10-24 11:56, `fig1/scripts/build_panels.py`, last changed 2026-10-15). The placed scale is S1g.
  - `fig1_A_phase_scores.tsv`, `fig1_A_phase_summary.tsv` and `fig1_B_phase_bar.tsv` (2026-10-28, `fig1/scripts/export_fig1a_phase_table.py`). That script asserted that its tables redraw the rings of `panel_a()` byte for byte.
- The PNG files have the md5 of the figure export of 2026-12-18 (`figures_2026-12-18/MANIFEST.csv`): 1A `40fd66a2...`, 1B `fddf599b...`, and the four 1F elements `e568cbd8...` (kd own), `3b93d1ec...` (kd stored), `7beacbaf...` (wt own), `0a62ebef...` (wt stored).
- The phase-score cache of Fig 1A is `data/scrna/phase_scores/panelC_nodupsPureCCA_v3.npz`, the same file as stage 18c (md5 `17f18769...`, also the md5 in the README of the export of 2026-10-28).

## Panel letters and placement (manuscript version 8)

- The page export of 2026-12-18 (`fig1/scripts/build_assembled_pdf.py`) places A, B, G and H. C, D, E and F are gray placeholder boxes. The 1F UMAPs are "elements" of that export (folder `elements/`), for the owner of the 1F drawing.
- The Fig 1 image in the v8 manuscript (docx, `word/media/image2.jpg`) is the owner's assembly, not the page export. Its A (with the parasite drawings), B, F (with the −IAA and +IAA UMAPs), G and H are restyled renders: for example "Myb3", "Time (hrs)" and a different A layout. By eye the data agree with the panels of this stage (row order, heat-map pattern, ring peaks, the WT and KD UMAP shapes of the "stored" embedding). They cannot be compared byte for byte. Stage 18c has the same note for 1G and 1H.
- The v8 legend of 1B says "ordered by peak time". The row order is the order of the earlier Fig 1 (`decisions/fig1_rows.tsv`, a copy of the file of stage 18c). With the profiles of this extract, SNIP1 (peak 4.34 h) is after DMAP1, IX-5 and XII-2 (4.41 to 4.45 h). All other rows are in peak order. This is the order of the placed panel.
- The family colors of the 1B names were read off the earlier Fig 1 and still need the confirmation of the figure owner (export README of 2026-12-18).

## Results on 2026-12-18

- All seven figure JSON files are identical to the references (284, 6,038 and 4 x 174 numbers, rtol 1e-12, observed 0). The embedded raster images (data URIs of the 1A rings and the 1F points) are identical strings.
- `fig1a.tsv` and `fig1a_phases.tsv` equal the tables of the original export (observed 0 difference). The rings drawn again from `alpha` equal the original image. `fig1b.tsv` equals the heat map of the original JSON. The four point sets of `fig1f_umap_cells.tsv` drawn again equal the original images.
- PNG files: all six byte-identical to the references (plotly 5.24.1, kaleido 1.4.0, Chrome 142, msttcorefonts Arial, rendered outside the bash sandbox).
- PDF files: `fig1b.pdf` has the size of the original and differs only in `/CreationDate` and `/ModDate` (12 bytes). The original 1A and 1F PDFs were printed by Chrome from the SVG (`build_export_bundle.chrome_print_svg`, true size, 1 px = 0.75 pt). The PDFs of this stage are kaleido PDFs, as in stage 18c. Their page is 0.42 pt larger (139.92 x 133.92 pt for 1A, 78 x 84 pt for 1F).
- Negative tests: one `expression_scaled` of `fig1b.tsv` and one `alpha` of `fig1a.tsv` changed by 1e-11 relative, one `x_px` of `fig1f_umap_cells.tsv` moved by 0.2 px, and one shape of `fig1a.json` changed by 1e-11 relative: `verify.py` failed on all four (6 failures). One point moved by 3 px also fails the redraw of its element.
- Time: `run.py` 24 s with the images (most of it the 1F label search), peak memory 0.67 GB. `verify.py` 4 s, 0.68 GB.
- The test falls back to `--no-images` in the agent sandbox (the Chrome probe waits 120 s).

## CSV parsing

The original build ran pandas 3.0.5, whose `read_csv` parses decimals with `precise_xstrtod`. pandas 3.1 returns the nearest double. For the inputs of this stage, the two parsers differ in 2,097 of 6,425 profile values and in 116 of 130,442 UMAP values (one unit in the last place). Without `legacy_csv`, 3,128 of the 5,397 heat-map values of 1B differ from the reference by up to 8.9e-16. The stage reads both inputs with `legacy_csv.read_csv` (a copy of the module of stage 18e, with `LICENSE-pandas`). The JSON files are then identical. The npz file needs no parser.

## Inputs added for this stage (core part)

| Path | Files | Size | Role |
|---|---|---|---|
| `profiles/rnaexpr_scaled_v2_factors.csv.gz`, `profiles/manifest.json` | 2 | 58 KB | Extract of the profile table: the header and the lines of the 25 genes of `factors.csv`, byte for byte (`extract_inputs.py`) |
| `scrna/umap/fig1f/fig1F_own_{wt,kd}.csv.gz` | 2 | 731 KB | Fixed input of 1F: the cache of `fig1/scripts/fig1_umap_data.py` (2026-10-08), a byte copy |
| `reference/figures/fig1/` | 15 | 1.93 MB | References. Read only by `verify.py` |

19 files, 2.72 MB. The core manifest has 710 files (1.37 GB) now, bundle id ab31a593. The bundle was not packed again.

### The profile extract

- Source: `rnaexpr_scaled_v2.csv.gz` (15.6 MB, 9,185 genes x 257 times, sha256 `b6d92643...`), in `/exchange/inbox/` (linked from `tgrn-data/profiles/`). The Methods source map (`methods_drafts/SOURCES.md`, M14) gives its origin: the notebook `profiles-v2.ipynb` (RNA, executed out of order). The gene communities and stage 18e use the same file.
- `extract_inputs.py --profiles DIR` writes the extract (gzip with no name and no time, so the bytes do not change). `extract_inputs.py --check --profiles DIR` makes it again in memory and compares. Without `--profiles`, `--check` compares the extract with `manifest.json` and `factors.csv` only.
- The full table was not bundled: the panel needs 21 rows. The roadmap keeps the expression profiles as a start point of a later stage (07).
- The source is owned by another user (`nobody`), so `inputs.py link` cannot hard-link it. The extract is made in this repository, and its source in the provenance table is the file in `data/` itself.

### The UMAP input of 1F

- `fig1/scripts/fig1_umap_data.py` read the filtered objects (`X_pca`, `X_2Dumap`) and the annotations, kept the cells with a phase call, and ran scanpy `neighbors` and `umap` (seed 0) for five settings. The placed elements use `stored` (`X_2Dumap`) and `pcall_nn15_md0.5` (all 30 PCs, 15 neighbors, min_dist 0.5). The other four settings are in the file but not drawn.
- scanpy and umap-learn are not in this repository, and a UMAP is not stable across versions. So the file is a fixed input, as the scVI embedding of stage 18c.
- `extract_inputs.py --check` compares the cells, `cc_phase` and `time` with the annotations (core part). When the scrna part is in `data/`, it also compares `stored_x` and `stored_y` with `obsm["X_2Dumap"]` of the filtered objects, which `data/scrna/tgrn_scrna.h5ad` holds (float32, exact). Both pass. The cache wrote the times with 16 significant digits, so the time check allows 1e-15 h.
- The UMAPs of the stored PCA cannot be checked here. The run did not record its versions. The environment of the figure workspace has scanpy 1.12.4 and umap-learn 0.5.12 now.

## Code

Origin and sha256 in `src/tgrn_paper/NOTICE`. `fig1_af.py` keeps the calculation and the drawing code of panels A and F of `build_panels_af.py` unchanged, with `band_alpha`, `peaks` and the colors of `fig2/scripts/phase_scores.py` and the size of panel A of `fig1_layout.py`. Removed: the "shared" embedding of 1F (not in the export), the Chrome print of the PDF, the progress prints and an unused helper (`_seg_hits_box`). Added: the tables of `export_fig1a_phase_table.py` (as the return value of `panel_a`), the label positions and the cell table of 1F. `fig1b_mrna.py` keeps `panel_b` of `build_panels.py` and `expression` of `fig1_data.py` unchanged. Only the scale S1g is drawn (the scales S0, S1 and S2 were for comparison). `run.py`, `verify.py` and `extract_inputs.py` are written for this repository. The assert of the label search (`no clear label position`) is kept.

The kaleido export of plotly 5 needs `tgrn_paper.figures.kaleido_compat`. The original PNG export is the same (`fig.write_image(scale=...)`), so the PNG files are byte-identical.

## Main-figure panels of version 8: coverage after this stage

| Figure | Built (stage) | Not built |
|---|---|---|
| Fig 1 | A, B, F elements (18g), G, H (18c) | C, D, E: plaques, fitness scores, protein IFA and division phenotypes of the experimental team. F: the workflow drawing |
| Fig 2 | A, B (18c) | None |
| Fig 3 | A (18f), C, D (18c), E, F (18e) | B: drawn flow diagram |
| Fig 4 | A to D, F, H (18e) | E, G, I: microscopy |
| Fig 5 | A (18e) | B to O: the figure of the experimental team (one raster JPEG, no per-panel source) |
| Fig 6 | None | All: the AAF1 figure of the experimental team |
| Fig 7 | None | All: the motif and occupancy figure of a collaborator (code in the collaborator project ToxoMap_Cell) |

## Left out

- The "shared" 1F embedding (`fig1_F_umap_*_shared`, the shared scVI UMAP): not in the export of 2026-12-18.
- The comparison scales of 1B (`fig1_B_mrna_scaleS0/S1/S2`) and `fig1_B_scales_compare.png`.
- The page assembly (`build_assembled_pdf.py`) and the placeholders.

## License status

- Code: `build_panels_af.py`, `build_panels.py`, `fig1_data.py`, `fig1_layout.py`, `phase_scores.py` and `de_palette.py` are figure code of the paper (tgrn-figures). That workspace has no license file. The code is under the license of this repository, as the code of stages 18c to 18f. `legacy_csv.py` contains the port of pandas `precise_xstrtod` (BSD 3-Clause, `LICENSE-pandas`).
- Data: the profile table and the UMAP cache come from the scRNA-seq data of the paper (raw reads in SRA PRJNA1573244 and PRJNA1002574). No collaborator data are in the new inputs.
