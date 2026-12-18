# Notes for maintainers: stage 18h

## Layout of the stage

- `run.py` and `verify.py` load one figure module and one check module per figure: `fig_<short>.py` and `checks_<short>.py` (short = scrna_qc, clock, density, profiles). The contract is in the docstring of `common.py`.
- The ported modules have the prefix of their figure (`scrna_qc_*.py`, `clock_*.py`, `density_*.py`, `profiles_*.py`). Each docstring names its origin and its changes. `src/tgrn_paper/NOTICE` lists the origins with sha256.
- `common.write_tsv` puts the text fields in quotes when a text cell starts with `#` (a color). Then the documented read (`comment="#"`) reads the table whole. `common.read_tsv` (verify) fails when the read with `comment="#"` differs from a read of all lines.
- `legacy_csv.py` is a copy of the module of stage 18g (the pandas 3.0 number parser). pandas 3.1 reads some decimals 1 ulp differently: about 37,000 `time` values of the annotations, and the WT Scrublet threshold. The stage reads its CSV inputs with `legacy_csv` to get the numbers that the original read.

## References and image checks

The hidden option `--items DIR` writes the full item figures of the original build, with the panel letters. Compare them with the originals in the figure workspace (`tgrn-figures`). Result on 2026-12-18:

| Item | Panels | Original | Result |
|---|---|---|---|
| `scrna_qc_condensed` | `supp_scrna_qc` all | `planning/methods_supp_2026-10-25/_build/scrna_qc_condensed.pdf` | PDF identical except `/CreationDate`. The `_build` PNG is a Ghostscript render (see below): identical |
| `cc-clock-overview` | `supp_clock` A, B, E | `supp/cc-clock-overview/cc-clock-overview.png` (300 dpi) | Pixels identical inside the placed regions. The item sub-panels that the page does not place are not drawn |
| `cc-clock-periodic-genes` | `supp_clock` D top | `supp/cc-clock-periodic-genes/cc-clock-periodic-genes.png` (300 dpi) | As above |
| `clock_phase_loop`, `clock_heatmap`, `clock_validation` | `supp_clock` C, D bottom, F | `_build/<item>.pdf` | PDF identical except `/CreationDate`. The gs PNG is identical for C and D. `_build/clock_validation.png` is stale (631 pixels differ in the tick labels, the PNG is older than its PDF) |
| `cc-density-vs-wt-examples` | `supp_density` A | `supp/cc-density-vs-wt-examples/cc-density-vs-wt-examples.png` | PNG identical. PDF identical except `/CreationDate` and `/ModDate`. The item saved no JSON. The JSON of the original `figure()` (run in the figure venv) equals `supp_density_A.json` (12,721 numbers) |
| `density_threshold`, `density_delta` | `supp_density` B, C | `_build/<item>.pdf` | PDF identical except `/CreationDate`. The `_build` PNGs are older than the PDFs, so they are not a target |
| `profiles_atac_transfer`, `profiles_one_gene`, `profiles_heatmaps` | `supp_profiles` A, B, C | `_build/<item>.pdf` | PDF identical except `/CreationDate`. gs PNG identical for B and C. `_build/profiles_atac_transfer.png` is stale (older box text) |
| `factor-expr-imputed__all__umi` | `supp_profiles` D | `supp/factor-expr-imputed/factor-expr-imputed__all__umi.png` | PNG identical. PDF identical except `/CreationDate` |

- The `_build/*.png` files of the page layout are Ghostscript 10.02.1 renders of the PDFs: `gs -q -dNOPAUSE -dBATCH -sDEVICE=png16m -r200 -dTextAlphaBits=4 -dGraphicsAlphaBits=4 -o X.png ITEM.pdf` for `scrna_qc_condensed` and the clock items, `-r300` for the profiles items. The matplotlib PNG of `--items` is not the same file.
- Plotly (`supp_density` A) needs Chrome. In an agent sandbox, kaleido can hang with no error. Run the image export on a normal shell.
- Page regions (mm from the top-left corner of the item):
  - `scrna_qc_condensed` (174 x 94.8): A (0, 0, 174, 29), B (0, 29, 76.6, 64.2), C_plane (76.6, 29, 174, 64.2), C_key (0, 64.2, 174, 69.2), D (0, 69.2, 174, 94.8). The B and C border is at 76.6 mm (the color-bar label of B ends at 74.5 mm, the axis label of C starts at 78.7 mm), not at the letter (73.6 mm). The key describes C only, but it runs under B and C, so it is a part of its own.
  - `cc-clock-overview`: the page region (0, 0, 110, 57) holds A and B. The stage cuts at 71.8 mm (the color-bar label of A ends at 70.5 mm, the y label of B starts at 73.6 mm). E is (83.4, 59.5, 179.6, 118.3).
  - `cc-clock-periodic-genes`: D top is (0, 0, 180, 58).
  - `cc-density-vs-wt-examples`: the stage writes the whole item. The page crops (2.6, 0, 120.2, 108.9) at scale 0.955 and masks the two item letters.
- The md5 values in `planning/methods_supp_2026-10-25/<figure>/sources.csv` match the current files for all four figures (2026-12-18). The `supp_scrna_qc` rows have a path error (`supp/A/...`, `supp/B/...`): the items are `qc-quality-score`, `qc-mixture-final-cut` and `qc-doublet-removal`.
- `supp_profiles` D: the page placed a raster (`supp_full_set_2026-10-23/_build/src/s03_mrna_profiles__sfig_absolute_mrna.png`, 1409 x 2048) that is a downscale of an earlier render of the same item from the same tables. It is not pixel-identical (older font, other clipping of the band near zero on the log axis). The stage writes the current item.

## Inputs that the stage makes

Three scripts make the extracts in `data/supp_figures/`. Each writes a `manifest.json` with the size and sha256 of the sources and of the extracts. `--check` compares the files in `data/` with the manifest, with the bundled data and, when the source folders are given, with an extract made again.

```bash
uv run python stages/18h_figure_panels_scrna/extract_scrna_qc.py --nb00 tgrn-figures/supp/scrna-qc-filtering/_work/nb00
uv run python stages/18h_figure_panels_scrna/extract_scrna_qc.py --check [--nb00 DIR] [--no-kde]
uv run python stages/18h_figure_panels_scrna/extract_clock.py --figures tgrn-figures --scrna-csv tgrn-data/sc-rna-seq/csv
uv run python stages/18h_figure_panels_scrna/extract_clock.py --check [--figures DIR --scrna-csv DIR]
uv run python stages/18h_figure_panels_scrna/extract_profiles.py --hunter SEED_DATA --figures tgrn-figures --profiles tgrn-data/profiles
uv run python stages/18h_figure_panels_scrna/extract_profiles.py --check [--hunter DIR --figures DIR --profiles DIR]
```

- `extract_scrna_qc.py --check`: the features equal the BAM QC tables. The counts equal stage 17c. The q of the cells with q > 0.9 equal `filtered10_obs.tsv.gz` (and the filtered objects in `data/scrna/tgrn_scrna.h5ad` when the scrna part is there) to 3e-14. q made again with `scipy.stats.gaussian_kde` (3-D density of mean_clip_frac, std_clip_frac and mean_base_qual / 10 of the gated barcodes, then log10(d + 1), scaled to 0 to 1) agrees to 7e-14. That step takes about 1 minute and 0.45 GB (`--no-kde` skips it). The stored mixture labels follow from the stored components (6 digits). The mixture fit itself used scikit-learn, which is not in the environment, so the components are a fixed input.
- `extract_clock.py`: the clock rerun (sclab 0.4.2, `sm2clock_compute.py` of the figure workspace) is not ported. Its results are fixed inputs. The map from pseudotime to hours (sclab `_area_under_curve`) is not needed by the placed panels.
- `extract_profiles.py`: the label tables of the transfer to scATAC-seq come from a recovered copy of the transfer project of the authors (`tgrn-methods/methods_hunter/cell_cycle_label_transfer_rna_to_atac/seed_data/`). That folder has no license file and no git history. Only derived label values are bundled. No code of it is copied. The worked example of `supp_profiles` B is not computed again: that needs ALRA (R), the sclab spline and the 300 MB scATAC object.
- `data/profiles/rnaexpr_scaled_v2.csv.gz` and `chraccs_scaled_v2.csv.gz` are copies (the source belongs to another user). Their sha256 equal the source sha256 in `data/profiles/manifest.json` and in `data/communities/fingerprint_extract/manifest.json`.

## Data quirks

- `supp_scrna_qc` D: the original binned the scores of `cell_scores.csv.gz` (6 digits). With full precision, 156, 210 and 545 Scrublet scores (WT, AP2IX-5, AP2X-7) move one bin down. scDblFinder scores do not move.
- `supp_scrna_qc` B and C: q went through `cell_scores.csv.gz` at 10 digits before the item tables (6 digits). The checks round the same way. Without the 10-digit step, 4 q values differ after rounding.
- The UMI counts of 341, 375 and 386 cells (WT, AP2IX-5, AP2X-7) in the filtered objects are lower than in the nb00 table, because a later step drops genes. The check tests "equal or lower".
- `supp_density` A and B take q from `filtered10_obs.tsv.gz` with 7 significant digits: the text of the per-cell tables that the original read. Full precision puts no cell on the other side of a cut.
- `supp_profiles` B: the E row is the 6,985-cell imputed build (Pearson r 0.910 with `rnaexpr_scaled_v2` for AP2XII-9). C shows `rnaexpr_scaled_v2` for the 6,469 genes of that build.
- `supp_profiles` D: the total UMI means of the item count all genes of the raw matrix. They agree with the `total_counts` of stage 17c to 2e-4 (the check allows 5e-4).

## Checks against other builds that were removed

- `supp_density` A: the check against the item `cc-density-bands`. C: the check against the Fig 2A JSON and its cache. The x_shift equality is kept, and verify compares the HDAC3 values with `fig2_polar_deviation_stats.csv`.
- `supp_profiles` C: the read of `scaling_terms_accessibility.csv` only printed a count.

## Inputs added (2026-12-18)

65 files, 41 MB (gzip size): `data/supp_figures/` (4.5 MB), the reference tables in `data/reference/figures/` (13 item folders) and the two full profile tables in `data/profiles/` (33.5 MB). The core manifest has 775 files (1.41 GB) now, bundle id `7f627519`. The bundle was not packed again.
