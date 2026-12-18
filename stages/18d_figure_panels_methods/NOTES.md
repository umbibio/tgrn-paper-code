# Notes on stage 18d (for maintainers)

## Which version is the reference

- The figures are the Supplementary Methods drafts of 2026-10-25 (`tgrn-figures/planning/methods_supp_2026-10-25/<key>/`). Each draft has a `sources.csv` with the md5 of each source image. On 2026-12-17 all these md5 values agree with the current item builds in `tgrn-figures/supp/<item>/` and `planning/methods_supp_2026-10-25/_build/`. So the drafts use the current item builds.
- The page-layout script of the drafts (`scripts/compose.py`) cuts regions from the item images. `run.py` uses the same regions (source mm, top-left origin, `PANELS` in `run.py`). The full-width panels of `render_new.py` are used whole.
- The references in `data/reference/figures/<item>/` are the tables that the item builds wrote next to their images. `cutrun_library_qc/` holds the three CUT&RUN tables of 2026-10-25 (`tgrn-methods/cut-and-run/supplementary/tables/`) that the original `cutrun_library_qc` read. That build wrote no table.

## Panels, sources and code

| Panel | Item build (region in mm) | Code origin |
|---|---|---|
| `supp_window_de_A` | `de-windows-composition` (2.0, 55.6, 77.0, 116.2) | `supp/scripts/build_de_windows_composition.py`, `de_timecourse_core.py` |
| `supp_window_de_B` | `de-windows-composition` (84.1, 56.4, 162.4, 107.3) | same |
| `supp_window_de_C` | `windowde_deg_counts` (whole) | `planning/methods_supp_2026-10-25/scripts/render_new.py` |
| `supp_window_de_D` | `windowde_de_gate` (whole) | same |
| `supp_cutrun_edges_A` | `cutrun_library_qc` (whole) | same |
| `supp_cutrun_edges_C` | `peak-gene-assignment-normalization` (96.0, 46.0, 182.9, 120.6) | `supp/scripts/build_peak_gene_assignment_normalization.py` |
| `supp_cutrun_edges_E` | `cutrun_edges_2x2` (whole) | `render_new.py` |
| `supp_sweep_consensus_A_grid` | `parameter-grid` (0, 0, 182.9, 32.5) | `supp/scripts/build_parameter_grid.py` |
| `supp_sweep_consensus_A_size` | `threshold-network-size` (whole) | `supp/scripts/build_threshold_network_size.py` |
| `supp_sweep_consensus_B` | `parameter-grid` (0, 36.5, 64.0, 104.0) | `build_parameter_grid.py` |
| `supp_sweep_consensus_E` | `pareto-front` (45.5, 0, 182.9, 59.7) | `supp/scripts/build_pareto_front.py` |
| `supp_sweep_consensus_F` | `front-parameter-space` (0, 0, 182.9, 46.5) | `supp/scripts/build_front_parameter_space.py` |
| `supp_sweep_consensus_G_vote` | `consensus-vote` (0, 56.0, 182.9, 128.8) | `supp/scripts/build_consensus_vote.py` |
| `supp_sweep_consensus_G_support` | `consensus-support-threshold` (0, 0, 182.9, 55.5) | `supp/scripts/build_consensus_support_threshold.py` |

The sha256 of each origin file is in `src/tgrn_paper/NOTICE`. The modules were made from the origin files by block copy. The drawing code is unchanged. The changes:

- `main()` is split into the calculation, `tables()` and `figure()`. `run.py` writes the files.
- `LETTERS = False` in `sm67_common.py` and `de_timecourse_core.py`. The panel letters of the item figures are not drawn. The page layout adds its own letters. With `--items` the letters are drawn.
- The fonts come from `tgrn_paper.figures.fonts.setup_matplotlib`, which has the rc of `scripts/fig_fonts.py` (MPL_FONT_RC). Each figure calls `matplotlib.rcdefaults()` first, because each original script ran in its own process.
- Inputs: the 18a outputs in place of the seminar cache, `data/de/pooled20` in place of the DE folder, `data/cnr` in place of the CUT&RUN folder, `outputs/17b_tables_cutrun` in place of the CUT&RUN tables of 2026-10-25, `data/scrna` in place of tgrn-data.
- Removed cross-checks against files of other figure builds: `fig3/out/proto_f_consensus_freq.csv` (consensus vote) and `supp/front-param-frequency/param_counts.csv` (front parameter space). The front flags are checked against stage 11 in `sm67_common.load_front`. The cell counts of `de-windows-composition` were checked against a member table of the figure folder. They are fixed values now (2,891 and 6,924).
- `supp_window_de` C and D, and `supp_cutrun_edges` E: the original read `window_counts.csv`, `gene_window_gates.csv.gz` and `example_window_2x2.csv` of other item builds. `run.py` makes these tables again: `deg_window_counts()` from the 21 pooled time-window tables (DE rule of `tgrn_paper.de_criteria`), `gene_window_gates()` from `grn_tf_de_gated.csv.gz` of stage 18a, and `table_2x2()`. `gene_window_gates()` calculates the bound set again from the peak-gene table and checks it against stage 18a. It also checks the edges per window against `grn_rep_tf_per_window.csv`.
- The pooling strip under panel B of `supp_window_de` (`render_new.windowde_pooling`) is a schematic. It is not made.

## Verification (2026-12-17)

- `verify.py`: PASS. Observed differences: `supp_window_de_D.tsv` up to 8.3e-13 relative (fdr), 2.4e-13 (qbar), 9.4e-14 (t_pooled), 6.3e-14 (pi). `supp_sweep_consensus_G_vote*.tsv` up to 2.2e-16. All other float columns are identical. These are the differences of stage 18a against its references (pandas 3.1 against pandas 3.0.5), see the NOTES of stage 18a. `supp_window_de_B.tsv` agrees with the 6-digit reference after the same rounding (raw relative difference up to 5.0e-6).
- Negative test: one count in `supp_window_de_C.tsv` changed by 1, one `reach` in `supp_sweep_consensus_E.tsv` changed by 1e-11 relative, one FRiP in `supp_cutrun_edges_A.tsv` changed by 1e-4. `verify.py` failed on all three.
- `supp_cutrun_edges_A` against the tables of 2026-10-25: 43 libraries match by fragments and peaks. SNR ratios and peaks are identical. FRiP differs by up to 5e-5 (17b rounds to 4 decimals). Known differences, listed by `verify.py`: 12 library names (17b uses the SRA library ID or the prep-sheet name), 5 kind texts (not drawn), `AP2XI-5_CnR_rep2` is `AP2IX-5_CnR_rep3` of AP2IX-5 (17b `relabel.tsv`), and the two rows with a tag-matched IgG1 control are not in 17b (decision of 2026-10-28). The image therefore differs from the draft: two points fewer, and one point moves from the AP2XI-5 column to the AP2IX-5 column.
- Time 20 s, peak memory 0.46 GB (run.py). `verify.py` about 1 s, 0.16 GB.

## Byte identity of the images

There is no published image of a single panel (the drafts are composed pages). To check the code, `run.py --items DIR` draws each full item figure with its letters and the savefig settings of the original build (PNG 600 dpi, or 300 dpi for `de-windows-composition`, PDF with dpi 600 for `de-windows-composition` and the `render_new` panels). Results on 2026-12-17 with fonttools 4.65.0:

- The 8 PNG files of `tgrn-figures/supp/<item>/<item>.png` are byte-identical.
- The 8 PDF files of `supp/<item>/` and the 4 PDF files of `planning/methods_supp_2026-10-25/_build/` are identical except `/CreationDate`, with one exception: `cutrun_library_qc.pdf`, because of the 17b data above. With the tables of 2026-10-25 as input (`verify.old_library_rows()` and `render_new.cutrun_library_qc`), the PDF is identical except `/CreationDate`.
- With fonttools 4.69.1 (the version that `uv add matplotlib` brought), the PNG files were still identical, but the PDF font subsets differed. fonttools is therefore pinned to 4.65.0, the version of the original environment.

The panel files of `run.py` are written with `bbox_inches` set to the region. Their PDF files have no `/CreationDate`, so the bytes do not change between runs.

## Renderer and versions

- matplotlib 3.11.2 (pinned, the version of the original environment, Python 3.12), with its bundled FreeType 2.14.3. fonttools 4.65.0 (pinned). numpy 2.5.4, pandas 3.1.0 and scipy 1.18.1 of the repo environment (original: numpy 2.5.3, pandas 3.0.5, scipy 1.18.1). contourpy 1.4.0, cycler 0.12.1, kiwisolver 1.5.1 as in the original. pyparsing 3.3.4 (original 3.3.2). Python 3.14.7.
- Fonts: Arial from `/usr/share/fonts/truetype/msttcorefonts` (msttcorefonts), DejaVu Sans for missing glyphs, STIX Sans for math. `run.py` prints the font. Another font changes the pixels and the PDF, not the data.
- No Chrome and no kaleido: all panels of the three figures are matplotlib figures. The test has no kaleido probe for that reason. It runs inside the agent sandbox.
- `MPLCONFIGDIR` defaults to a folder in the temp directory, so that matplotlib does not need a writable home folder.

## Not in this stage

- `supp_sweep_consensus` C and D (GO recall example, `stability-go-recall-example`): they need the `grn_s4_recall_*` caches of the seminar build, which no stage makes yet. The large caches are not bundled. Panel C (the AMI neighbor diagram) may need only `grn_s4_nb_rep.csv`, which is in `data/reference/seminar/`. This was not checked.
- `supp_cutrun_edges` B (`cutrun_assign_schematic`) and D (`edge-rule-schematic`), and the pooling strip of `supp_window_de` B: drawings.

## Inputs added for this stage (core part)

| Path | Size | Role |
|---|---|---|
| `reference/figures/example-factor-edges/` (2 files) | 4.26 MB | Reference of `supp_window_de` D and `supp_cutrun_edges` E |
| `reference/figures/peak-gene-assignment-normalization/` (2 files) | 227 kB | Reference of `supp_cutrun_edges` C |
| `reference/figures/de-windows-composition/` (4 files) | 180 kB | Reference of `supp_window_de` A and B |
| `reference/figures/pareto-front/front_membership.csv` | 53 kB | Reference of `supp_sweep_consensus` E |
| `reference/figures/de-timecourse-calls-all/window_counts.csv` | 34 kB | Reference of `supp_window_de` C |
| `reference/figures/parameter-grid/` (2 files) | 26 kB | Reference of `supp_sweep_consensus` A and B |
| `reference/figures/threshold-network-size/` (2 files) | 24 kB | Reference of `supp_sweep_consensus` A |
| `reference/figures/cutrun_library_qc/` (3 files) | 22 kB | The input tables of the original `supp_cutrun_edges` A |
| `reference/figures/consensus-vote/` (3 files) | 16 kB | Reference of `supp_sweep_consensus` G |
| `reference/figures/consensus-support-threshold/` (2 files) | 2 kB | Reference of `supp_sweep_consensus` G |
| `reference/figures/front-parameter-space/front_members_per_level.csv` | 1 kB | Reference of `supp_sweep_consensus` F |

23 files, 4.84 MB. Only `verify.py` reads them. The core manifest has 554 files now (bundle id 2bf4cf14). The bundle was not packed again.
