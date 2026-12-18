# Notes on stage 18e (for maintainers)

## Which version is the reference

| Figure | Placed page | Panels of the page (original output, build) |
|---|---|---|
| Fig 3E | `fig3/out/fig3_assembled_rearr2_provisional` (`build_assembled_pdf.py`, 2026-12-10, in the export of 2026-12-15 that the v8 manuscript places) | upper part `fig3_fp3e_rearr2_overview_provisional` (`build_fingerprint_overview.py --rearr2`). Its lower part is Fig 3F |
| Fig 3F | `fig3/out/fig3_assembled_v8nums_provisional` (`build_assembled_pdf.py --v8`, 2026-12-18, in the export of 2026-12-18 that renumbers the figures) | `fig4/out/fig4_fingerprint_schematic_1page_5a_v8nums_provisional` (`build_fingerprint_schematic.py --redesign-5a --kz-cube --kz-slice-stack --rearr3 --v8`). This was Fig 5A (`..._5a_v3_provisional`, the same build without `--rearr`). The panel PNG is byte-identical to `fig3_grn_construction_F_fingerprint_schematic.png` of that export |
| Fig 4 | `fig4/out/fig4_assembled_faenrich_fa4619_provisional.pdf` (`build_assembled_pdf.py --fa-cards --budding-col --rop65-panel --redesign-5a --kz-v3 --fa-enrich --fa-final`), Fig 5 before v8 | A `fig4_community_profiles_faenrich_fa4619_provisional` (`build_profiles.py --fig5b-only --budding-col --fa-enrich --fa-final`), B `fig4_peak_wheel_fa_fa4619_provisional` (`build_peak_wheel.py --fa-cards --fa-final`), C `fig4_community_detail_rea002_1page_narrow_provisional` (`build_community_detail.py --rop65-panel`), D `fig4_rop65_network` (`build_rop65_network.py`), F and H `fig4_community_detail_rea009_1page`, `_rea028_1page` (`build_community_detail.py --1page-only`), E, G, I IMF images |
| Fig 5A | `fig3/out/fig3_similarity_network_circles_rows_standalone_180mm` (`build_coreg_networks.py --standalone-circles-rows-180mm`, 2026-12-15) | not ported as a layout. The stage draws `fig4_coreg_similarity_time_6block_1x6_1page_pairs_provisional` (`build_coreg_networks.py --fp3e-pairs`, the lower part of Fig 3E before v8). The standalone layout calls the same circle function with the same edges, colors and highlighted pairs, and adds a title, a key and the call rows. It wrote no JSON and no edge table |
| `supp_clustering` | `planning/methods_supp_2026-10-25/supp_clustering/` | items `gene-fingerprint-schematic`, `layer-distance-distributions`, `ensemble-clustering-commitment`, `community-profile-timing` (regions in `sources.csv`) |
| `supp_annotator` | `planning/methods_supp_2026-10-28_fa4619/` (FA final) | D `annot_composition`, E `annot_tightness` of `render_new.py` |
| `supp_regulator_similarity` | `planning/methods_supp_2026-10-25/` | A `regsim_closeness`, B `regsim_null`, C `regsim_example` of `render_new.py` |

The v8 manuscript (2026-12-17) renumbers the figures (`figure_panel_map_v7_to_v8.tsv` of the manuscript export). Fig 5A becomes Fig 3F. Fig 5B to 5J become Fig 4A to 4I. The six-block circles leave Fig 3E and are in Fig 5A. Fig 3E is new: HDAC3 and MORC with one circle of the 1 to 2 h block. The stage was renamed on 2026-12-18:

| Before v8 | v8 |
|---|---|
| `fig3e_overview` (`fig3_fp3e_v3_overview_provisional`) | `fig3e` (`fig3_fp3e_rearr2_overview_provisional`, a new build, not a rename) |
| `fig3e_networks` | `fig5a` (same build) |
| `fig5a` (`..._5a_v3_provisional`) | `fig3f` (`..._5a_v8nums_provisional`) |
| `fig5b`, `fig5c`, `fig5d`, `fig5e`, `fig5g`, `fig5i` | `fig4a`, `fig4b`, `fig4c`, `fig4d`, `fig4f`, `fig4h` |

- The v3 overview and the v3 schematic references were removed from the bundle. The rearr2 overview with its four tables and the rearr schematic with its three tables were added.
- The `--rearr` schematic differs from the v3 schematic in two text labels only (`COMM_PANELS` "Fig. 5C–E", `FA_TEST_REF` "Fig. 5E"). The `--v8` schematic (2026-12-18) differs from the `--rearr` schematic in three text labels only: `COMM_PANELS` "Fig. 4C–E", `FA_TEST_REF` "Fig. 4E" and `CUBE_REF` "Fig. 3E" (step 1 reads "Fig. 3E, read by gene", as in the `--rearr3` build of 2026-12-17). The data and shapes are equal, and the three tables are identical byte for byte in all builds. The authors approved the two labels of the community figure. The stage uses the three labels of the `--v8` build and the references of that build.
- The reference files of Fig 3F changed on 2026-12-18. The old files (`..._5a_rearr_provisional`) were removed from `data/reference/figures/fig5/`. The new files have the tag `5a_v8nums`.
- The later `--rearr3` page (2026-12-17) adds the letter F and "Fig. 3E, read by gene". The v8 manuscript does not place it.
- The original overview checked its circle edges against the strip edge table in `fig4/out`. Here `checks_fig3e.py` does this check against the strip reference.
- Comments in the copied code keep the figure numbers of the original scripts (for example "Figure 5 C" in `fig4b_peak_wheel.py`). So do internal names (`build_fig5b`, `FIG5B_FAE_BASE`, the JSON meta key `fig5b`), the check keys `fig5a_*` of `fingerprint_extract/manifest.json` (a bundled file) and the reference folder and file names.

The references in `data/reference/figures/fig5/`, `fig3/` and the item folders are the files of the original builds. `gene-fingerprint-schematic/gene-fingerprint-schematic.regenerated.json` was made on 2026-12-17 with the original script and environment (the stored item build wrote no JSON). The same run wrote tables with the bytes of the stored item tables.

## Results on 2026-12-17 (renamed panels checked again on 2026-12-18)

- All figure JSON files are identical to the references (rtol 1e-12, observed 0), except 48 values of `layout.meta.fig5b.annotation_neglog10q` (and the same values in `fig4a_fa_enrichment_drawn.tsv`): max rel 1.6e-14. The q values are identical. `-np.log10` of the same double gives other last digits in the uv Python (numpy 2.5.4) and in the figure venv (numpy 2.5.3), `math.log10` too.
- Not compared in the JSON: `layout.meta.fig5b.annotation_source`, `budding_source` and `layout.meta.peak_wheel_fa_provisional.source` (absolute paths of the original workspace).
- PNG files with the same bytes as the references: Fig 3E, 3F, Fig 4A to 4C, 4F, 4H, Fig 5A (kaleido 1.4.0, Chrome, rendered outside the bash sandbox). Fig 4D (matplotlib 3.11.2 here, 3.10.3 in the talk venv) differs in 8,731 of 135,300 pixels (antialiasing), with the same layout.
- Fig 4D: `fig4d_nodes.csv` and `fig4d_numbers.tsv` have the bytes of the original files. networkx 3.6.1 with numpy 2.5.4 gives the published positions exactly. The talk venv (numpy 2.2.5) gives positions that differ by up to 1.1e-16 from the published file. So the layout is computed here, and the published coordinates are not a fixed input.
- The full matplotlib items of `supp_clustering` (`--items`) differ from the stored PNGs only in the panel letters (LETTERS = False here). The five `supp_annotator` and `supp_regulator_similarity` item PDFs are identical except `/CreationDate`.

## Inputs and the FA variant

- The community tables of the original build (`fig4/assets/community_*.csv`, 35 MB, all clusterings) are made again by `assets.py` from `data/communities/` and the GO table. They equal the REA rows of the original tables when the sources are read as pandas 3.0 read them (`legacy_csv.py`) and written and read again (`roundtrip`). Exception: `community_go_leaf_terms` came from the deliverable `go_terms_long.csv`. Rebuilt from `enrichment.csv.gz`, its pvalue and q_global differ by 1 ULP in some rows. The panels are identical.
- Fig 4A reads the FA enrichment of stage 17e. That table has 6 significant digits, so P and q are computed again from k, n, K, N (as `fa_enrichment_test.py` did) and checked against it (rtol 1e-5). They equal the planning table `fa_enrichment_108x9.csv` exactly. The FA variant draws no "% annotated" values, so the `*_membership_proportions_fa4619.csv` assets are not needed.
- Fig 4B: the original read the sqrt `v5_payload.json` (88 MB) for the hyperLOPIT calls and the curated catalog. Here: `gene_localization.csv` and the foundation tables of the final variant. `gene_localization.csv` has the same class and probability for all 3,094 genes with a row. 20 measured genes with probability < 0.99 have no row and count as "not measured". This changes only the "no call" and "not detected" counts, which the FA cards do not show. The tested family is the 696 curated sets with 5 to 500 of the 4,619 genes (`thresholds` of the payload). Within the 4,619 genes, its memberships and its same-namespace descendants equal those of the payload for all 696 sets. The BUD set is the 45 genes of `gene_sets.tsv` (42 among the 4,619 genes). `fa_imputation_counts.csv` (FA final) is reproduced exactly. The cross-checks against the raw GAF and go.obo (in `/exchange/inbox`) are not ported.
- Fig 3F and `supp_clustering`: the 408 MB rerun cache (`supp/_cache/sm8`) is not bundled. `extract_sm8.py --cache DIR --profiles DIR` makes `data/communities/fingerprint_extract/` (12 files, 493 KB) in 12 s at 0.66 GB, and `--check` makes it again in memory and compares the bytes. `supp_clustering` C needs all 10,665,271 gene pairs of the four matrices, so the extract holds the per-bin pair counts and the summary. The consensus tree of D and E needs the full co-association matrix, so the script builds it, checks it against `gene_support.csv` and keeps the 392 x 392 block and the exact support.
- Fig 4D reads four files of the collaborator talk data (`ToxoMap_Cell/penn_talk/data/derived/rop_community/ml002_*.csv`, 2.2 MB). The project has no license file, and its README says "Private until publication". The authors must clear these files and the ported talk logic before the repository is public.
- `supp_annotator` E: the 1,000 null draws of rea002 are a fixed input (a rerun needs the FA Suite code and its R random stream).
- The coregulation files of the final variant are the same files as those of the sqrt variant (they resolve to `runs/sqrt_r_layer/phase2c`). `regulator_distance_atlas/pair_metrics.csv.gz` differs between the variants and is not read.
- "sqrt" in the Fig 3F summary and in `params.json` is the R-layer transform of the network geometry, not the FA Suite sqrt variant.

## Fig 4A timeline table (2026-12-18)

- `fig4a_timeline.tsv` is new. The original build wrote no table of the timeline. `panels_fig4.fig4a_timeline` takes the rise, peak and fall times of `assets.community_timing()` and the markers of `fig4a_profiles.load_regulation_overlay_vote()` (the default thresholds of the panel: vote 0.70, fdr < 1e-10). `checks_fig4.check_fig4a_timeline` checks it against the Rise, Fall, Peak, Activation and Repression traces of `fig4a.json` (each x is a table value plus a whole number of 6 h cycles, and the hover text names the factor) and against E rise, E peak and E fall of the published `gene_communities` workbook (2 decimals), and of the stage 17d TSV when it is there. 423 markers. A test with one changed peak and one changed factor failed as expected.

## Code

The origin files and their sha256 are in `src/tgrn_paper/NOTICE`. Each module docstring lists its changes. The modules keep only the code of the build of the placed panel. `fig4a_profiles.py`, `fig4b_peak_wheel.py` and `fig4cfh_community_detail.py` were cut from the original scripts by keeping the top-level definitions that the build uses (an AST closure from the build function), then edited by hand.

`run.py` finds the panel modules `panels_*.py` (ORDER, PANELS, make), `verify.py` the check modules `checks_*.py` (ORDER, PANELS, check). `run.py --items DIR` writes the full matplotlib items of the original builds (for the pixel comparisons above).

## Left out

- Fig 4E, 4G, 4I (IMF microscopy images).
- `supp_annotator` A to C (schematic crops). Their example values come from an FA Suite rerun and a sqrt sidecar, and a quantile cut does not give the 10 support strata.
- The Proximity Recall example of the first strip of Fig 3F (not drawn in v3 or rearr), the `community_sizes` part of the `gene-fingerprint-schematic` item (not on the page).
- Label fixes that only the page layout applies (the redrawn last text line of `supp_clustering` A and B, the legend title "side bars in D, colors in E").
- The page layout (letters, captions, placement), and the standalone layout of the Fig 5A circles.

## Colors in the TSV files (2026-12-18)

`fig3e_calls.tsv`, `fig3e_circle_edges.tsv`, `fig3f_genes.tsv` and `fig4b_cards.tsv` have hex colors. The documented read (`comment="#"`) cut these rows at the `#`. `common.write_tsv(..., quote_text=True)` now puts the text fields of these four files in quotes, and refuses an unquoted text cell that starts with `#`. `verify_common.read_tsv` and `fp_verify.read_tsv` read with `comment="#"` and fail when that read differs from a read of all lines. The values did not change.
