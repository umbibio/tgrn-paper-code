# Notes on stage 18e (for maintainers)

## Which version is the reference

| Figure | Placed page | Panels of the page (original output, build) |
|---|---|---|
| Fig 5 | `fig4/out/fig4_assembled_faenrich_fa4619_provisional.pdf` (`build_assembled_pdf.py --fa-cards --budding-col --rop65-panel --redesign-5a --kz-v3 --fa-enrich --fa-final`) | A `fig4_fingerprint_schematic_1page_5a_v3_provisional` (`build_fingerprint_schematic.py --redesign-5a --kz-cube --kz-slice-stack`), B `fig4_community_profiles_faenrich_fa4619_provisional` (`build_profiles.py --fig5b-only --budding-col --fa-enrich --fa-final`), C `fig4_peak_wheel_fa_fa4619_provisional` (`build_peak_wheel.py --fa-cards --fa-final`), D `fig4_community_detail_rea002_1page_narrow_provisional` (`build_community_detail.py --rop65-panel`), E `fig4_rop65_network` (`build_rop65_network.py`), G and I `fig4_community_detail_rea009_1page`, `_rea028_1page` (`build_community_detail.py --1page-only`), F, H, J IMF images |
| Fig 3E | `fig3/out/fig3_assembled_fp3e_v3_provisional` (`build_assembled_pdf.py --fp3e-pairs --fp3e-v3`, 2026-10-26) | upper `fig3_fp3e_v3_overview_provisional` (`build_fingerprint_overview.py --fp3e-pairs --kz-cube --kz-steps34`), lower `fig4_coreg_similarity_time_6block_1x6_1page_pairs_provisional` (`build_coreg_networks.py --fp3e-pairs`) |
| `supp_clustering` | `planning/methods_supp_2026-10-25/supp_clustering/` | items `gene-fingerprint-schematic`, `layer-distance-distributions`, `ensemble-clustering-commitment`, `community-profile-timing` (regions in `sources.csv`) |
| `supp_annotator` | `planning/methods_supp_2026-10-28_fa4619/` (FA final) | D `annot_composition`, E `annot_tightness` of `render_new.py` |
| `supp_regulator_similarity` | `planning/methods_supp_2026-10-25/` | A `regsim_closeness`, B `regsim_null`, C `regsim_example` of `render_new.py` |

Later pages (`--rearr`, `--rearr2`, `--rearr3`, 2026-12-10 to 12-17) move Fig 5A into Fig 3 (as 3E, then 3F), re-letter Fig 5 B to J as A to I, and make the Fig 3E circles a standalone figure. They are not ported. Fig 5A changes only in three in-panel references there (`COMM_PANELS`, `FA_TEST_REF`, `CUBE_REF` in `fingerprint_schematic.py`, not tested).

The references in `data/reference/figures/fig5/`, `fig3/` and the item folders are the files of the original builds. `gene-fingerprint-schematic/gene-fingerprint-schematic.regenerated.json` was made on 2026-12-17 with the original script and environment (the stored item build wrote no JSON). The same run wrote tables with the bytes of the stored item tables.

## Results on 2026-12-17

- All figure JSON files are identical to the references (rtol 1e-12, observed 0), except 48 values of `layout.meta.fig5b.annotation_neglog10q` (and the same values in `fig5b_fa_enrichment_drawn.tsv`): max rel 1.6e-14. The q values are identical. `-np.log10` of the same double gives other last digits in the uv Python (numpy 2.5.4) and in the figure venv (numpy 2.5.3), `math.log10` too.
- Not compared in the JSON: `layout.meta.fig5b.annotation_source`, `budding_source` and `layout.meta.peak_wheel_fa_provisional.source` (absolute paths of the original workspace).
- PNG files with the same bytes as the references: Fig 5A to 5D, 5G, 5I, Fig 3E upper and lower (kaleido 1.4.0, Chrome, rendered outside the bash sandbox). Fig 5E (matplotlib 3.11.2 here, 3.10.3 in the talk venv) differs in 8,731 of 135,300 pixels (antialiasing), with the same layout.
- Fig 5E: `fig5e_nodes.csv` and `fig5e_numbers.tsv` have the bytes of the original files. networkx 3.6.1 with numpy 2.5.4 gives the published positions exactly. The talk venv (numpy 2.2.5) gives positions that differ by up to 1.1e-16 from the published file. So the layout is computed here, and the published coordinates are not a fixed input.
- The full matplotlib items of `supp_clustering` (`--items`) differ from the stored PNGs only in the panel letters (LETTERS = False here). The five `supp_annotator` and `supp_regulator_similarity` item PDFs are identical except `/CreationDate`.

## Inputs and the FA variant

- The community tables of the original build (`fig4/assets/community_*.csv`, 35 MB, all clusterings) are made again by `assets.py` from `data/communities/` and the GO table. They equal the REA rows of the original tables when the sources are read as pandas 3.0 read them (`legacy_csv.py`) and written and read again (`roundtrip`). Exception: `community_go_leaf_terms` came from the deliverable `go_terms_long.csv`. Rebuilt from `enrichment.csv.gz`, its pvalue and q_global differ by 1 ULP in some rows. The panels are identical.
- Fig 5B reads the FA enrichment of stage 17e. That table has 6 significant digits, so P and q are computed again from k, n, K, N (as `fa_enrichment_test.py` did) and checked against it (rtol 1e-5). They equal the planning table `fa_enrichment_108x9.csv` exactly. The FA variant draws no "% annotated" values, so the `*_membership_proportions_fa4619.csv` assets are not needed.
- Fig 5C: the original read the sqrt `v5_payload.json` (88 MB) for the hyperLOPIT calls and the curated catalog. Here: `gene_localization.csv` and the foundation tables of the final variant. `gene_localization.csv` has the same class and probability for all 3,094 genes with a row. 20 measured genes with probability < 0.99 have no row and count as "not measured". This changes only the "no call" and "not detected" counts, which the FA cards do not show. The tested family is the 696 curated sets with 5 to 500 of the 4,619 genes (`thresholds` of the payload). Within the 4,619 genes, its memberships and its same-namespace descendants equal those of the payload for all 696 sets. The BUD set is the 45 genes of `gene_sets.tsv` (42 among the 4,619 genes). `fa_imputation_counts.csv` (FA final) is reproduced exactly. The cross-checks against the raw GAF and go.obo (in `/exchange/inbox`) are not ported.
- Fig 5A and `supp_clustering`: the 408 MB rerun cache (`supp/_cache/sm8`) is not bundled. `extract_sm8.py --cache DIR --profiles DIR` makes `data/communities/fingerprint_extract/` (12 files, 493 KB) in 12 s at 0.66 GB, and `--check` makes it again in memory and compares the bytes. `supp_clustering` C needs all 10,665,271 gene pairs of the four matrices, so the extract holds the per-bin pair counts and the summary. The consensus tree of D and E needs the full co-association matrix, so the script builds it, checks it against `gene_support.csv` and keeps the 392 x 392 block and the exact support.
- Fig 5E reads four files of the collaborator talk data (`ToxoMap_Cell/penn_talk/data/derived/rop_community/ml002_*.csv`, 2.2 MB). The project has no license file, and its README says "Private until publication". The authors must clear these files and the ported talk logic before the repository is public.
- `supp_annotator` E: the 1,000 null draws of rea002 are a fixed input (a rerun needs the FA Suite code and its R random stream).
- The coregulation files of the final variant are the same files as those of the sqrt variant (they resolve to `runs/sqrt_r_layer/phase2c`). `regulator_distance_atlas/pair_metrics.csv.gz` differs between the variants and is not read.
- "sqrt" in the Fig 5A summary and in `params.json` is the R-layer transform of the network geometry, not the FA Suite sqrt variant.

## Code

The origin files and their sha256 are in `src/tgrn_paper/NOTICE`. Each module docstring lists its changes. The modules keep only the code of the build of the placed panel. `fig5b_profiles.py`, `fig5c_peak_wheel.py` and `fig5dgi_community_detail.py` were cut from the original scripts by keeping the top-level definitions that the build uses (an AST closure from the build function), then edited by hand.

`run.py` finds the panel modules `panels_*.py` (ORDER, PANELS, make), `verify.py` the check modules `checks_*.py` (ORDER, PANELS, check). `run.py --items DIR` writes the full matplotlib items of the original builds (for the pixel comparisons above).

## Left out

- Fig 5F, 5H, 5J (IMF microscopy images).
- `supp_annotator` A to C (schematic crops). Their example values come from an FA Suite rerun and a sqrt sidecar, and a quantile cut does not give the 10 support strata.
- The Proximity Recall example of the first Fig 5A strip (not drawn in v3), the `community_sizes` part of the `gene-fingerprint-schematic` item (not on the page).
- Label fixes that only the page layout applies (the redrawn last text line of `supp_clustering` A and B, the legend title "side bars in D, colors in E").
- The page layout (letters, captions, placement).
