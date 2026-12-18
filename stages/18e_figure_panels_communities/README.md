# Data panels of the gene-community figures

Stage folder: `stages/18e_figure_panels_communities/`

This stage draws the data panels of Fig 3E and 3F, Fig 4, Fig 5A and three supplementary figures again from the data. For each panel it writes the image (PDF and PNG) and the plotted values (TSV). The page layout of the figures (panel letters, placement, captions) is not in this repository.

| Figure | Panels made | Panels not made |
|---|---|---|
| Fig 3 | E, F | Fig 3A is in stage 18f. Fig 3C and 3D are in stage 18c. Fig 3B is a drawn flow diagram |
| Fig 4 | A, B, C, D, F, H | E, G and I (microscopy images) |
| Fig 5 | A | B to O: a figure of the collaborating teams. It is not in this repository |
| `supp_clustering`, "Ensemble clustering and gene communities" | A and B (one figure), C, D and E (one figure), F | None |
| `supp_annotator`, "Community identity (Functional Annotator)" | D, E | A, B and C (drawn schematics) |
| `supp_regulator_similarity`, "Regulator similarity" | A, B, C | None |

The Functional Annotator (FA) outputs are those of the variant "final" of the analysis (see the [data guide](../../docs/DATA.md#functional-annotation)).

The panel names follow the figures of the manuscript version 8. In earlier versions, Fig 3F was Fig 5A, Fig 4A to 4I were Fig 5B to 5J, and the circles of Fig 5A were the lower part of Fig 3E. The reference files in `data/reference/figures/` keep the names of the original builds.

## Run

Run stage 17e first. This stage reads its FA enrichment table (Fig 4A).

```bash
uv run python stages/17e_tables_annotation/run.py
uv run python stages/18e_figure_panels_communities/run.py
uv run python stages/18e_figure_panels_communities/verify.py
```

- Time: `run.py` about 30 seconds (20 seconds with `--no-images`), `verify.py` about 2 seconds. Memory: about 0.6 GB at peak, plus Chrome for the images.
- Needs: the core part of the data and the result of stage 17e. Chrome for the images of the plotly panels (kaleido starts it). If kaleido does not find Chrome, run `uv run kaleido_get_chrome`. No R.
- To make some panels only, add `--panel NAME` one or more times. NAME is a panel, for example `fig4b`, or the start of panel names, for example `fig4` or `supp_clustering`.
- To write the JSON and TSV files only, with no images, add `--no-images`. Then run `verify.py --no-images`. Use this when Chrome cannot start. If Chrome does not start in 60 seconds, `run.py` stops with the message "Chrome did not start". To wait longer, set `TGRN_CHROME_TIMEOUT` to a number of seconds.

## Expected

`verify.py` prints `PASS` on its last line. It compares each panel with the panel data of the original figure build (`data/reference/figures/`):

- Plotly panels (Fig 3E, 3F, Fig 4A to 4C, 4F, 4H, Fig 5A, `supp_clustering` A and B): the figure JSON, value by value (traces, shapes, text and layout). Numbers agree to a relative difference of 1e-12. In this release all numbers are identical, except 48 values of Fig 4A: the -log10 q of the FA block differ by at most 2e-14 (relative). The q values are identical. The two Python builds compute log10 with different last digits.
- The TSV files: value by value with the tables of the original build. Counts, names and the row order are identical. Where the original table was rounded, the comparison rounds in the same way.
- Fig 4D: the node table (the positions of the seeded network layout) and the numbers table have the same bytes as the original files.
- The fixed numbers of the original builds and of the captions are checked again, for example 105 FA heatmap tiles with q < 0.05 in Fig 4A and the imputed counts of the eight cards of Fig 4B. The drawn edges of the Fig 3E circle must be the edges of the same block in Fig 5A.
- `fig4a_timeline.tsv`: the rise, peak and fall times and the regulator markers agree with the figure JSON of Fig 4A, and the times agree with the columns E rise, E peak and E fall of the published table `gene_communities`.

The script also checks that each PDF and PNG file is there and that each PNG has the size of its panel. It reports which images have the same bytes as the original images. In this release, with Chrome and kaleido 1.4, all plotly PNG files have the same bytes. The matplotlib images (Fig 4D and the supplementary panels) can differ in small details of the antialiasing, because the version of matplotlib is newer.

## Outputs

The stage writes to `outputs/18e_figure_panels_communities/`. Each TSV file starts with `#` lines that describe its columns. Read it with `pd.read_csv(path, sep="\t", comment="#")`. In `fig3e_calls.tsv`, `fig3e_circle_edges.tsv`, `fig3f_genes.tsv` and `fig4b_cards.tsv` the text fields are in quotes, because the colors start with `#`. A plotly panel also has a JSON file: the full figure (traces, shapes, text and layout). Open it with `plotly.io.read_json(path)`.

| Files | Figure, panel | Contents |
|---|---|---|
| `fig3e.{json,pdf,png}` | Fig 3E | The regulator similarity of HDAC3 and MORC: the factor slice, their fingerprints in the 1.00 h window, their angle and closeness, and the similarity network of the 1 h block of that window (1 to 2 h) |
| `fig3e_fingerprints.tsv`, `fig3e_summary.tsv` | Fig 3E | The 1,578 target genes of the two factors in the window, and the numbers in the panel text |
| `fig3e_circle_edges.tsv`, `fig3e_calls.tsv` | Fig 3E | Each similarity-family pair in the block of the circle (called windows, drawn or not, color), and the 24 window calls of HDAC3 and MORC |
| `fig3f.{json,pdf,png}` | Fig 3F | The gene fingerprint schematic: the R fingerprint and the E and A profiles of ROP65 and ROP48, the layer distances and the co-association of 15 genes |
| `fig3f_fingerprint_R.tsv`, `fig3f_profiles_EA.tsv` | Fig 3F | The R fingerprint of ROP65 (each half, window and factor) and the E and A profiles of ROP65 and ROP48 (256 points) |
| `fig3f_genes.tsv`, `fig3f_distances.tsv`, `fig3f_summary.tsv` | Fig 3F | The 15 genes of the heatmaps and their selection, their distances and co-association, and the numbers of the panel |
| `fig4a.{json,pdf,png}` | Fig 4A | The 108 communities: on and off times of the mean expression (on an unrolled axis of two cycles, see below), the regulator markers, the hyperLOPIT enrichment block (gray) and the FA enrichment block (teal, and the budding column in olive) |
| `fig4a_timeline.tsv` | Fig 4A, timeline | One row per community, in the row order of the panel: the rise, peak and fall times in cycle hours (0 to 6 h), and the regulator markers (window, mode, factor) |
| `fig4a_heat.tsv` | Fig 4A, gray block | -log10 q of the hyperLOPIT compartment enrichment, in the row and column order of the panel |
| `fig4a_fa_enrichment_drawn.tsv` | Fig 4A, teal block and budding column | -log10 q of the FA enrichment of the drawn heatmap tiles (q < 0.05) |
| `fig4a_fa_enrichment.tsv` | Fig 4A | All 972 FA enrichment tests (k, n, K, N, fold, P, q) |
| `fig4b.{json,pdf,png}` | Fig 4B | The peak wheel (the 108 communities at their expression peak) and the eight annotation cards |
| `fig4b_cards.tsv` | Fig 4B, cards | For each card: the community, the term, the bar segments (known or new, imputed or not) and the three test flags (hyperLOPIT, GO, FA) with their q values |
| `fig4b_fa_counts.tsv` | Fig 4B, cards | All numbers of the cards and of their tests |
| `fig4b_wheel.tsv` | Fig 4B, wheel | The size and the expression peak time of each community |
| `fig4c.{json,pdf,png}`, `fig4f.*`, `fig4h.*` | Fig 4C, 4F, 4H | The regulatory detail of rea002 (ROP65), rea009 (ROP67) and rea028 (ACM1): the significant regulator tests by factor and time, and the mean expression strip |
| `fig4c_tests.tsv`, `fig4f_tests.tsv`, `fig4h_tests.tsv` | Fig 4C, 4F, 4H | The significant regulator tests (fdr < 0.05): factor, window, mode and fdr |
| `fig4c_profile.tsv`, `fig4f_profile.tsv`, `fig4h_profile.tsv` | Fig 4C, 4F, 4H | The mean expression profile of the community (257 times) |
| `fig4d.{json,pdf,png}` | Fig 4D | The neighborhood of ROP65 in rea002: the network of the 176 members, the first and second layer of neighbors, and their expression and accessibility profiles. The JSON file has the size and the settings only (matplotlib panel) |
| `fig4d_nodes.csv`, `fig4d_numbers.tsv` | Fig 4D | Each node (layer, hyperLOPIT class, position, peak times, degree), and the numbers of the panel. Same format as the original files |
| `fig5a.{json,pdf,png}`, `fig5a_edges.tsv` | Fig 5A | The regulator-similarity networks of the six 1 h blocks, with three highlighted pairs, and each pair in each block (called windows, drawn or not) |
| `supp_clustering_AB.{json,pdf,png}` | `supp_clustering` A, B | The gene fingerprint schematic of `supp_clustering` (the page uses its left part) |
| `supp_clustering_AB_fingerprint_R.tsv`, `_profiles_EA.tsv`, `_pair_distances.tsv`, `_summary.tsv` | `supp_clustering` A, B | The fingerprint of ROP65, the E and A profiles of ROP65 and ROP48, their distances per layer and fused, and the numbers of the panels |
| `supp_clustering_C.{pdf,png}`, `_distance_histograms.tsv`, `_distance_summary.tsv` | `supp_clustering` C | The distributions of d_R, d_E, d_A and the fused distance over all gene pairs (pairs per 0.02 bin, medians, means) |
| `supp_clustering_DE.{pdf,png}` and its four TSV files | `supp_clustering` D, E | The co-association block of 392 genes with their group and outcome, the support histogram by outcome, and the numbers of the ensemble clustering |
| `supp_clustering_F.{pdf,png}`, `supp_clustering_F_legend.{pdf,png}` and three TSV files | `supp_clustering` F | The mean and SD profiles of rea002 with ROP65 and ROP48, the timing descriptors, and the 176 members |
| `supp_annotator_D.{pdf,png,tsv}` | `supp_annotator` D | The composition of the community rea101 (gene equivalents of each GO term, unresolved and unavailable members) |
| `supp_annotator_E.{pdf,png,tsv}`, `supp_annotator_E_null_draws.tsv` | `supp_annotator` E | The tightness of the 108 communities against their matched null, and the 1,000 null values of rea002 |
| `supp_regulator_similarity_A.{pdf,png,tsv}` | `supp_regulator_similarity` A | Closeness against the excess over the null mean of the 146 scoreable pairs, with the 27 core pairs |
| `supp_regulator_similarity_B.{pdf,png,tsv}` | `supp_regulator_similarity` B | Closeness against the null 99th percentile of the 3,263 scoreable pair and window frames, with the 377 active calls |
| `supp_regulator_similarity_C.{pdf,png,tsv}` | `supp_regulator_similarity` C | AAF1 and AP2XI-5 in the 24 windows: closeness, null and active windows |

The plotly PNG files have 307 dpi (scale 3.2) at the print size of the panel, as the original images. The matplotlib panels have 600 dpi, and Fig 4D has 307 dpi.

## Inputs

Paths are in `data/` or in `outputs/`.

| Path | Contents | Panels |
|---|---|---|
| `communities/clusters_annotated.csv`, `regulation_long.csv.gz`, `communities_localization.csv`, `profiles_long.csv.gz` | Size and timing, regulator tests, hyperLOPIT enrichment and mean profiles of the communities | Fig 4A to 4C, 4F, 4H, `supp_clustering` F |
| `communities/members_long.csv.gz`, `unassigned_members.csv` | The members of the communities (names, descriptions), and the clustered genes without a community | Fig 3F, 4B, 4D |
| `communities/gene_localization.csv` | The hyperLOPIT call of each measured gene | Fig 4B |
| `communities/gene_support.csv` | Support and outcome of the 4,619 clustered genes | `supp_clustering` D, E |
| `communities/fingerprint_extract/` | A small extract of the distance and co-association matrices of the clustering, and of the scaled profiles (see below) | Fig 3F, `supp_clustering` |
| `communities/rea002_neighborhood/` | The members of rea002, their REA distances, and their WT expression and accessibility profiles (fixed inputs, see below) | Fig 4D |
| `consensus/front_rea__cons50/` | The consensus network, its gene clustering, and the GO enrichment of the communities | Fig 3E, 3F, 4B, 4C, 4F, 4H, `supp_clustering` |
| `annotation/` | The Functional Annotator outputs (variant "final"): gene-level calls, BUD calls, compositions, tightness, catalog and GO closure | Fig 4B, `supp_annotator` |
| `annotation/tightness_null_draws/` | The 1,000 null tightness values of rea002 (a fixed input) | `supp_annotator` E |
| `coregulation/` | The regulator-similarity outputs of the Functional Annotator Suite (variant "final") | Fig 3E, Fig 5A, `supp_regulator_similarity` |
| `cnr/` | The CUT&RUN peak-calling QC and peak-gene tables (the node order of the circles) | Fig 3E, Fig 5A |
| `common/gene_sets.tsv` | The curated budding set BUD | Fig 4B |
| `outputs/17e_tables_annotation/community_compositions_fa_enrichment.tsv` | The FA enrichment of the communities (stage 17e) | Fig 4A |

Only `verify.py` reads the panel data of the original builds in `reference/figures/` (`fig5/`, `fig3/` and one folder per supplementary figure item). It also reads the published table `reference/gene_communities.xlsx`, and `outputs/17d_tables_communities/gene_communities_per_community.tsv` when stage 17d has run, to check `fig4a_timeline.tsv`. The folder and file names are those of the original builds, before the figures were renumbered.

## Method

The panels are those of the original figure code. Each module of this folder keeps the code of the build that made the placed panel. The drawing code and the calculations are unchanged.

1. Fig 4A. The rows are the 108 communities, ordered by the rise time of the mean expression and cut at the 6 h to 0 h seam. The time axis is unrolled over two cycles: it runs from 3 to 15 h, with the ticks 3, 0, 3, 0, 3. The axis shows one full cycle (6 to 12 h on the axis) with half a cycle on each side. A cycle hour t is drawn at t + 6 k, for a whole number k. `fig4a_timeline.tsv` gives the times in cycle hours (0 to 6 h), one row per community. A regulator marker shows a window in which at least 70% of the significant regulator tests of the community (fdr < 1e-10) have the same mode. The gray block shows the hyperLOPIT compartments with q < 0.05 (one-sided hypergeometric test against the 4,713 network genes, BH over the 108 x 17 tests). These tests count a hyperLOPIT call at a probability of at least 0.5. The teal block and the budding column show the enrichment of the FA calls: k members with the term among their calls, of n members, against K of the 4,619 analysis genes. P = P(X >= k) (hypergeometric), BH over the 108 x 9 = 972 tests.
2. Fig 4B. The wheel places each community at its expression peak time. Each card counts the members with the card term among their FA calls (the term or a GO descendant, or a BUD call for rea028), and splits them by curated annotation (known or new). The three squares show the hyperLOPIT, GO and FA tests (filled: q < 0.05). The hyperLOPIT square is the compartment test of item 1 (calls at a probability of at least 0.5). The stage also counts the hyperLOPIT calls of the members of each card at a probability of at least 0.99 (`gene_localization.csv`). The cards do not show these counts. The FA test of the cards uses the 7 card terms of the 108 communities (756 tests).
3. Fig 4C, 4F, 4H. Each dot is a significant regulator test of the community (fdr < 0.05), by factor and window. The header gives the top GO or hyperLOPIT term.
4. Fig 4D. Each of the 176 members of rea002 is linked to its 4 nearest members by REA distance. The layout is a spring layout (networkx, seed 7, k = 0.18, 300 iterations) with a fisheye around ROP65. The first layer is the genes linked to ROP65, the second layer the genes linked to a first-layer gene. The fill of a node is its hyperLOPIT class from the fixed input `ml002_nodes.csv`: a call at a probability of at least 0.99, no call (below 0.99) or not detected.
5. Fig 3F and `supp_clustering`. The per-layer distances, the fused distance and the co-association of the consensus clustering, for the genes that the panels show. The co-association block of `supp_clustering` D is the consensus group of ROP65.
6. Fig 3E, Fig 5A and `supp_regulator_similarity`. A fingerprint value is sign(w) x sqrt(|w|) of the edge weight w. The closeness of two factors is 1 - theta / 90 degrees, with theta the angle between their fingerprints. A window is called (active) when the closeness is at or above the null 99th percentile, at or above 0.30, at least 0.10 above the null mean, and at least 0.02 above the support trend. An edge of a Fig 5A circle joins two factors of the similarity family that are called in at least 2 of the 4 windows of the block. The circle of Fig 3E is the 1 to 2 h block of Fig 5A, with HDAC3 and MORC as the only colored pair. Fig 3E picks its window by a rule: the called window with the largest excess closeness over the null mean.

## Notes for readers

- The images use the font Arial. When Arial is not installed, the panels use Liberation Sans or DejaVu Sans. `run.py` prints the font that it uses.
- The panels are those that the manuscript version 8 places.
- Fig 3F has three text labels that point to other figures: "Fig. 3E" (the cube), "Fig. 4C–E" and "Fig. 4E" (the community figure). They are the references of version 8. The stage draws the text of the placed image.
- Fig 5A of version 8 is a later layout of the same circles: a title, a key and the window calls of the three pairs, 180 mm wide. This stage draws the strip of the six circles. The edges, colors and highlighted pairs are the same.
- The full distance and co-association matrices of the clustering (4,619 x 4,619 genes, about 400 MB) are not in the repository. `data/communities/fingerprint_extract/` holds the parts that the panels show, the support of all genes, and the pair counts per bin of the distance histograms of `supp_clustering` C (the histograms need all 10.7 million gene pairs). Its `manifest.json` gives the sha256 of the sources and the results of the checks that need the full matrices.
- Fig 4D reads fixed inputs: the hyperLOPIT classes, the REA distances and the WT profiles of the 176 members of rea002. A collaborating team (the team of Fig 7) made these tables for a talk, from the gene communities and the WT profiles of this paper. The layout of the network is computed again here, and its positions are identical to those of the published panel.
- The 1,000 null tightness values of rea002 (`supp_annotator` E) are a fixed input. They come from the null of the Functional Annotator Suite, with its own random stream. `verify.py` compares their mean and SD with the stored null summary.
- `supp_annotator` A, B and C are drawn schematics. Their example values come from a rerun of the Functional Annotator Suite that is not in this repository.
