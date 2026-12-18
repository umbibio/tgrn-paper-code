# Stages

Each stage rebuilds one group of paper items from the data and checks the result. This page lists the ready stages. To find the stage of a figure or a table of the paper, see [Paper items](../README.md#paper-items) in the README.

Every stage folder has these files:

- `README.md`: what the stage makes, how to run it, what to expect and what each output is.
- `run.py`: builds the results in `outputs/<folder>/`.
- `verify.py`: compares the results with the published values. It prints `PASS` when they match.
- `NOTES.md`: notes for maintainers (not needed to use the stage).

Run `run.py` and then `verify.py`, with `uv run python stages/<folder>/run.py`. Some stages read the results of other stages. The README of each stage says which. The loop in the [README](../README.md#run-all-stages) runs all stages in a working order.

## Ready stages

| Stage | Paper item | Time of `run.py` | Needs |
|---|---|---|---|
| [`05_pooled_de`](05_pooled_de/README.md) | The 42 pooled DE tables of the 21 knockdowns | 70 minutes | core, scrna, R |
| [`11_pareto_front`](11_pareto_front/README.md) | Table `rea_pareto_front` and the source data of Fig 3C | 1 second | core |
| [`17a_tables_bundled`](17a_tables_bundled/README.md) | Tables `de_windows`, `pooled_de_files`, `de_summary`, `consensus_edges` and `binding_response` | 30 seconds | core |
| [`17b_tables_cutrun`](17b_tables_cutrun/README.md) | Tables `cutrun_samples`, `cutrun_not_selected` and `cutrun_selection_check` | 1 second | core |
| [`17c_tables_scrna`](17c_tables_scrna/README.md) | Tables `scrna_qc_summary`, `scrna_filter_parameters` and `per_cell_tables` | 2 minutes | core |
| [`17d_tables_communities`](17d_tables_communities/README.md) | Tables `consensus_sensitivity`, `gene_communities`, `community_go`, `community_hyperlopit`, `community_regulators` and `budding_gene_set` | 5 seconds | core, stage 18a |
| [`17e_tables_annotation`](17e_tables_annotation/README.md) | Tables `annotator_calls`, `community_compositions` and `community_summaries` | 10 seconds | core |
| [`17f_tables_curated`](17f_tables_curated/README.md) | Tables `software_versions`, `pf_stage_markers` and `sequencing_accessions` | 10 seconds | core, stages 11 and 17a to 17e |
| [`18a_seminar_grn_caches`](18a_seminar_grn_caches/README.md) | Source data of the panels of `supp_cutrun_edges` and `supp_sweep_consensus` on network construction, parameter sweep, Pareto front and consensus network | 1 minute | core, stage 11 |
| [`18b_de_perseed_ap2xii8`](18b_de_perseed_ap2xii8/README.md) | Source data of the panels of `supp_window_de` on time-course DE (per-seed DE of AP2XII-8) | 4.6 minutes | core, scrna, R |
| [`18c_figure_panels_main`](18c_figure_panels_main/README.md) | Fig 1G, 1H, 2A, 2B, 3C and 3D: the panels and their plotted values | 5 minutes | core, stage 11, Chrome |
| [`18d_figure_panels_methods`](18d_figure_panels_methods/README.md) | Supplementary figures `supp_window_de`, `supp_cutrun_edges` and `supp_sweep_consensus`: the data panels and their plotted values | 20 seconds | core, stages 11, 17b and 18a |
| [`18e_figure_panels_communities`](18e_figure_panels_communities/README.md) | Fig 3E, 3F, 4A to 4D, 4F, 4H and 5A, and the supplementary figures `supp_clustering`, `supp_annotator` (D, E) and `supp_regulator_similarity`: the data panels and their plotted values | 30 seconds | core, stage 17e, Chrome |
| [`18f_figure_panels_cutrun`](18f_figure_panels_cutrun/README.md) | Fig 3A and the CUT&RUN peaks and target genes per factor (not placed in the manuscript version 8): the data panels and their plotted values | 10 seconds | core, Chrome |
| [`18g_figure_panels_profiles`](18g_figure_panels_profiles/README.md) | Fig 1A, 1B and the UMAP elements of Fig 1F: the panels and their plotted values | 30 seconds | core, Chrome |
| [`18h_figure_panels_scrna`](18h_figure_panels_scrna/README.md) | Supplementary figures `supp_scrna_qc`, `supp_clock`, `supp_density` and `supp_profiles`: the data panels and their plotted values | 35 seconds | core, stage 17c, Chrome |

The word "seminar" in the folder name of stage 18a is historical: the files were first made for a seminar. It has no other meaning.

## Planned

The stages start from the outputs of these analysis steps. The steps do not run again in this repository yet. The plan can change.

- The wild-type cell-cycle clock and the periodic genes.
- The transfer of time to the knockdowns, the shared embedding and the expression profiles.
- Single-cell ATAC processing.
- CUT&RUN processing and peak-gene assignment.
- The network parameter grid.
- Consensus networks, consensus clustering and gene communities.
- GO enrichment, functional annotation and gene-community compositions.
- Regulator similarity and the integrated network.
- The GO recall data of the parameter sweep, for panels C and D of `supp_sweep_consensus` (the GO recall example).
