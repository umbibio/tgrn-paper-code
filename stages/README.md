# Stages

This page lists the stages and the layout. Stage 11 is ready. The other stages are planned, and the plan can change.

## Layout

- `stages/NN_name/` contains the code of one stage. `NN` is the stage number in the table below.
- Each stage reads only from `data/` and from `outputs/` of earlier stages.
- Each stage writes its results to `outputs/NN_name/`.
- `src/tgrn_paper/` contains code that more than one stage uses.
- `src/tgrn_paper/vendor/dynamicTreeCut/` is reserved for the vendored Python port of dynamicTreeCut. It comes in with stage 12, together with its license.

## Stages

"Rerun" means that the stage runs again from its inputs. "Rerun and compare" means that the stage runs again and compares its results with the stored outputs of the original run. The bundle contains these stored outputs. "Start point" means that the stage cannot run again. The bundle then contains its outputs, and later stages start from them.

| No. | Stage | Plan | Bundled inputs or start point |
|---|---|---|---|
| 01 | scRNA-seq processing and quality control | Start point. The quality control tables are rebuilt | Filtered expression matrices, doublet calls, alignment metrics, processing summaries |
| 02 | Wild-type clock and periodic genes | Rerun | Wild-type cell metadata, cell cycle phase markers |
| 03 | Knockdown time transfer | Start point | Per-cell time annotations |
| 04 | Shared scVI embedding and deviation | Start point | Per-cell shared embedding |
| 05 | Pooled differential expression and time windows | Rerun and compare against the stored outputs | Pooled differential expression tables |
| 06 | scATAC processing and accessibility profiles | Start point | Accessibility profiles, annotated scATAC object |
| 07 | Expression profiles | Start point | Expression profiles |
| 08 | CUT&RUN processing and peak calls | Start point | Peak calls, coverage matrices |
| 09 | CUT&RUN selection and peak-gene assignment | Rerun | Peak calls, TSS windows, sample tables |
| 10 | Network parameter grid | Start point. A small subset of the grid runs again here and is compared with the stored outputs. The other runs are taken as stored | Score tables and run records of the grid |
| 11 | Pareto front | Ready. Rerun for the REA front. The other front lists are inputs. See `11_pareto_front/README.md` | Score tables, front lists |
| 12 | Consensus networks and consensus clustering | Rerun and compare against the stored outputs | Consensus runs |
| 13 | GO enrichment | Rerun and compare against the stored outputs | GO ontology, gene annotation, gene sets |
| 14 | Gene communities | Rerun and compare against the stored outputs | Consensus run, profiles, localization data |
| 15 | Functional annotation, compositions and tightness | Rerun in part | Functional annotation outputs |
| 16 | Regulator similarity and integrated network | Start point | Regulator similarity tables |
| 17 | Supplementary tables | Rerun | Outputs of the earlier stages |
| 18 | Figure panels | Rerun | Outputs of the earlier stages, small figure inputs |
| 19 | *P. falciparum* stage marker table | Rerun | Stage marker list |
