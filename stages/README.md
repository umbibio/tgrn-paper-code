# Stages

This page lists the stages and the layout. Stages 05, 11, 17a, 17b, 17c, 18a and 18b are ready. The other stages are planned, and the plan can change.

## Layout

- `stages/NN_name/` contains the code of one stage. `NN` is the stage number in the table below. A letter after the number marks a part of a stage, for example `18a`.
- Each stage reads only from `data/` and from `outputs/` of earlier stages.
- Each stage writes its results to `outputs/NN_name/`.
- `src/tgrn_paper/` contains code that more than one stage uses. `src/tgrn_paper/NOTICE` gives the origin of the code that comes from other projects.
- `src/tgrn_paper/vendor/dynamicTreeCut/` is reserved for the vendored Python port of dynamicTreeCut. It comes in with stage 12, together with its license.

## Stages

"Rerun" means that the stage runs again from its inputs. "Rerun and compare" means that the stage runs again and compares its results with the stored outputs of the original run. The bundle contains these stored outputs. "Start point" means that the stage cannot run again. The bundle then contains its outputs, and later stages start from them.

| No. | Stage | Plan | Bundled inputs or start point |
|---|---|---|---|
| 01 | scRNA-seq processing and quality control | Start point. Stage 17c rebuilds the quality control tables | Filtered expression matrices, doublet calls, alignment metrics, processing summaries |
| 02 | Wild-type clock and periodic genes | Rerun | Wild-type cell metadata, cell cycle phase markers |
| 03 | Knockdown time transfer | Start point | Per-cell time annotations |
| 04 | Shared scVI embedding and deviation | Start point | Per-cell shared embedding |
| 05 | Pooled differential expression and time windows | Ready. Rerun and compare against the 42 delivered tables (21 factors, time and bulk). Needs R with limma and edgeR. About 70 minutes. See `05_pooled_de/README.md` | Filtered scRNA-seq objects and annotations of RH and the 21 knockdowns, delivered pooled DE tables |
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
| 17a | Supplementary tables from the bundled files: `de_windows`, `pooled_de_files`, `de_summary`, `consensus_edges` and `binding_response` | Ready. Rerun and compare against the published workbooks. Reads the run records of stage 05. See `17a_tables_bundled/README.md` | Pooled DE tables, CUT&RUN targets, promoter windows, consensus network and support, SRA accessions |
| 17b | CUT&RUN library tables: `cutrun_samples`, `cutrun_not_selected` and `cutrun_selection_check` | Ready. Rerun and compare against the published workbooks and TSV files. The decisions of the authors are small tables in the stage folder. See `17b_tables_cutrun/README.md` | Peak-calling QC files, library metadata, network map, FASTQ header listing, FastQC reports, SRA accessions |
| 17c | scRNA-seq QC tables: `scrna_qc_summary`, `scrna_filter_parameters` and `per_cell_tables` | Ready. Rerun and compare against the published workbooks and TSV files. The decisions of the authors are small tables in the stage folder. See `17c_tables_scrna/README.md` | Filtered scRNA-seq objects, doublet calls, annotations, UMAP coordinates, Cell Ranger metrics, BAM-QC tables, raw matrix headers, processing and re-run summaries, SRA accessions |
| 18 | Figure panels | Rerun | Outputs of the earlier stages, small figure inputs |
| 18a | Network caches of the SM6 and SM7 panels | Ready. Rerun and compare. The GO recall caches of SM7 are not in it yet. See `18a_seminar_grn_caches/README.md` | Grid and consensus networks, cluster labels, CUT&RUN and DE tables |
| 18b | Per-seed DE of AP2XII-8 (SM5 panels) | Ready. Rerun and compare. Needs R with limma and edgeR. See `18b_de_perseed_ap2xii8/README.md` | Filtered scRNA-seq objects and annotations of RH and AP2XII-8, delivered DE table |
| 19 | *P. falciparum* stage marker table | Rerun | Stage marker list |
