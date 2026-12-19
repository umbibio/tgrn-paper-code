# Notes for maintainers

This page is for people who change the repository. It covers the folder rules, the input parts and bundles, the release steps and the plan for the remaining stages. Readers who only use the repository need the [README](../README.md).

## Documentation rules

- Reader documents are `README.md`, `stages/README.md`, `stages/*/README.md` and `docs/DATA.md`. They tell a reader what to do. They name tables by key and title, never by table number. They do not hold build history.
- Notes for maintainers go to `stages/<folder>/NOTES.md` and to this page. These are verification history, tolerances, byte-identity checks, the layout of the workbooks, library-version differences, the origin of the code and the differences from the original procedure.
- Cite only https://github.com/umbibio/tgrn-paper-code in public text.

## Folder rules

- `stages/NN_name/` contains the code of one stage. A letter after the number marks a part of a stage, for example `18a`.
- Each stage reads only from `data/` and from `outputs/` of earlier stages. Stages 18a and 18c read an output of stage 11. Stage 17d reads an output of stage 18a. Stage 18d reads outputs of stages 11, 17b and 18a. Stage 18e reads an output of stage 17e. Stages 18f and 18g read only `data/`. Stage 18h reads outputs of stage 17c. Stage 17f reads the TSV files of stages 11 and 17a to 17e.
- Each stage writes its results to `outputs/NN_name/`.
- `src/tgrn_paper/` contains code that more than one stage uses. `src/tgrn_paper/NOTICE` gives the origin of the code that comes from other projects.
- Git ignores `data/` (except the manifests and the example provenance table), `outputs/`, `bundles/` and `.env`.

## Input parts

The inputs are in two parts. Each part has its own manifest and its own bundle. The id of a part changes only when the files of that part change.

| Part | Required | Contents | Files | Size |
|---|---|---|---|---|
| `core` | yes | All the inputs except the combined scRNA-seq object | 775 | 1.41 GB |
| `scrna` | no | The combined scRNA-seq object of the 22 filtered libraries, `data/scrna/tgrn_scrna.h5ad` | 1 | 0.26 GB |

Stages and parts:

| Stage | core | scrna |
|---|---|---|
| 05 | yes | yes |
| 11 | yes | no |
| 17a | yes | no |
| 17b | yes | no |
| 17c | yes | no. When the scrna part is in `data/`, the stage also checks its extract of the filtered objects against `tgrn_scrna.h5ad` |
| 17d | yes | no |
| 17e | yes | no |
| 17f | yes | no |
| 18a | yes | no |
| 18b | yes | yes |
| 18c | yes | no |
| 18d | yes | no |
| 18e | yes | no |
| 18f | yes | no |
| 18g | yes | no. When the scrna part is in `data/`, `extract_inputs.py --check` also checks the UMAP input of Fig 1F against the stored UMAP in `tgrn_scrna.h5ad` |
| 18h | yes | no. When the scrna part is in `data/`, `verify.py` also compares the UMI counts of `supp_profiles` B and D with the WT counts in `tgrn_scrna.h5ad`, and `extract_scrna_qc.py --check` compares q with its `obs` |

The test of a stage is skipped when a part that the stage needs is not in `data/`. The skip message names the bundle, for example "needs the scrna bundle".

## Files

| File | Tracked | Contents |
|---|---|---|
| `data/INPUTS_MANIFEST.<part>.tsv` | yes | One row for each input of the part: `path`, `size`, `sha256`. The rows are sorted by path. A path is in one part only |
| `data/PROVENANCE.local.tsv` | no | One row for each input: `path`, `part`, `source`, `note`. The `part` column gives the part of the input. The `source` column gives the absolute path of the source file on this computer |
| `data/PROVENANCE.example.tsv` | yes | An example of the provenance table with placeholder paths |
| `data/BUNDLE.<part>.json` | no | Written by `deploy`. It records the part, id, date, commit and size of the bundle |

Each input path starts with `data/`. The path is relative to the root of the repository.

## Bundle format and id

The bundle of a part is a gzip-compressed tar file with the name `tgrn-paper-code-data-<part>-<id>.tar.gz`. The id is the first 8 hex digits of the sha256 of `data/INPUTS_MANIFEST.<part>.tsv`. The same part and id always mean the same files. Thus each commit names the bundles that it needs. Print the ids and the bundle names with `python3 scripts/inputs.py id`.

Current bundles: core `7f627519` (1,277,635,150 bytes, 1.28 GB), scrna `bb601333` (226,400,475 bytes, 0.23 GB). Both were packed on 2026-12-18. The last packed core bundle was `296e2223` (1.16 GB). The last packed scrna bundle was `54c3018f` (2.07 GB), with the 22 filtered objects in place of `tgrn_scrna.h5ad`.

The members of the bundle are in this order:

1. `data/INPUTS_MANIFEST.<part>.tsv`
2. `data/BUNDLE.<part>.json`
3. Each input of the part at its path in the repository

Thus `tar -xzf` in the root of the repository also puts each file in place, but it does not verify the files. Use `deploy` to verify them.

## Link the sources (developers)

Developers who have the source files on their computer can use hard links. A hard link uses no more disk space.

1. Copy `data/PROVENANCE.example.tsv` to `data/PROVENANCE.local.tsv`.
2. In `data/PROVENANCE.local.tsv`, set the `source` column to the path of each source file.
3. Make the links:

   ```bash
   python3 scripts/inputs.py link
   ```

The command checks the size and sha256 of each source. Then it makes a hard link in `data/` to each source. If a source is on a different file system, the command copies the file. It reports each copy.

Do not change a file in `data/` in place. A change to a hard link also changes the source file.

Run `link` on a normal shell of the computer that has the sources. Do not run it in a sandbox or a container that mounts `data/` or the sources from another file system. There a hard link is not possible, so the command copies each file. The copies use disk space, and `link` reports them as "copied, not linked (cross-device)". To get hard links, run `link` again outside the sandbox. A source file that another user owns can also fail to link when the system protects hard links (`fs.protected_hardlinks`).

## Add or change an input

1. Add or change the row of the input in `data/PROVENANCE.local.tsv`. Set the part in the `part` column.
2. Write the manifests:

   ```bash
   python3 scripts/inputs.py manifest
   ```

   This command calculates the sha256 only for new sources and for sources with a new size. To calculate the sha256 of all sources again, add `--rehash`. To write the manifest of one part only, give the part, for example `manifest core`.

3. Fill `data/` with hard links: `python3 scripts/inputs.py link`.
4. Commit the manifests that changed. Also commit `data/PROVENANCE.example.tsv` if you added an input.
5. Make the bundles:

   ```bash
   python3 scripts/inputs.py pack
   ```

   The command writes the bundle of each part to `bundles/`. To make the bundle of one part only, give the part, for example `pack core`. To write the bundles to a different folder, add `--out DIR`. If a bundle is already there, the command does not write it again. To write it again, add `--force`.

The `pack` command reads each source one time. It writes the source into the bundle and calculates its sha256 at the same time. It makes no temporary copy. If a sha256 is different from the manifest, the command deletes the partial bundle and stops.

## Inputs that this repository makes

These inputs come from this repository. In the provenance table, the source of these files is the file in `data/` itself.

- `data/de/pooled20_runs/`: the 21 run records of stage 05 (`<stem>.run.json`, from the run of 2026-11-10). Stage 17a reads them, so stage 17a does not need a run of stage 05. When `outputs/05_pooled_de/` contains run records, the check of stage 17a compares them with the bundled records. To replace the bundled records, copy the files from `outputs/05_pooled_de/`. Do not make hard links, because stage 05 writes into its run records.
- `data/scrna/tgrn_scrna.h5ad` (scrna part): the combined scRNA-seq object. `scripts/build_scrna_h5ad.py` builds it from the 22 filtered objects `<library>.filtered10.h5ad` and the per-cell files of the core part (doublet calls, annotations, embedding, UMAPs). The filtered objects are not in a part. Give their folder with `--h5ad DIR` (on the lab computer, the folder `sc-rna-seq/h5ad/` of the data workspace). To build the file and to check it, run:

  ```bash
  uv run python scripts/build_scrna_h5ad.py --h5ad DIR
  uv run python scripts/build_scrna_h5ad.py --check --h5ad DIR
  ```

  The build takes about 30 seconds and 0.9 GB of memory. It writes the same bytes for the same inputs: h5py writes no time stamps, and the build date is the constant `BUILD_DATE` of the script. `--check` compares the file with the per-cell files of the core part, and with the 22 filtered objects: the counts of each cell and gene, the `obs` columns, the `var` tables and the stored UMAP. It also makes the layers `counts_log1p` and `counts_normt_log1p_scale` (and `X`) of each filtered object again with the recipe of `docs/DATA.md` and compares them bit for bit. The check takes about 25 seconds and 1.1 GB. Without `--h5ad`, it checks the file against the core part only. After a change of the file, write the manifests and make the scrna bundle again. A change of a per-cell file of the core part also needs a new build (the check reports it).

  Stages 05 and 18b read the counts of a library with `tgrn_paper.scrna.library_counts()`. It returns the cells and genes of the filtered object of the library, as the float32 CSC counts layer of that object. `--check` shows that the arrays are identical to the counts layer.

- `data/scrna/h5ad_extract/`: the extract of the 22 filtered objects. Stage 17c reads it, so stage 17c does not need the scrna part. The script reads the filtered objects from `tgrn_scrna.h5ad`. To make the extract again, deploy or link the scrna part, then run:

  ```bash
  uv run python stages/17c_tables_scrna/extract_h5ad.py
  ```

  The script writes the same bytes for the same objects. When the filtered objects are in `data/`, stage 17c checks that the extract agrees with them exactly.

- `data/sra/sra_accessions_PRJNA1573244.tsv`: a cleaned copy of the accession list of the SRA deposit. Its `#` preamble was rewritten for readers (BioProject, release note, column meanings, the two runs of PRJNA1002574). The data rows are byte-identical to the deposit list. Stages 17a, 17b and 17c skip the `#` lines, and their outputs did not change. Do not make a hard link to the deposit list, because its preamble holds internal notes.

- `data/communities/fingerprint_extract/`: the extract of the clustering matrices of Fig 3F and `supp_clustering` (stage 18e). The full matrices (`supp/_cache/sm8` of the figure workspace, 408 MB, from `supp/scripts/sm8_rerun_consensus_clustering.py`) are not bundled. To make the extract again and to check it, run:

  ```bash
  uv run python stages/18e_figure_panels_communities/extract_sm8.py --cache DIR --profiles DIR
  uv run python stages/18e_figure_panels_communities/extract_sm8.py --cache DIR --profiles DIR --check
  ```

  `genes.txt` is a copy of the cache file. The other files are made by the script.

- `data/profiles/`: the extract of the expression profiles of Fig 1B (the rows of the 25 factor genes of `rnaexpr_scaled_v2.csv.gz`, byte for byte, and `manifest.json`). The full table (15.6 MB) is not bundled. To make the extract again and to check it, run:

  ```bash
  uv run python stages/18g_figure_panels_profiles/extract_inputs.py --profiles DIR
  uv run python stages/18g_figure_panels_profiles/extract_inputs.py --check --profiles DIR
  ```

  DIR holds `rnaexpr_scaled_v2.csv.gz`. The script writes the same bytes each time. `--check` also checks the UMAP input of Fig 1F (`data/scrna/umap/fig1f/`, a byte copy of the cache of the figure build) against the annotations and, when the scrna part is in `data/`, against the filtered objects.

- `data/supp_figures/`: the fixed inputs of the four figures of stage 18h. Three scripts make the extracts and write a `manifest.json` (sources, sizes and sha256). The other files are copies of tables of the figure workspace. To make the extracts again and to check them, run:

  ```bash
  uv run python stages/18h_figure_panels_scrna/extract_scrna_qc.py --nb00 DIR
  uv run python stages/18h_figure_panels_scrna/extract_scrna_qc.py --check --nb00 DIR
  uv run python stages/18h_figure_panels_scrna/extract_clock.py --figures DIR --scrna-csv DIR
  uv run python stages/18h_figure_panels_scrna/extract_clock.py --check --figures DIR --scrna-csv DIR
  uv run python stages/18h_figure_panels_scrna/extract_profiles.py --hunter DIR --figures DIR --profiles DIR
  uv run python stages/18h_figure_panels_scrna/extract_profiles.py --check --hunter DIR --figures DIR --profiles DIR
  ```

  The stage [NOTES](../stages/18h_figure_panels_scrna/NOTES.md) give the source folders. Without the source folders, `--check` compares the files with their manifest and with the bundled data.

- `data/reference/figures/gene-fingerprint-schematic/gene-fingerprint-schematic.regenerated.json`: the figure JSON of the item, made on 2026-12-17 with the original script and environment (the item build wrote no JSON).

After a change to one of these inputs, write the manifests and make the core bundle again.

Three inputs of the core part are copies, not hard links: `data/common/gene_sets.tsv` (the curated gene sets of stage 17d), and `data/profiles/rnaexpr_scaled_v2.csv.gz` and `data/profiles/chraccs_scaled_v2.csv.gz` (stage 18h). Their sources belong to another user, so the system does not allow a hard link (protected_hardlinks). The source in the provenance table is the file in `data/` itself. To replace one, copy the source file to its path in `data/`, then write the manifests.

## Release steps (Zenodo)

1. Check that `python3 scripts/inputs.py check` passes and that the manifests are committed.
2. Make the bundles with `python3 scripts/inputs.py pack`. Then, in the bundle table of `README.md`, set the bundle names (`python3 scripts/inputs.py id`) and the download sizes. If the table has a note that the bundles are not packed yet, delete it.
3. Upload the bundle of each part to the Zenodo record of the repository. When the id of a part does not change, do not upload its bundle again.
4. At acceptance, publish Zenodo record 25420754 (DOI 10.5281/zenodo.25420754). Then set `TGRN_PAPER_DATA_URL` in `.env.example` to `https://zenodo.org/records/25420754/files`.
5. Create GitHub release `v1.0.0`. The Zenodo GitHub integration reads `.zenodo.json` and mints the code DOI.
6. Add the code DOI to `README.md` ("Cite and license") and to `CITATION.cff`. When the paper has a DOI or a preprint DOI, replace "Citation: to be added" in `README.md` and the `message` in `CITATION.cff`.
7. When the table numbering of the manuscript changes, change `stages/17f_tables_curated/decisions/table_numbers.tsv` and the reference workbook of `sequencing_accessions`. That table prints table numbers in its Tables column.
8. In a clean checkout, run `deploy` and `check`, then the stages that need only the core part.
9. Run `uv run python scripts/table_index.py --check`. If a table was added or its title changed, edit `TITLES` in the script and run it with `--write`.
10. At publication, replace "version 8" of the manuscript with the published version, and check that the panel letters still hold. The reader text names version 8 in these places (find them with `git grep -n "version 8"`):
   - `README.md`, Main figures: "The panel letters follow version 8 of the manuscript."
   - `stages/README.md`, the row of stage 18f.
   - `stages/18e_figure_panels_communities/README.md`: the panel names (under the figure table) and three notes for readers.
   - `stages/18f_figure_panels_cutrun/README.md`: the panel table and the panel letters.
   - `stages/18g_figure_panels_profiles/README.md`: the panel letters.
   - This page, Roadmap, the row of stage 18f ("not placed in v8"), and the docstring of `stages/18f_figure_panels_cutrun/run.py`.

   The NOTES files and the docstrings of the copied figure code name "v8" as history. Leave them.

## How `deploy` works

The arguments of `deploy` are parts or bundle files:

- With no argument, the command deploys each bundle that is in `bundles/`. If the core bundle is not in `bundles/` and a base URL is set, the command downloads it. The command does not download an optional part.
- A part, for example `deploy scrna`, deploys the bundle of the part from `bundles/`. If the bundle is not there, the command downloads it from the base URL.
- A bundle file, for example `deploy path/to/tgrn-paper-code-data-scrna-<id>.tar.gz`, deploys that file. The first member of the bundle tells its part.

The base URL comes from `--url`, from the environment or from `.env` (`TGRN_PAPER_DATA_URL`). The command downloads `<base URL>/tgrn-paper-code-data-<part>-<id>.tar.gz`.

The command reads each bundle as a stream. It does not keep a copy of the archive on disk. It first compares the manifest in the bundle with the manifest of the part in the commit. It then writes each input to a temporary `.part` file and verifies its size and sha256. When all inputs of all the bundles are correct, it renames the `.part` files into place. If one input is missing or incorrect, it deletes all the `.part` files and changes nothing.

The command never writes into an existing file in `data/`. It replaces the file. Thus a hard link from `link` never changes its source.

## How `check` works

The `check` command verifies each part against its manifest. Give a part to verify only that part. Add `--quick` to compare only the file sizes. If no file of a part is in `data/`, the command reports the part as missing. For the optional scrna part, this is not an error. If only some files of a part are in `data/`, or a file is incorrect, the command reports each problem and fails.

## Roadmap

"Rerun" means that the stage runs again from its inputs. "Rerun and compare" means that the stage runs again and compares its results with the stored outputs. The bundle contains these stored outputs. "Start point" means that the stage cannot run again. The bundle then contains its outputs, and later stages start from them. The plan can change.

| No. | Stage | Plan | Bundled inputs or start point |
|---|---|---|---|
| 01 | scRNA-seq processing and quality control | Start point. Stage 17c rebuilds the quality control tables | Filtered expression matrices, doublet calls, alignment metrics, processing summaries |
| 02 | Wild-type clock and periodic genes | Rerun | Wild-type cell metadata, cell cycle phase markers |
| 03 | Knockdown time transfer | Start point | Per-cell time annotations |
| 04 | Shared scVI embedding and deviation | Start point | Per-cell shared embedding |
| 05 | Pooled differential expression and time windows | Ready. Rerun and compare against the 42 published tables | Counts of RH and the 21 knockdowns (combined scRNA-seq object), annotations, published pooled DE tables |
| 06 | scATAC processing and accessibility profiles | Start point | Accessibility profiles, annotated scATAC object |
| 07 | Expression profiles | Start point | Expression profiles |
| 08 | CUT&RUN processing and peak calls | Start point | Peak calls, coverage matrices |
| 09 | CUT&RUN selection and peak-gene assignment | Rerun | Peak calls, TSS windows, sample tables |
| 10 | Network parameter grid | Start point. A small subset of the grid runs again here and is compared with the stored outputs. The other runs are taken as stored | Score tables and run records of the grid |
| 11 | Pareto front | Ready. Rerun for the REA front. The other front lists will be inputs. `data/fronts/` holds only `front_rea.txt` now | Score tables, front lists |
| 12 | Consensus networks and consensus clustering | Rerun and compare against the stored outputs. This stage will bring in a Python port of dynamicTreeCut with its license. The path `src/tgrn_paper/vendor/dynamicTreeCut/` is reserved for it | Consensus runs |
| 13 | GO enrichment | Rerun and compare against the stored outputs | GO ontology, gene annotation, gene sets |
| 14 | Gene communities | Rerun and compare against the stored outputs | Consensus run, profiles, localization data |
| 15 | Functional annotation, compositions and tightness | Rerun in part | Functional annotation outputs |
| 16 | Regulator similarity and integrated network | Start point | Regulator similarity tables |
| 17 | Supplementary tables | Rerun | Outputs of the earlier stages |
| 17a | Supplementary tables from the bundled files | Ready. Rerun and compare against the published workbooks. Reads the bundled run records of stage 05 | Pooled DE tables, run records, CUT&RUN targets, promoter windows, consensus network and support, SRA accessions |
| 17b | CUT&RUN library tables | Ready. Rerun and compare against the published workbooks and TSV files | Peak-calling QC files, library metadata, network map, FASTQ header listing, FastQC reports, SRA accessions |
| 17c | scRNA-seq QC tables | Ready. Rerun and compare against the published workbooks and TSV files | Extract of the filtered objects, doublet calls, annotations, UMAP coordinates, Cell Ranger metrics, BAM-QC tables, raw matrix headers, processing and re-run summaries, SRA accessions |
| 17d | Consensus and community tables | Ready. Rerun and compare against the published workbooks. Reads the support curve of stage 18a | Front lists, support tables of the five fronts, clusterings of the 15 consensus networks, GO, hyperLOPIT and regulator tests, community values, gene support, curated gene sets |
| 17e | Functional annotation tables | Ready. Rerun and compare against the published workbooks. Calculates the FA enrichment again from the calls | Outputs of the FA Suite (variant "final"): calls, gene-level calls, functional states, compositions, tightness summaries and null summaries, run settings, GO ancestor closure. Labels, clusters and GO tests of stage 17d |
| 17f | Tables from curated and external inputs | Ready. Rerun and compare against the published workbooks. Reads the TSV files of stages 11 and 17a to 17e | Software table of the manuscript and *P. falciparum* stage-marker list (fixed inputs, no upstream analysis), SRA accessions |
| 18 | Figure panels | Rerun | Outputs of the earlier stages, small figure inputs |
| 18a | Source data of the network-construction and sweep panels | Ready. Rerun and compare. The GO recall data of the sweep section are not in it yet | Grid and consensus networks, cluster labels, CUT&RUN and DE tables |
| 18b | Per-seed DE of AP2XII-8 (time-course DE panels) | Ready. Rerun and compare. Needs R with limma and edgeR | Counts of RH and AP2XII-8 (combined scRNA-seq object), annotations, published DE table |
| 18c | Main-figure data panels, first set (Fig 1G, 1H, 2A, 2B, 3C, 3D) | Ready. Rerun and compare the plotted values with the published panel data. Renders PDF and PNG with plotly and kaleido (Chrome) | Pooled DE tables, CUT&RUN targets, annotations, doublet calls, shared scVI embedding and stored phase scores (fixed inputs), consensus network, front points of stage 11, published panel data and images |
| 18d | Supplementary figure data panels, first set (`supp_window_de`, `supp_cutrun_edges`, `supp_sweep_consensus`) | Ready. Rerun and compare the plotted values with the panel data of the item builds. Renders PDF and PNG with matplotlib (no Chrome). The GO recall example (`supp_sweep_consensus` C, D) and the schematics are not in it | Annotations, doublet calls, shared UMAP, pooled DE tables, CUT&RUN peak-gene tables, consensus network, outputs of stages 11, 17b and 18a, panel data of the item builds |
| 18e | Gene-community data panels (Fig 3E, 3F, Fig 4A to 4D, 4F, 4H, Fig 5A, `supp_clustering`, `supp_annotator` D and E, `supp_regulator_similarity`) | Ready. Rerun and compare the figure JSON and the plotted values with the panel data of the original builds. Renders PDF and PNG with plotly and kaleido (Chrome) and with matplotlib. The microscopy images (Fig 4E, 4G, 4I) and the schematics (`supp_annotator` A to C) are not in it | Community tables, members, profiles and hyperLOPIT calls, an extract of the clustering matrices, GO tests, FA Suite outputs and catalog (variant "final"), coregulation outputs, CUT&RUN QC, fixed inputs of Fig 4D and of the null of `supp_annotator` E, output of stage 17e, panel data and images of the original builds |
| 18f | CUT&RUN signal panels (Fig 3A, and the CUT&RUN peaks and target genes per factor of an earlier layout of Fig 3, not placed in v8) | Ready. Rerun and compare the figure JSON and the plotted values with the panel data of the original build. Renders PDF and PNG with plotly and kaleido (Chrome). Fig 3B (drawn flow diagram) is not in it | TSS matrices (`computeMatrix`, duplicate-free reads) and peak files of the 21 factors at q = 0.075, CUT&RUN peak-gene table, promoter windows, peak-calling QC, panel data and images of the original build |
| 18g | Cell-cycle profile panels of Fig 1 (Fig 1A, 1B and the UMAP elements of Fig 1F) | Ready. Rerun and compare the figure JSON (with the embedded raster images) and the plotted values with the panel data of the original build. Renders PDF and PNG with plotly and kaleido (Chrome). Fig 1C to 1E (data and images of the experimental team) and the drawing of Fig 1F are not in it | Stored phase scores (also read by 18c), an extract of the expression profiles, the UMAP cache of the Fig 1F elements (fixed input), panel data and images of the original build |
| 18h | Single-cell supplementary figure data panels (`supp_scrna_qc`, `supp_clock`, `supp_density`, `supp_profiles`) | Ready. Rerun and compare the plotted values (and the figure JSON of `supp_density` A) with the panel data of the item builds. Renders PDF and PNG with matplotlib, and with plotly and kaleido (Chrome) for `supp_density` A. The clock rerun (sclab) and the QC mixture fit (scikit-learn) are fixed inputs | Stage 17c tables, BAM-QC tables, doublet calls, annotations, shared scVI embedding, scaled profiles, extracts of the QC, clock and label-transfer work tables |
| 19 | *P. falciparum* stage marker table | Covered by stage 17f. The marker list is a fixed input | Stage marker list |

## Tests

`uv run python -m unittest discover -s tests` runs all tests. The tests of the input tool also run with `python3` alone (`cd tests && python3 -m unittest test_inputs`). The stage tests are skipped outside the uv environment.

## Stage notes

Each ready stage has a `NOTES.md` with its verification history and tolerances, the layout of its workbooks, the decisions of the authors and the origin of its code.
