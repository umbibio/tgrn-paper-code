# tgrn-paper-code

This repository rebuilds the outputs of the tgrn paper that the authors control. These outputs are the supplementary tables, the figure panels and the key numbers in the text.

Some upstream steps cannot run again. These steps need raw data that is not in the bundle, or they do not give the same result twice. For these steps, the pipeline starts from the intermediate files of the original run. The input bundle contains these files.

A second repository, tgrn-full-code, will run the full analysis from the earliest inputs.

Source: https://github.com/umbibio/tgrn-paper-code

## Requirements

- Linux or macOS.
- [uv](https://docs.astral.sh/uv/). uv installs Python 3.14 and the packages.
- Python 3.12 or later for `scripts/inputs.py`. This script uses only the standard library. It can run before the uv environment exists.
- R with the Bioconductor packages limma and edgeR, for stages 05 and 18b only.

## Get the inputs

Git does not contain the input files. The inputs are in two parts, and each part has one bundle file, `tgrn-paper-code-data-<part>-<id>.tar.gz`. The core bundle (a 1.14 GB download, 1.26 GB of files) is necessary. It contains the inputs of all tables and figure data. The scrna bundle (the 22 filtered scRNA-seq objects, a 2.07 GB download, 4.57 GB of files) is optional. Only stages 05 and 18b need it, to run the DE again. The file `data/INPUTS_MANIFEST.<part>.tsv` lists each input of a part with its path, size and sha256. The bundle id is the first 8 hex digits of the sha256 of this manifest. Thus, each commit names the bundles that it needs.

Print the bundle id and the bundle name of each part:

```bash
python3 scripts/inputs.py id
```

### Deploy a bundle (users)

1. Get the bundle files. Put them in the folder `bundles/`.
2. Fill `data/` from the bundles:

   ```bash
   python3 scripts/inputs.py deploy
   ```

The `deploy` command also accepts a path to a bundle file:

```bash
python3 scripts/inputs.py deploy path/to/tgrn-paper-code-data-<part>-<id>.tar.gz
```

The command can also download a bundle. It downloads `<base URL>/tgrn-paper-code-data-<part>-<id>.tar.gz`. With no argument, it downloads only the core bundle. To get the scrna bundle, run `python3 scripts/inputs.py deploy scrna`. To set the base URL, copy `.env.example` to `.env`. Then set `TGRN_PAPER_DATA_URL` in `.env`. You can also give the base URL with `--url`.

The `deploy` command makes these checks:

- The manifest in the bundle must be identical to the manifest of its part in this commit.
- Each file must have the size and sha256 that the manifest gives.

If one check fails, the command changes nothing in `data/`.

### Link the sources (developers)

Developers who have the source files on their computer can use hard links. A hard link uses no more disk space.

1. Copy `data/PROVENANCE.example.tsv` to `data/PROVENANCE.local.tsv`.
2. In `data/PROVENANCE.local.tsv`, set the `source` column to the path of each source file.
3. Make the links:

   ```bash
   python3 scripts/inputs.py link
   ```

The command checks the size and sha256 of each source. Then it makes a hard link in `data/` to each source. If a source is on a different file system, the command copies the file. It reports each copy.

Do not change a file in `data/` in place. A change to a hard link also changes the source file.

### Check the inputs

Verify `data/` against the manifests:

```bash
python3 scripts/inputs.py check
```

Add `--quick` to compare only the file sizes.

## Run

1. Install the environment:

   ```bash
   uv sync
   ```

   Stages 05 and 18b also need R with the packages limma and edgeR. See `stages/05_pooled_de/README.md`.

2. Get the inputs (see above). Then run a stage and compare its outputs with the references:

   ```bash
   uv run python stages/05_pooled_de/run.py
   uv run python stages/05_pooled_de/verify.py
   uv run python stages/11_pareto_front/run.py
   uv run python stages/11_pareto_front/verify.py
   uv run python stages/17a_tables_bundled/run.py
   uv run python stages/17a_tables_bundled/verify.py
   uv run python stages/17b_tables_cutrun/run.py
   uv run python stages/17b_tables_cutrun/verify.py
   uv run python stages/17c_tables_scrna/run.py
   uv run python stages/17c_tables_scrna/verify.py
   uv run python stages/18a_seminar_grn_caches/run.py
   uv run python stages/18a_seminar_grn_caches/verify.py
   uv run python stages/18b_de_perseed_ap2xii8/run.py
   uv run python stages/18b_de_perseed_ap2xii8/verify.py
   ```

   Stage 18a reads an output of stage 11. Run stage 11 first. Stage 05 takes about 70 minutes. To run only one factor, add `--quick` to both commands of stage 05.

3. Run the tests:

   ```bash
   uv run python -m unittest discover -s tests
   ```

   The tests of the input tool also run with `python3` alone. The test of a stage runs the stage and its verification. It is skipped when the inputs of the stage are not in `data/`. The tests of stages 05 and 18b are also skipped when R with limma and edgeR is not found. Each takes about 4 minutes. The test of stage 05 runs one factor. Set `TGRN_TEST_FULL=1` to run all 21 factors. The test of stage 17c takes about 4 minutes.

Each stage writes its results to `outputs/NN_name/`. Stages 05 (pooled DE of the 21 knockdowns), 11 (Pareto front), 17a (five supplementary tables from the bundled files), 17b (three CUT&RUN library tables), 17c (three scRNA-seq QC tables), 18a (network caches of SM6 and SM7) and 18b (per-seed DE of AP2XII-8 for SM5) are ready. The file `stages/README.md` lists all stages and the plan for each one.

## Layout

| Path | Contents |
|---|---|
| `README.md` | This file |
| `pyproject.toml`, `.python-version` | The uv environment for the full repository |
| `.env.example` | Template for `.env` (the base URL of the bundles) |
| `scripts/inputs.py` | The input tool (`id`, `check`, `deploy`, `link`, `pack`, `manifest`) |
| `LICENSE` | The license of the code (GPL-3.0-or-later) |
| `data/INPUTS_MANIFEST.<part>.tsv` | Path, size and sha256 of each input of a part (`core`, `scrna`) |
| `data/PROVENANCE.example.tsv` | Example of the local provenance table |
| `data/` | The inputs. Git ignores all files except the two above |
| `src/tgrn_paper/` | Code that more than one stage uses |
| `stages/` | One folder for each stage, with `run.py`, `verify.py` and a `README.md` |
| `outputs/` | Results of the stages. Git ignores this folder |
| `tests/` | Tests |
| `docs/INPUTS.md` | How maintainers make the manifests and the bundles |
| `bundles/` | Local input bundles. Git ignores this folder |
