# Inputs: parts, manifests and bundles

This page is for maintainers. It tells how to add an input, make the manifests and make the bundles. For users, `README.md` tells how to deploy the bundles.

## Parts

The inputs are in two parts. Each part has its own manifest and its own bundle.

| Part | Necessary | Contents | Files | Size |
|---|---|---|---|---|
| `core` | yes | All the inputs except the filtered scRNA-seq objects | 396 | 1.26 GB |
| `scrna` | no | The 22 filtered scRNA-seq objects, `data/scrna/h5ad/*.filtered10.h5ad` | 22 | 4.57 GB |

The stages need these parts:

| Stage | core | scrna |
|---|---|---|
| 05 | yes | yes |
| 11 | yes | no |
| 17a | yes | no |
| 17b | yes | no |
| 17c | yes | no. When the scrna part is in `data/`, the stage also checks its extract of the filtered objects |
| 18a | yes | no |
| 18b | yes | yes |

The test of a stage is skipped when a part that the stage needs is not in `data/`. The skip message names the bundle, for example "needs the scrna bundle".

Each part has its own manifest file. Thus, the id of a part changes only when the files of that part change. A change to the core part does not make a new scrna bundle.

## Files

| File | Tracked | Contents |
|---|---|---|
| `data/INPUTS_MANIFEST.<part>.tsv` | yes | One row for each input of the part: `path`, `size`, `sha256`. The rows are sorted by path. A path is in one part only |
| `data/PROVENANCE.local.tsv` | no | One row for each input: `path`, `part`, `source`, `note`. The `part` column gives the part of the input. The `source` column gives the absolute path of the source file on this computer |
| `data/PROVENANCE.example.tsv` | yes | An example of the provenance table with placeholder paths |
| `data/BUNDLE.<part>.json` | no | Written by `deploy`. It records the part, id, date, commit and size of the bundle |

Each input path starts with `data/`. The path is relative to the root of the repository.

## Bundle format

The bundle of a part is a gzip-compressed tar file with the name `tgrn-paper-code-data-<part>-<id>.tar.gz`. The id is the first 8 hex digits of the sha256 of `data/INPUTS_MANIFEST.<part>.tsv`. The same part and id always mean the same files.

The members of the bundle are in this order:

1. `data/INPUTS_MANIFEST.<part>.tsv`
2. `data/BUNDLE.<part>.json`
3. Each input of the part at its path in the repository

Thus, `tar -xzf` in the root of the repository also puts each file in place. But this does not verify the files. Use `deploy` to verify them.

Print the id and the name of the bundle of each part:

```bash
python3 scripts/inputs.py id
```

## Add or change an input

1. Add or change the row of the input in `data/PROVENANCE.local.tsv`. Set the part in the `part` column.
2. Write the manifests:

   ```bash
   python3 scripts/inputs.py manifest
   ```

   This command calculates the sha256 only for new sources and for sources with a new size. To calculate the sha256 of all sources again, add `--rehash`. To write the manifest of one part only, give the part, for example `manifest core`.

3. Fill `data/` with hard links:

   ```bash
   python3 scripts/inputs.py link
   ```

4. Commit the manifests that changed. Also commit `data/PROVENANCE.example.tsv` if you added an input.
5. Make the bundles:

   ```bash
   python3 scripts/inputs.py pack
   ```

   The command writes the bundle of each part to `bundles/`. To make the bundle of one part only, give the part, for example `pack core`. To write the bundles to a different folder, add `--out DIR`. If a bundle is already there, the command does not write it again. To write it again, add `--force`.

The `pack` command reads each source one time. It writes the source into the bundle and calculates its sha256 at the same time. It makes no temporary copy. If a sha256 is different from the manifest, the command deletes the partial bundle and stops.

## Inputs that this repository makes

Two folders of the core part come from this repository. In the provenance table, the source of these files is the file in `data/` itself.

- `data/de/pooled20_runs/`: the 21 run records of stage 05 (`<stem>.run.json`, from the run of 2026-11-10). Stage 17a reads them. Thus, stage 17a does not need a run of stage 05. When `outputs/05_pooled_de/` contains run records, the verification of stage 17a compares them with the bundled records. To replace the bundled records, copy the files from `outputs/05_pooled_de/`. Do not make hard links, because stage 05 writes into its run records.
- `data/scrna/h5ad_extract/`: the extract of the 22 filtered objects. Stage 17c reads it. Thus, stage 17c does not need the scrna part. To make the extract again, deploy or link the scrna part, then run:

  ```bash
  uv run python stages/17c_tables_scrna/extract_h5ad.py
  ```

  The script writes the same bytes for the same objects. When the filtered objects are in `data/`, stage 17c checks that the extract agrees with them exactly.

After a change to one of these folders, write the manifests and make the core bundle again.

## Publish the bundles

Upload the bundle of each part to the Zenodo record of the repository. Users then set `TGRN_PAPER_DATA_URL` to the base URL of the files of the record. When the id of a part does not change, you do not upload its bundle again.

## How `deploy` works

The arguments of `deploy` are parts or bundle files:

- With no argument, the command deploys each bundle that is in `bundles/`. If the core bundle is not in `bundles/` and a base URL is set, the command downloads it. The command does not download an optional part.
- A part, for example `deploy scrna`, deploys the bundle of the part from `bundles/`. If the bundle is not there, the command downloads it from the base URL.
- A bundle file, for example `deploy path/to/tgrn-paper-code-data-scrna-<id>.tar.gz`, deploys that file. The first member of the bundle tells its part.

The command reads each bundle as a stream. It does not keep a copy of the archive on disk. It first compares the manifest in the bundle with the manifest of the part in the commit. It then writes each input to a temporary `.part` file and verifies its size and sha256. When all inputs of all the bundles are correct, it renames the `.part` files into place. If one input is missing or incorrect, it deletes all the `.part` files and changes nothing.

The command never writes into an existing file in `data/`. It replaces the file. Thus, a hard link from `link` never changes its source.

## How `check` works

The `check` command verifies each part against its manifest. Give a part to verify only that part. If no file of a part is in `data/`, the command reports the part as missing. For the optional scrna part, this is not an error. If only some files of a part are in `data/`, or a file is incorrect, the command reports each problem and fails.
