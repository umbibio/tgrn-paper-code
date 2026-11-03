# Inputs: manifest and bundle

This page is for maintainers. It tells how to add an input, make the manifest and make the bundle. For users, `README.md` tells how to deploy a bundle.

## Files

| File | Tracked | Contents |
|---|---|---|
| `data/INPUTS_MANIFEST.tsv` | yes | One row for each input: `path`, `size`, `sha256`. The rows are sorted by path |
| `data/PROVENANCE.local.tsv` | no | One row for each input: `path`, `source`, `note`. The `source` column gives the absolute path of the source file on this computer |
| `data/PROVENANCE.example.tsv` | yes | An example of the provenance table with placeholder paths |
| `data/BUNDLE.json` | no | Written by `deploy`. It records the id, date, commit and size of the bundle |

Each input path starts with `data/`. The path is relative to the root of the repository.

## Bundle format

The bundle is a gzip-compressed tar file with the name `tgrn-paper-code-data-<id>.tar.gz`. The id is the first 8 hex digits of the sha256 of `data/INPUTS_MANIFEST.tsv`. The same id always means the same files.

The members of the bundle are in this order:

1. `data/INPUTS_MANIFEST.tsv`
2. `data/BUNDLE.json`
3. Each input at its path in the repository

Thus, `tar -xzf` in the root of the repository also puts each file in place. But this does not verify the files. Use `deploy` to verify them.

## Add or change an input

1. Add or change the row of the input in `data/PROVENANCE.local.tsv`.
2. Write the manifest:

   ```bash
   python3 scripts/inputs.py manifest
   ```

   This command calculates the sha256 only for new sources and for sources with a new size. To calculate the sha256 of all sources again, add `--rehash`.

3. Fill `data/` with hard links:

   ```bash
   python3 scripts/inputs.py link
   ```

4. Commit `data/INPUTS_MANIFEST.tsv`. Also commit `data/PROVENANCE.example.tsv` if you added an input.
5. Make the bundle:

   ```bash
   python3 scripts/inputs.py pack
   ```

   The command writes the bundle to `bundles/`. To write it to a different folder, add `--out DIR`. If the bundle is already there, the command does not write it again. To write it again, add `--force`.

The `pack` command reads each source one time. It writes the source into the bundle and calculates its sha256 at the same time. It makes no temporary copy. If a sha256 is different from the manifest, the command deletes the partial bundle and stops.

## Publish a bundle

Copy the bundle to the folder that the bundle server publishes. Users then set `TGRN_PAPER_DATA_URL` to the URL of this folder.

## How `deploy` works

The `deploy` command reads the bundle as a stream. It does not keep a copy of the archive on disk. It first compares the manifest in the bundle with the manifest of the commit. It then writes each input to a temporary `.part` file and verifies its size and sha256. When all inputs are correct, it renames the `.part` files into place. If one input is missing or incorrect, it deletes the `.part` files and changes nothing.

The command never writes into an existing file in `data/`. It replaces the file. Thus, a hard link from `link` never changes its source.
