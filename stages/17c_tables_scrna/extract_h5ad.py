"""Stage 17c, for maintainers: write the extract of the 22 filtered objects to data/scrna/h5ad_extract/.

The stage needs only a few values from the filtered objects. The script reads them from the combined
object data/scrna/tgrn_scrna.h5ad (scrna bundle), which holds the obs columns and the counts of each
filtered object, and writes them to two small files of the core bundle:

  filtered10_obs.tsv.gz      one row per cell: library, barcode and the obs columns of OBS_FIELDS
  filtered10_libraries.tsv   one row per library: the values of LIB_FIELDS, which need the counts layer

The script uses the functions of run.py. It checks the obs columns against the counts layer, and it
reads the files back to check that they give the same values. The gzip header has no time stamp, so
the same objects give the same bytes. When the combined object is in data/, run.py checks the extract
against it. After a change, update the core manifest (see docs/MAINTAINERS.md).

Run: uv run python stages/17c_tables_scrna/extract_h5ad.py
"""
from __future__ import annotations

import gzip
import importlib.util
import os
from pathlib import Path

import numpy as np
import pandas as pd

STAGE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("stage17c_run", STAGE / "run.py")
run = importlib.util.module_from_spec(spec)
spec.loader.exec_module(run)


def write(path: Path, frame: pd.DataFrame) -> None:
    """A TSV file, gzip-compressed without a time stamp if the name ends in .gz. Replaces the file."""
    text = frame.to_csv(sep="\t", index=False, lineterminator="\n").encode()
    tmp = path.with_name(path.name + ".part")
    with open(tmp, "wb") as raw:
        if path.suffix == ".gz":
            with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
                gz.write(text)
        else:
            raw.write(text)
    os.replace(tmp, path)  # never write into the old file: it can be a hard link


def main() -> None:
    if not run.scrna.present():
        raise SystemExit("extract_h5ad.py needs data/scrna/tgrn_scrna.h5ad (scrna bundle). "
                         "Deploy it: python3 scripts/inputs.py deploy scrna")
    libs = run.Libraries()
    shared = run.read_shared()
    obs_frames, values = {}, {}
    for lib in libs:
        name = lib["library"]
        obs, counts = run.read_h5ad(name)
        run.check_counts(name, obs, counts)
        tc = obs["total_counts"].to_numpy(np.float64)
        if not (tc == np.round(tc)).all():
            raise ValueError(f"{name}: total_counts is not a whole number")
        df = run.per_cell(lib, obs, shared)
        values[name] = run.h5ad_values(counts, df)
        o = obs[run.OBS_FIELDS].astype({"total_counts": np.int64})
        obs_frames[name] = o
        print(f"  {name}: {len(o)} cells, {values[name]}", flush=True)
        del obs, counts
    run.EXTRACT.mkdir(parents=True, exist_ok=True)
    cells = pd.concat([o.rename_axis("barcode").reset_index().assign(library=n) for n, o in obs_frames.items()],
                      ignore_index=True)[list(run.OBS_DTYPES)]
    write(run.OBS_EXTRACT, cells)
    write(run.LIB_EXTRACT, pd.DataFrame([{"library": n, **v} for n, v in values.items()])[["library", *run.LIB_FIELDS]])

    # read the files back as run.py reads them
    back_obs, back_lib = run.read_obs_extract(), run.read_lib_extract()
    for name, o in obs_frames.items():
        if not run.same_obs(o, back_obs[name]) or back_lib[name] != values[name]:
            raise ValueError(f"{name}: the extract does not give back the values of the filtered object")
    for path in (run.OBS_EXTRACT, run.LIB_EXTRACT):
        print(f"wrote {path.relative_to(run.ROOT)} ({path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
