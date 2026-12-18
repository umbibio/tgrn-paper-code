"""Make and check the fixed inputs of the figure supp_clock (Cell-cycle clock) of stage 18h (maintainers).

The fixed inputs are in data/supp_figures/supp_clock/. Most are small parts of the tables of the
original figure build (tgrn-figures/supp/cc-clock-*/ and their _work/ folders). The _work tables come
from reruns of the clock and the cosinor test with sclab 0.4.2 (sm2clock_compute.py), which this
repository does not run. Each extract keeps the header line and the selected lines or columns of
its source, field for field as text, so the numbers do not change. The gzip streams have no file
name and no time, so the script writes the same bytes each time.

  clock_cells.csv.gz      barcode, PC1, PC2, PC3, time of the 6,985 WT cells (reference-trajectory _work)
  clock_curve.csv.gz      time_h, PC1 to PC4 of the 2,001 points of the clock curve (reference-trajectory)
  clock_misc.json         snr, snr_mask, pcs_used, n_cells, sclab of the clock rerun (reference-trajectory _work)
  umap_transfer.csv.gz    barcode, library, umap1, umap2 of the WT and AP2XII-8 cells (transfer)
  cosinor_examples.csv    the cosinor fit of the five example genes (periodic-genes _work)
  profile10_examples.csv  the ten tested bins of the five example genes (periodic-genes _work)
  fine40_examples.csv     the 40 finer bins of the five example genes (periodic-genes _work)

Plain copies (also listed in manifest.json): example_cell_neighbors.csv and transfer_info.json
(transfer), heatmap_zscore.csv.gz (periodic-genes) and RH_221220.WT.filtered10.metadata.pureCCA.csv.gz
(the stored reference table of the WT clock: pseudotime, time and phase label of the 6,985 WT cells).

Run:
  uv run python stages/18h_figure_panels_scrna/extract_clock.py --figures DIR --scrna-csv DIR
  uv run python stages/18h_figure_panels_scrna/extract_clock.py --check [--figures DIR --scrna-csv DIR]

--figures: the folder of the figure build (it has supp/cc-clock-*). --scrna-csv: the folder of the
stored scRNA-seq tables (it has RH_221220.WT.filtered10.metadata.pureCCA.csv.gz). With --check, the
script compares each file in data/ with manifest.json and, when the folders are given, with the
file made again from its source. It also checks the extracts against the bundled data: the cells
and the times of clock_cells.csv.gz against the reference table, and the KD cells of
umap_transfer.csv.gz against the annotation of AP2XII-8. It prints PASS when all checks pass.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DATA = ROOT / "data"
OUT = DATA / "supp_figures" / "supp_clock"
MANIFEST = OUT / "manifest.json"
GENES = ["TGME49_250340", "TGME49_270250", "TGME49_219750", "TGME49_247460", "TGME49_239740"]
REF_TABLE = "RH_221220.WT.filtered10.metadata.pureCCA.csv.gz"

# out name -> (root, source path, kind, selection). kind: cols (keep these columns), rows (keep the
# lines whose first field is in the list), json (keep these keys), copy.
SPEC = {
    "clock_cells.csv.gz": ("figures", "supp/cc-clock-reference-trajectory/_work/clock_cells.csv.gz", "cols",
                           ["barcode", "PC1", "PC2", "PC3", "time"]),
    "clock_curve.csv.gz": ("figures", "supp/cc-clock-reference-trajectory/clock_curve.csv.gz", "cols",
                           ["time_h", "PC1", "PC2", "PC3", "PC4"]),
    "clock_misc.json": ("figures", "supp/cc-clock-reference-trajectory/_work/clock_misc.json", "json",
                        ["snr", "snr_mask", "pcs_used", "n_cells", "sclab"]),
    "umap_transfer.csv.gz": ("figures", "supp/cc-clock-transfer/umap_transfer.csv.gz", "cols",
                             ["barcode", "library", "umap1", "umap2"]),
    "cosinor_examples.csv": ("figures", "supp/cc-clock-periodic-genes/_work/cosinor_pseudotime.csv.gz", "rows",
                             GENES),
    "profile10_examples.csv": ("figures", "supp/cc-clock-periodic-genes/_work/profile10_pseudotime.csv.gz",
                               "rows", GENES),
    "fine40_examples.csv": ("figures", "supp/cc-clock-periodic-genes/_work/fine40_pseudotime.csv.gz", "cols",
                            ["bin_center", "n_cells"] + GENES),
    "example_cell_neighbors.csv": ("figures", "supp/cc-clock-transfer/example_cell_neighbors.csv", "copy", None),
    "transfer_info.json": ("figures", "supp/cc-clock-transfer/_work/transfer_info.json", "copy", None),
    "heatmap_zscore.csv.gz": ("figures", "supp/cc-clock-periodic-genes/heatmap_zscore.csv.gz", "copy", None),
    REF_TABLE: ("scrna_csv", REF_TABLE, "copy", None),
}


def sha256(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def gzip_bytes(raw: bytes) -> bytes:
    buf = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=buf, mtime=0, compresslevel=9) as gz:
        gz.write(raw)
    return buf.getvalue()


def _lines(packed: bytes, gz: bool) -> list[bytes]:
    raw = gzip.decompress(packed) if gz else packed
    lines = raw.split(b"\n")
    if lines and lines[-1] == b"":
        lines = lines[:-1]
    assert all(b'"' not in ln for ln in lines), "quoted fields are not supported"
    return lines


def make(name: str, roots: dict[str, Path]) -> tuple[bytes, dict]:
    """(bytes of the input file, manifest entry)."""
    root, rel, kind, sel = SPEC[name]
    src = roots[root] / rel
    packed = src.read_bytes()
    entry = {"source": rel, "source_root": root, "source_size": len(packed), "source_sha256": sha256(packed),
             "kind": kind}
    if kind == "copy":
        out = packed
    elif kind == "json":
        d = json.loads(packed)
        out = (json.dumps({k: d[k] for k in sel}, indent=1) + "\n").encode()
        entry["keys"] = sel
    else:
        lines = _lines(packed, rel.endswith(".gz"))
        head = lines[0].split(b",")
        if kind == "cols":
            idx = [head.index(c.encode()) for c in sel]
            keep = [b",".join(ln.split(b",")[i] for i in idx) for ln in lines]
            assert all(len(ln.split(b",")) == len(head) for ln in lines[1:]), f"{rel}: ragged lines"
            entry["columns"] = sel
        else:
            want = {g.encode() for g in sel}
            body = [ln for ln in lines[1:] if ln.split(b",", 1)[0] in want]
            assert sorted(ln.split(b",", 1)[0] for ln in body) == sorted(want), f"{rel}: rows missing"
            keep = [lines[0], *body]
            entry["rows"] = sel
        raw = b"\n".join(keep) + b"\n"
        entry["sha256_uncompressed"] = sha256(raw)
        entry["lines"] = len(keep)
        out = gzip_bytes(raw) if name.endswith(".gz") else raw
    entry.update(size=len(out), sha256=sha256(out))
    return out, entry


def write(roots: dict[str, Path]) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    man = {"script": "stages/18h_figure_panels_scrna/extract_clock.py", "files": {}}
    for name in SPEC:
        out, entry = make(name, roots)
        p = OUT / name
        if p.exists():
            p.unlink()                          # never write into a hard link
        p.write_bytes(out)
        man["files"][name] = entry
        print(f"wrote {p.relative_to(ROOT)} ({len(out):,} bytes)")
    if MANIFEST.exists():
        MANIFEST.unlink()
    MANIFEST.write_text(json.dumps(man, indent=1) + "\n")
    print(f"wrote {MANIFEST.relative_to(ROOT)}")


def check_data(bad: list[str], notes: list[str]) -> None:
    """The extracts against the bundled data (core part)."""
    ref = pd.read_csv(OUT / REF_TABLE, index_col=0)
    cells = pd.read_csv(OUT / "clock_cells.csv.gz", index_col=0)
    if len(ref) != 6985 or sorted(cells.index) != sorted(ref.index):
        bad.append("clock_cells.csv.gz: the cells are not the 6,985 cells of the reference table")
    else:
        d = (cells["time"] - ref.loc[cells.index, "time"] + 3.0) % 6.0 - 3.0
        # the clock rerun (sclab 0.4.2) against the stored clock: 9.37e-05 h in the item reproduction_check.csv
        if np.abs(d).max() >= 1e-4:
            bad.append(f"clock_cells.csv.gz: time differs from the reference table by {np.abs(d).max():.3g} h")
        else:
            notes.append(f"clock_cells.csv.gz: 6,985 WT cells of the reference table, time within "
                         f"{np.abs(d).max():.3g} h of the stored time")
    wt = pd.read_csv(DATA / "scrna" / "annotations" / "RH_221220.WT.filtered10.annotations.nodupsPureCCA.csv.gz",
                     index_col=0)
    if sorted(wt.index) != sorted(ref.index):
        bad.append(f"{REF_TABLE}: the cells differ from the WT annotation")
    u = pd.read_csv(OUT / "umap_transfer.csv.gz")
    kd = pd.read_csv(DATA / "scrna" / "annotations" / "AP2XII-8_RH.KD.2h.filtered10.annotations.nodupsPureCCA.csv.gz",
                     index_col=0)
    ukd, uwt = u[u["library"] != "WT"], u[u["library"] == "WT"]
    if sorted(ukd["barcode"]) != sorted(kd.index) or sorted(uwt["barcode"]) != sorted(ref.index):
        bad.append("umap_transfer.csv.gz: the cells are not the WT cells and the AP2XII-8 singlets")
    else:
        notes.append(f"umap_transfer.csv.gz: {len(uwt):,} WT cells and {len(ukd):,} AP2XII-8 singlets, as in the "
                     "annotations")


def check(roots: dict[str, Path] | None, bad: list[str], notes: list[str]) -> None:
    if not MANIFEST.is_file():
        bad.append(f"{MANIFEST.relative_to(ROOT)}: missing")
        return
    man = json.loads(MANIFEST.read_text())["files"]
    if sorted(man) != sorted(SPEC):
        bad.append("manifest.json: the file list differs from the script")
    for name in SPEC:
        p = OUT / name
        if not p.is_file():
            bad.append(f"{p.relative_to(ROOT)}: missing")
            continue
        got = p.read_bytes()
        e = man.get(name, {})
        if sha256(got) != e.get("sha256") or len(got) != e.get("size"):
            bad.append(f"{name}: size or sha256 differs from manifest.json")
        if roots is None:
            continue
        want, we = make(name, roots)
        if we["source_sha256"] != e.get("source_sha256"):
            bad.append(f"{name}: the source {we['source']} differs from the source in manifest.json")
        if want != got:
            bad.append(f"{name}: differs from the file made again from {we['source']}")
    notes.append(f"{len(SPEC)} files: size and sha256 as in manifest.json")
    if roots is None:
        notes.append("--figures and --scrna-csv not given: the files were not made again from their sources")
    else:
        notes.append(f"{len(SPEC)} files: identical to the files made again from their sources")
    check_data(bad, notes)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--figures", type=Path, help="folder of the figure build (has supp/cc-clock-*)")
    ap.add_argument("--scrna-csv", type=Path, help=f"folder of {REF_TABLE}")
    ap.add_argument("--check", action="store_true", help="compare the inputs in data/ with their sources")
    args = ap.parse_args(argv)
    roots = None
    if args.figures is not None or args.scrna_csv is not None:
        if args.figures is None or args.scrna_csv is None:
            ap.error("give both --figures and --scrna-csv")
        roots = {"figures": args.figures, "scrna_csv": args.scrna_csv}
    if not args.check:
        if roots is None:
            ap.error("give --figures DIR and --scrna-csv DIR to make the files, or --check")
        write(roots)
        return 0
    bad: list[str] = []
    notes: list[str] = []
    check(roots, bad, notes)
    for n in notes:
        print(n)
    for b in bad:
        print(f"FAIL {b}")
    print("FAIL" if bad else "PASS")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
