"""Make and check the small input of the cell quality-control panels (figure supp_scrna_qc, maintainers).

  data/supp_figures/supp_scrna_qc/nb00_gated_barcodes.csv.gz
  data/supp_figures/supp_scrna_qc/manifest.json

The quality score q of each gated barcode, and the mixture label, are not in the data of the
repository for the barcodes that the filter removed. The figure build of the paper made them again
from the raw count matrices and the BAM-QC tables (supp/scripts/scqc_rescore.py, the code of nb00).
Its output, <library>.nb00_barcodes.csv.gz, has one row per barcode with at least 5 genes. The extract
holds the rows of the read gate (kde_input True) of the three example libraries, and these columns:

  dataset       the library
  barcode       the cell barcode
  total_counts  UMI count after the gene filter of nb00
  qc_score      quality score q, as text with 17 significant digits (full float64 precision)
  gmm_label     mixture label: 0 cell component, 1 background component, -1 not fitted (q = 0)
  selected      candidate cell: gmm_label 0, total_counts > 100 and q > 0

The text of each field is copied from the source, so the values are exact. The gzip stream has no
file name and no time, so the script writes the same bytes each time. manifest.json gives the size
and sha256 of each source and of the extract.

The mixture components (mixture_components.csv in the same folder) are a fixed input: the original
build fitted them with scikit-learn, which is not in the environment of the repository.

Run:
  uv run python stages/18h_figure_panels_scrna/extract_scrna_qc.py --nb00 DIR
  uv run python stages/18h_figure_panels_scrna/extract_scrna_qc.py --check [--nb00 DIR]

DIR holds <library>.nb00_barcodes.csv.gz (tgrn-figures/supp/scrna-qc-filtering/_work/nb00/). --check
compares the extract with manifest.json, and makes it again from DIR when --nb00 is given. It then
checks the extract against the data of the repository:

- each barcode is in the BAM-QC table and passes the read gate (n_reads > n_min, mean_nm < 1).
- the numbers of barcodes, candidate cells and cells with q > 0.8 and q > 0.9 equal the tables of
  stage 17c.
- the candidate flag follows its rule, and the label -1 goes with q = 0.
- the cells with q > 0.9 are the cells of filtered10_obs.tsv.gz (stage 17c), with the same q (the
  stored q, to 1e-13). Their UMI counts there are equal or lower: nb01 drops the genes that few cells
  of the q > 0.8 set have, then counts again.
- the cells, UMI counts and q of the filtered objects (data/scrna/h5ad/, scrna part), when present.
- q made again: a Gaussian kernel density (scipy gaussian_kde) of [mean_clip_frac, std_clip_frac,
  mean_base_qual / 10] of the gated barcodes, then log10(density + 1), scaled to 0 to 1 (to 1e-13).
- the stored labels follow from the stored mixture components (scrna_qc_mixture_final_cut.py).
- with --nb00: the BAM-QC features of the source equal the BAM-QC table, and kde_input is the read gate.

qc_score_again() is bam_qc_score() of supp/scripts/scqc_rescore.py of the figure scripts of the paper
(the code of nb00, see src/tgrn_paper/NOTICE). Changes: the read gate is applied before the call, and
the density is evaluated in parts of 8,192 barcodes (less memory, the same sums).

The check takes about 80 seconds (most of it the density) and 0.45 GB. It prints PASS when all checks pass.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import scrna_qc_cell_scores as CS  # noqa: E402
import scrna_qc_sm1qc_common as C  # noqa: E402
from common import DATA, ROOT, SUPP  # noqa: E402

OUT = SUPP / "supp_scrna_qc" / "nb00_gated_barcodes.csv.gz"
MANIFEST = SUPP / "supp_scrna_qc" / "manifest.json"
COLS = ["barcode", "total_counts", "qc_score", "gmm_label", "selected"]
OUT17C = ROOT / "outputs" / "17c_tables_scrna"
H5AD = DATA / "scrna" / "h5ad"
Q_ATOL = 1e-13


def sha256(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def gzip_bytes(raw: bytes) -> bytes:
    buf = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=buf, mtime=0, compresslevel=9) as gz:
        gz.write(raw)
    return buf.getvalue()


def source_rows(src: Path, ds: str) -> list[bytes]:
    lines = gzip.decompress(src.read_bytes()).split(b"\n")
    if lines and lines[-1] == b"":
        lines = lines[:-1]
    head = lines[0].decode().split(",")
    assert head[0] == "barcode", src.name
    ix = [head.index(c) for c in COLS]
    k = head.index("kde_input")
    out = []
    for ln in lines[1:]:
        f = ln.split(b",")
        assert len(f) == len(head), src.name
        if f[k] == b"True":
            out.append(b",".join([ds.encode()] + [f[i] for i in ix]))
        else:
            assert f[k] == b"False", src.name
    return out


def make_extract(src_dir: Path) -> tuple[bytes, dict]:
    rows, sources = [], []
    for lab, ds in C.LIBS:
        src = src_dir / f"{ds}.nb00_barcodes.csv.gz"
        packed = src.read_bytes()
        r = source_rows(src, ds)
        rows += r
        sources.append({"file": src.name, "size": len(packed), "sha256": sha256(packed), "gated_rows": len(r)})
    raw = b"\n".join([",".join(["dataset", *COLS]).encode(), *rows]) + b"\n"
    out = gzip_bytes(raw)
    manifest = {
        "sources": sources,
        "extract": {"file": OUT.name, "size": len(out), "sha256": sha256(out), "sha256_uncompressed": sha256(raw),
                    "rows": len(rows),
                    "content": "the rows with kde_input True of the three libraries, in the order of the sources. "
                               "The fields of the columns " + ", ".join(COLS) + " as in the sources"},
        "origin": "tgrn-figures/supp/scrna-qc-filtering/_work/nb00 (supp/scripts/scqc_rescore.py)",
        "script": "stages/18h_figure_panels_scrna/extract_scrna_qc.py",
    }
    return out, manifest


def write(src_dir: Path) -> None:
    out, manifest = make_extract(src_dir)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    for p in (OUT, MANIFEST):
        if p.exists():
            p.unlink()                      # never write into a hard link
    OUT.write_bytes(out)
    MANIFEST.write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"wrote {OUT.relative_to(ROOT)} ({len(out):,} bytes, {manifest['extract']['rows']:,} rows) "
          f"and {MANIFEST.relative_to(ROOT)}")


# ------------------------------------------------------------------------------------------- checks
def check_file(src_dir: Path | None, bad: list[str], notes: list[str]) -> None:
    if not OUT.is_file() or not MANIFEST.is_file():
        bad.append(f"{OUT.relative_to(ROOT)} or manifest.json: missing")
        return
    got = OUT.read_bytes()
    man = json.loads(MANIFEST.read_text())
    if sha256(got) != man["extract"]["sha256"] or len(got) != man["extract"]["size"]:
        bad.append(f"{OUT.name}: size or sha256 differs from manifest.json")
    if sha256(gzip.decompress(got)) != man["extract"]["sha256_uncompressed"]:
        bad.append(f"{OUT.name}: the content differs from manifest.json")
    else:
        notes.append(f"{OUT.name}: {man['extract']['rows']:,} rows, as in manifest.json")
    if src_dir is None:
        notes.append("--nb00 not given: the extract was not made again from its sources")
        return
    want, wman = make_extract(src_dir)
    if wman["sources"] != man["sources"]:
        bad.append("nb00 sources: size or sha256 differs from manifest.json")
    if want != got:
        bad.append(f"{OUT.name}: differs from the extract made again from {src_dir}")
    else:
        notes.append(f"{OUT.name}: identical to the extract made again from the nb00 files")


def read_17c() -> pd.DataFrame:
    fp = pd.read_csv(OUT17C / "scrna_filter_parameters.tsv", sep="\t", comment="#").set_index("Library")
    return fp


def check_sources(src_dir: Path, ext: pd.DataFrame, bad: list[str], notes: list[str]) -> None:
    """The BAM-QC features of the nb00 files equal the BAM-QC table. kde_input is the read gate."""
    fp = read_17c()
    for lab, ds in C.LIBS:
        b = pd.read_csv(src_dir / f"{ds}.nb00_barcodes.csv.gz", index_col=0)
        qc = CS.read_bam_qc(ds, b.index)
        if not b.index.isin(qc.index).all():
            bad.append(f"{ds}: nb00 barcodes that are not in the BAM-QC table")
            continue
        q = qc.loc[b.index]
        same = all((b[c].to_numpy() == q[c].to_numpy()).all() for c in CS.FEATURES)
        nmin = int(fp.loc[ds, "Min reads"])
        gate = (b["n_reads"].to_numpy() > nmin) & (b["mean_nm"].to_numpy() < 1)
        if not same:
            bad.append(f"{ds}: the BAM-QC features of nb00 differ from {ds}.bam_qc_per_cell.csv.gz")
        if not (gate == b["kde_input"].to_numpy(bool)).all():
            bad.append(f"{ds}: kde_input of nb00 is not n_reads > {nmin} and mean_nm < 1")
        if same and (gate == b["kde_input"].to_numpy(bool)).all():
            notes.append(f"{ds}: nb00 ({len(b):,} barcodes): {', '.join(CS.FEATURES)} equal the BAM-QC table, "
                         f"kde_input = n_reads > {nmin} and mean_nm < 1")


def check_counts(ext: pd.DataFrame, bad: list[str], notes: list[str]) -> None:
    fp = read_17c()
    for lab, ds in C.LIBS:
        g = ext[ext["dataset"] == ds]
        nmin = int(fp.loc[ds, "Min reads"])
        q = CS.read_bam_qc(ds, g["barcode"]).reindex(g["barcode"])
        if q["n_reads"].isna().any():
            bad.append(f"{ds}: barcodes of the extract that are not in the BAM-QC table")
            continue
        if not ((q["n_reads"].to_numpy() > nmin) & (q["mean_nm"].to_numpy() < 1)).all():
            bad.append(f"{ds}: barcodes of the extract that do not pass the read gate")
        n_gate_bamqc = sum(int(((c["n_reads"] > nmin) & (c["mean_nm"] < 1)).sum()) for c in CS.bam_qc_chunks(ds))
        sel = g["selected"].to_numpy(bool)
        qs = g["qc_score"].to_numpy(float)
        got = {"Barcodes in density fit": len(g), "Candidate cells": int(sel.sum()),
               "Cells q > 0.8": int((sel & (qs > 0.8)).sum()), "Cells q > 0.9": int((sel & (qs > 0.9)).sum())}
        want = {k: int(fp.loc[ds, k]) for k in got}
        if got != want:
            bad.append(f"{ds}: counts {got}, stage 17c {want}")
        rule = (g["total_counts"].to_numpy() > C.N_MIN) & (qs > 0) & (g["gmm_label"].to_numpy() == 0)
        if not (rule == sel).all():
            bad.append(f"{ds}: selected is not gmm_label 0, total_counts > 100 and q > 0")
        if not ((g["gmm_label"].to_numpy() == -1) == (qs <= 0)).all() or (qs < 0).any() or (qs > 1).any():
            bad.append(f"{ds}: the label -1 does not go with q = 0, or q is outside 0 to 1")
        notes.append(f"{ds}: {len(g):,} gated barcodes (of {n_gate_bamqc:,} BAM-QC barcodes that pass the read "
                     f"gate, the others have fewer than 5 genes), {got['Candidate cells']:,} candidates, "
                     f"{got['Cells q > 0.8']:,} with q > 0.8, {got['Cells q > 0.9']:,} with q > 0.9: as stage 17c")


def h5ad_obs(path: Path, cols: list[str]) -> pd.DataFrame:
    """Columns of obs of an h5ad file, without the rest of the object (less memory)."""
    import h5py
    from anndata.io import read_elem
    with h5py.File(path, "r") as fh:
        g = fh["obs"]
        index = read_elem(g[g.attrs["_index"]])
        return pd.DataFrame({c: read_elem(g[c]) for c in cols}, index=pd.Index(index, name="barcode"))


def umi_lower(ext_n, f10_n) -> int:
    """The number of cells whose UMI count in the filtered object is lower than in nb00, or -1 when one
    is higher. nb01 drops the genes found in few cells of the q > 0.8 set and counts the UMIs again."""
    ext_n, f10_n = np.asarray(ext_n, float), np.asarray(f10_n, float)
    return -1 if (f10_n > ext_n).any() else int((f10_n < ext_n).sum())


def check_filtered(ext: pd.DataFrame, bad: list[str], notes: list[str]) -> None:
    f10 = CS.read_filtered10_obs()
    have_h5ad = all((H5AD / f"{ds}.filtered10.h5ad").is_file() for _, ds in C.LIBS)
    for lab, ds in C.LIBS:
        g = ext[ext["dataset"] == ds].set_index("barcode")
        fin = g[g["selected"] & (g["qc_score"] > C.Q_FINAL)]
        s = f10[f10["library"] == ds].set_index("barcode")
        if set(fin.index) != set(s.index):
            bad.append(f"{ds}: the cells with q > 0.9 are not the cells of filtered10_obs.tsv.gz")
            continue
        d = float(np.max(np.abs(fin.loc[s.index, "qc_score"].to_numpy() - s["qc_score"].to_numpy())))
        n_lt = umi_lower(fin.loc[s.index, "total_counts"].to_numpy(), s["total_counts"].to_numpy())
        if d > Q_ATOL or n_lt < 0:
            bad.append(f"{ds}: q differs from filtered10_obs.tsv.gz by {d:.1e}, or a UMI count is higher there")
        else:
            notes.append(f"{ds}: the {len(s):,} cells with q > 0.9 are those of filtered10_obs.tsv.gz, q differs by at "
                         f"most {d:.1e}, UMI counts equal or lower there ({n_lt} lower: gene filter of nb01)")
        if not have_h5ad:
            continue
        obs = h5ad_obs(H5AD / f"{ds}.filtered10.h5ad", ["qc_score", "total_counts"])
        if set(obs.index) != set(fin.index):
            bad.append(f"{ds}: the cells with q > 0.9 are not the cells of {ds}.filtered10.h5ad")
            continue
        d2 = float(np.max(np.abs(fin.loc[obs.index, "qc_score"].to_numpy() - obs["qc_score"].to_numpy(float))))
        n_lt2 = umi_lower(fin.loc[obs.index, "total_counts"].to_numpy(), obs["total_counts"].to_numpy(float))
        same2 = (s.loc[obs.index, "total_counts"].to_numpy() == obs["total_counts"].to_numpy(float)).all()
        if d2 > Q_ATOL or n_lt2 != n_lt or not same2:
            bad.append(f"{ds}: q differs from {ds}.filtered10.h5ad by {d2:.1e}, or its UMI counts differ from "
                       "filtered10_obs.tsv.gz")
        else:
            notes.append(f"{ds}: same cells as {ds}.filtered10.h5ad, same UMI counts as filtered10_obs.tsv.gz, "
                         f"q differs by at most {d2:.1e}")
    if not have_h5ad:
        notes.append("the scrna part (data/scrna/h5ad/) is not in data/: the filtered objects were not compared")


def qc_score_again(ds: str, barcodes) -> np.ndarray:
    """bam_qc_score() of nb00 on the gated barcodes (the read gate is already applied)."""
    from scipy.stats import gaussian_kde
    qc = CS.read_bam_qc(ds, barcodes).loc[barcodes]
    X = np.vstack([qc["mean_clip_frac"].values, qc["std_clip_frac"].values, qc["mean_base_qual"].values / 10])
    kde = gaussian_kde(X)
    out = np.concatenate([kde(X[:, i:i + 8192]) for i in range(0, X.shape[1], 8192)])
    out = np.log10(out + 1)
    out -= out.min()
    out /= out.max()
    return out


def check_kde(ext: pd.DataFrame, bad: list[str], notes: list[str]) -> None:
    for lab, ds in C.LIBS:
        t0 = time.time()
        g = ext[ext["dataset"] == ds]
        q = qc_score_again(ds, g["barcode"].to_numpy())
        d = float(np.max(np.abs(q - g["qc_score"].to_numpy(float))))
        if d > Q_ATOL:
            bad.append(f"{ds}: q made again with gaussian_kde differs by {d:.1e}")
        else:
            notes.append(f"{ds}: q made again from the BAM-QC table (gaussian_kde) differs by at most {d:.1e} "
                         f"({time.time() - t0:.0f} s)")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--nb00", type=Path, help="folder of <library>.nb00_barcodes.csv.gz")
    ap.add_argument("--check", action="store_true", help="compare the extract with its sources and the data")
    ap.add_argument("--no-kde", action="store_true", help="with --check: do not make q again (about 1 minute)")
    args = ap.parse_args(argv)
    if not args.check:
        if args.nb00 is None:
            ap.error("give --nb00 DIR to make the extract, or --check")
        write(args.nb00)
        return 0
    import scrna_qc_mixture_final_cut as M
    bad, notes = [], []
    check_file(args.nb00, bad, notes)
    ext = CS.read_extract()
    if args.nb00 is not None:
        check_sources(args.nb00, ext, bad, notes)
    check_counts(ext, bad, notes)
    check_filtered(ext, bad, notes)
    M.check_labels(ext, bad, notes)
    if args.no_kde:
        notes.append("--no-kde: q was not made again")
    else:
        check_kde(ext, bad, notes)
    for n in notes:
        print(n)
    for b in bad:
        print(f"FAIL {b}")
    if bad:
        print(f"FAIL: {len(bad)} problem(s)")
        return 1
    print("PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
