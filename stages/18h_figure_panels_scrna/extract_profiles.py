"""Make and check the fixed inputs of the figure supp_profiles (Expression and accessibility profiles) of stage 18h (maintainers).

The fixed inputs are in data/supp_figures/supp_profiles/. Each extract keeps the header line and the
selected columns of its source, field for field as text, so the numbers do not change. The gzip
streams that the script writes have no file name and no time, so the script writes the same bytes
each time. manifest.json gives the size and sha256 of each source and of each file.

Panel A (the transfer of the clock to the scATAC cells). Sources: the label tables of the label
transfer chain of the authors (methods_hunter/cell_cycle_label_transfer_rna_to_atac/seed_data/, a
recovery of the transfer code and data of the paper, see the stage README):

  atac_reference_cells.csv.gz  barcode, sample of the 16,810 cells of the earlier WT scRNA-seq clock
  atac_multiome_rna.csv.gz     barcode, time_error of the 11,897 WT multiome RNA nuclei
  atac_multiome_atac.csv.gz    barcode, n_features of the 11,678 WT multiome ATAC nuclei. n_features: the
                               promoter windows with a count > 0 (the nonzero values of the row of X of
                               RH_atacFromMulti_240223.WT.annotated.h5ad). The barcodes are those of the
                               obs table of the h5ad file, in its order. The label table has the same order.
  atac_scatac.csv.gz           barcode, cc_phase, time, time_error of the 8,925 scATAC cells

Panel B (AP2XII-9, from cells to profiles). Plain copies of the tables of the item builds
supp/expr-profile-worked-example/ (expr_*) and supp/atac-profile-worked-example/ (atac_*):
points_cells.csv.gz, points_window_means.csv, profiles.csv, summary.csv.

Panel C (the heatmaps). scaling_terms_expression_genes.csv: the gene_id column of
supp/profile-scaling-terms/scaling_terms_expression.csv (the 6,469 genes with a fitted expression
profile). The scaled profile tables are plain copies in data/profiles/ (rnaexpr_scaled_v2.csv.gz,
chraccs_scaled_v2.csv.gz, the "profiles" part of manifest.json).

Panel D (UMIs per cell of the 21 factors). Sources: the tables of the item build
supp/factor-expr-imputed/:

  umi_profile.csv            copy of profile_umi_per_cell.csv (fit, bootstrap band, fitted % of cells with UMI > 0)
  umi_window_means.csv       factor, gene_id, window, time_h, n_cells, umi_per_cell, pct_detected of
                             points_window_means.csv
  total_umi_profile.csv      copy of profile_total_umi.csv
  total_umi_window_means.csv copy of points_total_umi_window_means.csv
  factor_summary.csv         factor, gene_id, family, fig1_label, fig1_row_order of factor_summary.csv

Run:
  uv run python stages/18h_figure_panels_scrna/extract_profiles.py --hunter DIR --figures DIR --profiles DIR
  uv run python stages/18h_figure_panels_scrna/extract_profiles.py --check [--hunter DIR --figures DIR --profiles DIR]

--hunter: the seed_data folder of the label transfer chain (it has label_tables/ and atac_multiome/).
--figures: the folder of the figure build (it has supp/). --profiles: the folder of
rnaexpr_scaled_v2.csv.gz and chraccs_scaled_v2.csv.gz (tgrn-data/profiles). To make the files, give
the three folders. With --check, the script compares each file with manifest.json and, for each
folder that is given, with the file made again from its source. It also checks the files against
each other and against the bundled data. It prints PASS when all checks pass.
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
OUT = DATA / "supp_figures" / "supp_profiles"
MANIFEST = OUT / "manifest.json"
PROFILES = DATA / "profiles"
PROFILE_FILES = ["rnaexpr_scaled_v2.csv.gz", "chraccs_scaled_v2.csv.gz"]
LT = "label_tables"
H5AD = "atac_multiome/RH_atacFromMulti_240223.WT.annotated.h5ad"
EE, AA = "supp/expr-profile-worked-example", "supp/atac-profile-worked-example"
FI = "supp/factor-expr-imputed"

# out name -> (root, source path, kind, selection). kind: cols (keep these columns), copy, h5ad_nfeat
# (the nonzero values per row of X of an h5ad file, with the barcodes of its obs table).
SPEC = {
    "atac_reference_cells.csv.gz": ("hunter", f"{LT}/obs_RH_221220.WT.annotated.csv", "cols", ["", "sample"]),
    "atac_multiome_rna.csv.gz": ("hunter", f"{LT}/obs_RH_gexFromMulti_240223.WT.annotated.csv", "cols",
                                 ["", "time_error"]),
    "atac_multiome_atac.csv.gz": ("hunter", H5AD, "h5ad_nfeat", f"{LT}/obs_RH_atacFromMulti_240223.WT.annotated.csv"),
    "atac_scatac.csv.gz": ("hunter", f"{LT}/obs_Tgondii_ATAC.annotated.csv", "cols",
                           ["", "cc_phase", "time", "time_error"]),
    "expr_points_cells.csv.gz": ("figures", f"{EE}/points_cells.csv.gz", "copy", None),
    "expr_points_window_means.csv": ("figures", f"{EE}/points_window_means.csv", "copy", None),
    "expr_profiles.csv": ("figures", f"{EE}/profiles.csv", "copy", None),
    "expr_summary.csv": ("figures", f"{EE}/summary.csv", "copy", None),
    "atac_points_cells.csv.gz": ("figures", f"{AA}/points_cells.csv.gz", "copy", None),
    "atac_points_window_means.csv": ("figures", f"{AA}/points_window_means.csv", "copy", None),
    "atac_profiles.csv": ("figures", f"{AA}/profiles.csv", "copy", None),
    "atac_summary.csv": ("figures", f"{AA}/summary.csv", "copy", None),
    "scaling_terms_expression_genes.csv": ("figures", "supp/profile-scaling-terms/scaling_terms_expression.csv",
                                           "cols", ["gene_id"]),
    "umi_profile.csv": ("figures", f"{FI}/profile_umi_per_cell.csv", "copy", None),
    "umi_window_means.csv": ("figures", f"{FI}/points_window_means.csv", "cols",
                             ["factor", "gene_id", "window", "time_h", "n_cells", "umi_per_cell", "pct_detected"]),
    "total_umi_profile.csv": ("figures", f"{FI}/profile_total_umi.csv", "copy", None),
    "total_umi_window_means.csv": ("figures", f"{FI}/points_total_umi_window_means.csv", "copy", None),
    "factor_summary.csv": ("figures", f"{FI}/factor_summary.csv", "cols",
                           ["factor", "gene_id", "family", "fig1_label", "fig1_row_order"]),
}
# The factor order of the original grid: supp/_members/factors.csv sorted by fig1_row_order. make()
# checks that it is the order of factor_summary.csv by fig1_row_order, which the stage uses.
MEMBERS = "supp/_members/factors.csv"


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


def _nfeat(src: Path, obs_csv: Path) -> tuple[bytes, dict]:
    import h5py
    with h5py.File(src, "r") as hh:
        X = hh["X"]
        assert X.attrs["encoding-type"] == "csr_matrix"
        ip, data = X["indptr"][:], X["data"][:]
        obs = hh["obs"]
        idx = obs[obs.attrs["_index"]][:].astype(str)
    cs = np.r_[0, np.cumsum(data != 0)]
    n_feat = cs[ip[1:]] - cs[ip[:-1]]                  # as render_new.profiles_atac_transfer counts them
    lab = pd.read_csv(obs_csv, index_col=0)
    assert list(lab.index) == list(idx), "the label table and the h5ad file have different barcodes"
    raw = ("barcode,n_features\n" + "".join(f"{b},{int(n)}\n" for b, n in zip(idx, n_feat))).encode()
    lb = obs_csv.read_bytes()
    return raw, {"barcodes_from": str(obs_csv.name), "barcodes_sha256": sha256(lb), "lines": len(idx) + 1,
                 "sha256_uncompressed": sha256(raw)}


def make(name: str, roots: dict[str, Path]) -> tuple[bytes, dict]:
    """(bytes of the input file, manifest entry)."""
    root, rel, kind, sel = SPEC[name]
    src = roots[root] / rel
    packed = src.read_bytes()
    entry = {"source": rel, "source_root": root, "source_size": len(packed), "source_sha256": sha256(packed),
             "kind": kind}
    if kind == "copy":
        out = packed
    elif kind == "h5ad_nfeat":
        raw, extra = _nfeat(src, roots[root] / sel)
        entry.update(extra)
        out = gzip_bytes(raw)
    else:
        lines = _lines(packed, rel.endswith(".gz"))
        head = lines[0].split(b",")
        idx = [head.index(c.encode()) for c in sel]
        assert all(len(ln.split(b",")) == len(head) for ln in lines[1:]), f"{rel}: ragged lines"
        keep = [b",".join(ln.split(b",")[i] for i in idx) for ln in lines]
        entry["columns"] = sel
        raw = b"\n".join(keep) + b"\n"
        entry["sha256_uncompressed"] = sha256(raw)
        entry["lines"] = len(keep)
        out = gzip_bytes(raw) if name.endswith(".gz") else raw
    entry.update(size=len(out), sha256=sha256(out))
    return out, entry


def member_order(figures: Path) -> None:
    """The factor order of the original grid equals the order of factor_summary.csv by fig1_row_order."""
    m = pd.read_csv(figures / MEMBERS).sort_values("fig1_row_order")
    s = pd.read_csv(figures / FI / "factor_summary.csv").sort_values("fig1_row_order")
    assert list(m["factor"]) == list(s["factor"]), "the factor order differs from the member table"


def write(roots: dict[str, Path]) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    member_order(roots["figures"])
    man = {"script": "stages/18h_figure_panels_scrna/extract_profiles.py", "files": {}, "profiles": {}}
    for name in SPEC:
        out, entry = make(name, roots)
        p = OUT / name
        if p.exists():
            p.unlink()                          # never write into a hard link
        p.write_bytes(out)
        man["files"][name] = entry
        print(f"wrote {p.relative_to(ROOT)} ({len(out):,} bytes)")
    for name in PROFILE_FILES:
        b = (roots["profiles"] / name).read_bytes()
        assert b == (PROFILES / name).read_bytes(), f"data/profiles/{name} is not a copy of the source"
        man["profiles"][f"data/profiles/{name}"] = {"source": name, "source_root": "profiles", "size": len(b),
                                                    "sha256": sha256(b)}
    if MANIFEST.exists():
        MANIFEST.unlink()
    MANIFEST.write_text(json.dumps(man, indent=1) + "\n")
    print(f"wrote {MANIFEST.relative_to(ROOT)}")


def check_data(bad: list[str], notes: list[str]) -> None:
    """The files against each other and against the other manifests of data/."""
    sca = pd.read_csv(OUT / "atac_scatac.csv.gz", index_col=0)
    kept = sca[sca["time_error"] < 0.25]
    if (len(sca), len(kept)) != (8925, 3526) or not sca["cc_phase"].isin(["G1a", "G1b", "S", "M", "C"]).all():
        bad.append("atac_scatac.csv.gz: not 8,925 cells with 3,526 kept, or a phase label is not G1a, G1b, S, M or C")
    pc = pd.read_csv(OUT / "atac_points_cells.csv.gz")
    if list(pc["cell_barcode"]) != list(kept.index):
        bad.append("atac_points_cells.csv.gz: the cells are not the kept cells of atac_scatac.csv.gz, in order")
    elif not (np.array_equal(pc["time_h"], kept["time"].round(5)) and
              np.array_equal(pc["time_error_h"], kept["time_error"].round(5))):
        bad.append("atac_points_cells.csv.gz: time_h or time_error_h is not the time of atac_scatac.csv.gz (5 decimals)")
    else:
        notes.append("atac_points_cells.csv.gz: the 3,526 cells and their times are the kept cells of "
                     "atac_scatac.csv.gz (time error < 0.25 h, 5 decimals)")
    atm = pd.read_csv(OUT / "atac_multiome_atac.csv.gz")
    rna = pd.read_csv(OUT / "atac_multiome_rna.csv.gz", index_col=0)
    ref = pd.read_csv(OUT / "atac_reference_cells.csv.gz", index_col=0)
    got = (len(ref), len(rna), len(atm), int((atm["n_features"] >= 5).sum()))
    if got != (16810, 11897, 11678, 11131):
        bad.append(f"panel A: cells {got}, expected 16,810, 11,897, 11,678 and 11,131 (with >= 5 windows)")
    else:
        notes.append("panel A: 16,810 reference cells, 11,897 multiome RNA nuclei, 11,678 multiome ATAC nuclei "
                     "(11,131 with >= 5 windows), 8,925 scATAC cells (3,526 kept)")
    man = json.loads(MANIFEST.read_text())["profiles"]
    other = {"data/profiles/rnaexpr_scaled_v2.csv.gz": json.loads((PROFILES / "manifest.json").read_text())
             ["source"]["sha256"]}
    fx = DATA / "communities" / "fingerprint_extract" / "manifest.json"
    if fx.is_file():
        src = json.loads(fx.read_text())
        for k, v in src.get("sources", {}).items():
            if k.startswith("profiles/"):
                other.setdefault(f"data/{k}", v["sha256"])
    for k, v in other.items():
        if man.get(k, {}).get("sha256") != v:
            bad.append(f"{k}: sha256 differs from the source sha256 in the other manifests of data/")
    notes.append(f"data/profiles: the sha256 of the copies equal the source sha256 in {len(other)} entries of the "
                 "manifests of data/profiles/ and data/communities/fingerprint_extract/")


def check(roots: dict[str, Path], bad: list[str], notes: list[str]) -> None:
    if not MANIFEST.is_file():
        bad.append(f"{MANIFEST.relative_to(ROOT)}: missing")
        return
    full = json.loads(MANIFEST.read_text())
    man = full["files"]
    if sorted(man) != sorted(SPEC):
        bad.append("manifest.json: the file list differs from the script")
    again = 0
    for name in SPEC:
        p = OUT / name
        if not p.is_file():
            bad.append(f"{p.relative_to(ROOT)}: missing")
            continue
        got = p.read_bytes()
        e = man.get(name, {})
        if sha256(got) != e.get("sha256") or len(got) != e.get("size"):
            bad.append(f"{name}: size or sha256 differs from manifest.json")
        if SPEC[name][0] not in roots:
            continue
        want, we = make(name, roots)
        again += 1
        if we["source_sha256"] != e.get("source_sha256"):
            bad.append(f"{name}: the source {we['source']} differs from the source in manifest.json")
        if want != got:
            bad.append(f"{name}: differs from the file made again from {we['source']}")
    notes.append(f"{len(SPEC)} files: size and sha256 as in manifest.json")
    notes.append(f"{again} files made again from their sources: identical" if again else
                 "no source folder given: the files were not made again from their sources")
    if "figures" in roots:
        member_order(roots["figures"])
        notes.append("factor_summary.csv: the order by fig1_row_order is the order of supp/_members/factors.csv")
    for k, e in full.get("profiles", {}).items():
        p = ROOT / k
        b = p.read_bytes() if p.is_file() else b""
        if sha256(b) != e["sha256"] or len(b) != e["size"]:
            bad.append(f"{k}: missing, or size or sha256 differs from manifest.json")
        elif "profiles" in roots and (roots["profiles"] / e["source"]).read_bytes() != b:
            bad.append(f"{k}: differs from its source")
    notes.append("data/profiles: the two scaled profile tables as in manifest.json"
                 + (", identical to their sources" if "profiles" in roots else ""))
    check_data(bad, notes)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hunter", type=Path, help="seed_data folder of the label transfer chain")
    ap.add_argument("--figures", type=Path, help="folder of the figure build (has supp/)")
    ap.add_argument("--profiles", type=Path, help="folder of rnaexpr_scaled_v2.csv.gz and chraccs_scaled_v2.csv.gz")
    ap.add_argument("--check", action="store_true", help="compare the inputs in data/ with their sources")
    args = ap.parse_args(argv)
    roots = {k: v for k, v in (("hunter", args.hunter), ("figures", args.figures), ("profiles", args.profiles))
             if v is not None}
    if not args.check:
        if len(roots) != 3:
            ap.error("give --hunter, --figures and --profiles to make the files, or --check")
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
