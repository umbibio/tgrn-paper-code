"""Make and check the small inputs of stage 18g (maintainers).

1. The expression profiles of the factors (Fig 1B):

     data/profiles/rnaexpr_scaled_v2_factors.csv.gz
     data/profiles/manifest.json

   The full profile table (rnaexpr_scaled_v2.csv.gz, 9,185 genes x 257 times, 15.6 MB) is not in the
   bundle. The extract holds its header line and the lines of the genes of data/common/factors.csv,
   byte for byte and in the order of the full table. The gzip stream has no file name and no time,
   so the script writes the same bytes each time. manifest.json gives the size and sha256 of the
   source and of the extract.

2. The UMAP coordinates of the Fig 1F elements (a fixed input, not made here):

     data/scrna/umap/fig1f/fig1F_own_wt.csv.gz   (RH_221220.WT)
     data/scrna/umap/fig1f/fig1F_own_kd.csv.gz   (AP2XII-8_RH.KD.2h)

   One row per cell with a phase call: cc_phase and time (from the annotation), stored_x and
   stored_y (the obsm X_2Dumap of the filtered object), and <setting>_x, <setting>_y (UMAPs made
   again from the stored PCA of the object with scanpy, five settings). scanpy is not in this
   repository, so the UMAPs of the settings cannot be made again here. --check compares the other
   columns with the filtered objects (scrna part) and with the annotations (core part).

Run:
  uv run python stages/18g_figure_panels_profiles/extract_inputs.py --profiles DIR
  uv run python stages/18g_figure_panels_profiles/extract_inputs.py --check [--profiles DIR]

DIR holds rnaexpr_scaled_v2.csv.gz. With --check, the script makes the extract again in memory (when
--profiles is given) and compares it with the file in data/. It always checks the extract against
manifest.json and factors.csv. It checks the UMAP inputs against the filtered objects when the scrna
part is in data/, and against the annotations. It prints PASS when all checks pass.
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
PROFILE_SRC = "rnaexpr_scaled_v2.csv.gz"
PROFILE_OUT = DATA / "profiles" / "rnaexpr_scaled_v2_factors.csv.gz"
PROFILE_MANIFEST = DATA / "profiles" / "manifest.json"
FACTORS_CSV = DATA / "common" / "factors.csv"
N_TIMES = 257

UMAP_DIR = DATA / "scrna" / "umap" / "fig1f"
UMAP_SAMPLES = {"wt": "RH_221220.WT", "kd": "AP2XII-8_RH.KD.2h"}
ANNOT = "nodupsPureCCA"


def sha256(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def gzip_bytes(raw: bytes) -> bytes:
    buf = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=buf, mtime=0, compresslevel=9) as gz:
        gz.write(raw)
    return buf.getvalue()


def factor_genes() -> list[str]:
    return list(pd.read_csv(FACTORS_CSV, dtype=str)["gene_id"])


def profile_extract(src: Path) -> tuple[bytes, dict]:
    """(gzip bytes of the extract, manifest)."""
    packed = src.read_bytes()
    lines = gzip.decompress(packed).split(b"\n")
    if lines and lines[-1] == b"":
        lines = lines[:-1]
    header, body = lines[0], lines[1:]
    genes = set(factor_genes())
    keep = [ln for ln in body if ln.split(b",", 1)[0].decode() in genes]
    found = {ln.split(b",", 1)[0].decode() for ln in keep}
    assert found == genes, f"genes not in {src.name}: {sorted(genes - found)}"
    assert len(keep) == len(genes), "a gene has more than one line"
    assert len(header.split(b",")) == N_TIMES + 1, "the header does not have 257 times"
    raw = b"\n".join([header, *keep]) + b"\n"
    out = gzip_bytes(raw)
    manifest = {
        "source": {"file": src.name, "size": len(packed), "sha256": sha256(packed),
                   "genes": len(body), "times": N_TIMES},
        "extract": {"file": PROFILE_OUT.name, "size": len(out), "sha256": sha256(out),
                    "sha256_uncompressed": sha256(raw), "genes": len(keep),
                    "rows": "the genes of data/common/factors.csv, in the order of the source"},
        "script": "stages/18g_figure_panels_profiles/extract_inputs.py",
    }
    return out, manifest


def write_profiles(src_dir: Path) -> None:
    out, manifest = profile_extract(src_dir / PROFILE_SRC)
    PROFILE_OUT.parent.mkdir(parents=True, exist_ok=True)
    if PROFILE_OUT.exists():
        PROFILE_OUT.unlink()                    # never write into a hard link
    PROFILE_OUT.write_bytes(out)
    if PROFILE_MANIFEST.exists():
        PROFILE_MANIFEST.unlink()
    PROFILE_MANIFEST.write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"wrote {PROFILE_OUT.relative_to(ROOT)} ({len(out):,} bytes, {manifest['extract']['genes']} genes) "
          f"and {PROFILE_MANIFEST.relative_to(ROOT)}")


def check_profiles(src_dir: Path | None, bad: list[str], notes: list[str]) -> None:
    if not PROFILE_OUT.is_file() or not PROFILE_MANIFEST.is_file():
        bad.append(f"{PROFILE_OUT.relative_to(ROOT)} or manifest.json: missing")
        return
    got = PROFILE_OUT.read_bytes()
    man = json.loads(PROFILE_MANIFEST.read_text())
    if sha256(got) != man["extract"]["sha256"] or len(got) != man["extract"]["size"]:
        bad.append(f"{PROFILE_OUT.name}: size or sha256 differs from manifest.json")
    raw = gzip.decompress(got)
    if sha256(raw) != man["extract"]["sha256_uncompressed"]:
        bad.append(f"{PROFILE_OUT.name}: the content differs from manifest.json")
    df = pd.read_csv(io.BytesIO(raw), index_col=0)
    if sorted(df.index) != sorted(factor_genes()) or df.shape[1] != N_TIMES:
        bad.append(f"{PROFILE_OUT.name}: {df.shape} rows x times, expected the genes of factors.csv x {N_TIMES}")
    else:
        notes.append(f"{PROFILE_OUT.name}: {len(df)} genes x {N_TIMES} times, as in manifest.json")
    if src_dir is None:
        notes.append("profiles: --profiles not given, the extract was not made again from the source")
        return
    want, wman = profile_extract(src_dir / PROFILE_SRC)
    if wman["source"] != man["source"]:
        bad.append(f"{PROFILE_SRC}: size or sha256 differs from the source in manifest.json")
    if want != got:
        bad.append(f"{PROFILE_OUT.name}: differs from the extract made again from {PROFILE_SRC}")
    else:
        notes.append(f"{PROFILE_OUT.name}: identical to the extract made again from {PROFILE_SRC}")


def _float_close(a, b, atol: float) -> bool:
    a, b = np.asarray(a, float), np.asarray(b, float)
    return a.shape == b.shape and bool(np.all(np.abs(a - b) <= atol))


def check_umap(bad: list[str], notes: list[str]) -> None:
    for key, sample in UMAP_SAMPLES.items():
        path = UMAP_DIR / f"fig1F_own_{key}.csv.gz"
        if not path.is_file():
            bad.append(f"{path.relative_to(ROOT)}: missing")
            continue
        u = pd.read_csv(path, index_col=0)
        ann = pd.read_csv(DATA / "scrna" / "annotations" / f"{sample}.filtered10.annotations.{ANNOT}.csv.gz")
        ann = ann.dropna(subset=["cc_phase"]).set_index("barcodes")
        if not u.index.isin(ann.index).all() or not u.index.is_unique:
            bad.append(f"{path.name}: cells that are not in the annotation of {sample}")
            continue
        a = ann.loc[u.index]
        if not (a["cc_phase"].to_numpy() == u["cc_phase"].to_numpy()).all():
            bad.append(f"{path.name}: cc_phase differs from the annotation")
        # the cache wrote the times with 16 significant digits: a difference of up to 1e-15 h
        if not _float_close(u["time"], a["time"], 1e-15):
            bad.append(f"{path.name}: time differs from the annotation by more than 1e-15 h")
        h5ad = DATA / "scrna" / "h5ad" / f"{sample}.filtered10.h5ad"
        if not h5ad.is_file():
            if set(u.index) != set(ann.index):
                bad.append(f"{path.name}: the cells are not the cells of the annotation with a phase call")
            notes.append(f"{path.name}: {len(u):,} cells, phase and time equal the annotation "
                         "(the scrna part is not in data/, the stored UMAP was not checked)")
            continue
        import anndata as ad
        obj = ad.read_h5ad(h5ad, backed="r")
        keep = obj.obs_names.intersection(ann.index)
        if list(keep) != list(u.index):
            bad.append(f"{path.name}: the cells or their order differ from the filtered object")
            obj.file.close()
            continue
        pos = obj.obs_names.get_indexer(keep)
        xy = np.asarray(obj.obsm["X_2Dumap"])[pos]
        obj.file.close()
        # the CSV holds the float32 values of X_2Dumap as text, read here as float64
        same = (np.float32(u["stored_x"].to_numpy()) == xy[:, 0].astype(np.float32)).all() and \
            (np.float32(u["stored_y"].to_numpy()) == xy[:, 1].astype(np.float32)).all()
        if not same:
            bad.append(f"{path.name}: stored_x, stored_y differ from obsm X_2Dumap of {h5ad.name}")
        else:
            notes.append(f"{path.name}: {len(u):,} cells; the cells, cc_phase, time and the stored UMAP equal "
                         f"the annotation and {h5ad.name}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--profiles", type=Path, help="folder of rnaexpr_scaled_v2.csv.gz")
    ap.add_argument("--check", action="store_true", help="compare the inputs in data/ with their sources")
    args = ap.parse_args(argv)
    if not args.check:
        if args.profiles is None:
            ap.error("give --profiles DIR to make the extract, or --check")
        write_profiles(args.profiles)
        return 0
    bad, notes = [], []
    check_profiles(args.profiles, bad, notes)
    check_umap(bad, notes)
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
