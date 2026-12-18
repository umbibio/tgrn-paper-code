"""Build and check the combined scRNA-seq object data/scrna/tgrn_scrna.h5ad (maintainers).

The object joins the 22 filtered objects (<library>.filtered10.h5ad, 21 knockdowns and RH WT) and the
per-cell files of the core part into one AnnData file:

  X       the raw counts (UMIs) of all 249,877 cells, CSR, uint16. The doublets are in it
  obs     library, barcode, factor, condition, the obs columns of each filtered object, the doublet
          calls (data/scrna/doublets/), the annotation (data/scrna/annotations/, singlets only), and the
          flags used_in_networks and in_shared_space
  obsm    X_scvi (data/scrna/embedding/), X_umap_shared (data/scrna/umap/shared_umap_cells.csv.gz),
          X_umap_library (data/scrna/umap/per_library/), X_2Dumap (the obsm of each filtered object)
  var     the union of the genes of the 22 objects. Each library keeps the order of its object
  varm    in_library: the genes of each filtered object
  uns     libraries, library_var (the var table of each object), fields (the field dictionary) and
          provenance (the sources with their size and sha256, the build script and the build date)

The layers counts_log1p and counts_normt_log1p_scale (and X) of the filtered objects are not in the
object. docs/DATA.md gives the recipe that makes them again, and --check tests it on each library.

The build reads each filtered object one at a time and writes the counts in parts with h5py, so it
needs less than 1 GB of memory. The output is the same bytes for the same inputs: h5py writes no
time stamps, and the build date is the constant BUILD_DATE. It writes a temporary file and then
replaces the target, so a hard link at the target is never changed.

Run:
  uv run python scripts/build_scrna_h5ad.py --h5ad DIR [--out PATH]
  uv run python scripts/build_scrna_h5ad.py --check [--h5ad DIR] [--out PATH]

DIR holds the 22 filtered objects. --check compares the object with the core files and, with --h5ad,
with the 22 filtered objects: the counts of each cell and gene, the obs columns, the var tables, the
stored UMAP and the normalization recipe. It prints PASS when all checks pass.
"""
from __future__ import annotations

import argparse
import hashlib
import heapq
import importlib.util
import os
import resource
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from anndata.io import read_elem, write_elem

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from tgrn_paper import scrna as S  # noqa: E402

DATA = ROOT / "data"
SCRNA = DATA / "scrna"
OUT = SCRNA / "tgrn_scrna.h5ad"
BUILD_SCRIPT = "scripts/build_scrna_h5ad.py"
BUILD_DATE = "2026-12-18"
ANNOT = "nodupsPureCCA"
TIME_ERROR_MAX = 0.25
INDUCTION_H = 2.0               # the knockdown libraries: 2 h of auxin (IAA), "<factor>_RH.KD.2h"
COUNT_DTYPE = np.uint16
CHUNK = 1 << 18                 # elements per chunk of X/data and X/indices
GZIP = dict(compression="gzip", compression_opts=4, shuffle=True)
TARGET_SUM = 1e4                # normalize_total of the filtered objects

# stage 17c gives the libraries in table order with the factor and the SRA accessions
_spec = importlib.util.spec_from_file_location("stage17c_run", ROOT / "stages" / "17c_tables_scrna" / "run.py")
T17C = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(T17C)

DOUBLET_COLS = ["scrublet_label", "scrublet_score", "scDblFinder_label", "scDblFinder_score", "singlet"]
ANNOT_COLS = ["cc_phase", "cc_phase_proportion", "pseudotime", "pseudotime_error", "time", "time_error"]
LIB_COLS = ["library", "barcode", "factor", "condition", "hours_after_induction", "sra_library_ID", "sra_run",
            "biosample"]
FLAG_COLS = ["used_in_networks", "in_shared_space"]
CATEGORICAL = ["factor", "condition", "sra_library_ID", "sra_run", "biosample", "scrublet_label",
               "scDblFinder_label", "cc_phase"]

# ---------------------------------------------------------------- field dictionary (uns["fields"])
ORIGINAL_OBS = {
    "n_reads": ("Reads with the cell barcode in the BAM file of Cell Ranger (BAM-QC).", "reads"),
    "mean_mapq": ("Mean mapping quality (MAPQ) of the reads of the cell (BAM-QC).", ""),
    "std_mapq": ("Standard deviation of the mapping quality (BAM-QC).", ""),
    "mean_base_qual": ("Mean base quality of the reads (BAM-QC).", "Phred"),
    "std_base_qual": ("Standard deviation of the base quality (BAM-QC).", "Phred"),
    "mean_clip_frac": ("Mean fraction of soft-clipped bases per read (BAM-QC).", "fraction"),
    "std_clip_frac": ("Standard deviation of the fraction of soft-clipped bases (BAM-QC).", "fraction"),
    "frac_clipped": ("Fraction of reads with soft clipping (BAM-QC).", "fraction"),
    "frac_clip5": ("Fraction of reads clipped at the 5' end (BAM-QC).", "fraction"),
    "frac_clip3": ("Fraction of reads clipped at the 3' end (BAM-QC).", "fraction"),
    "frac_multimapper": ("Fraction of multimapping reads (BAM-QC).", "fraction"),
    "mean_nm": ("Mean number of mismatches per read (NM tag, BAM-QC).", "mismatches"),
    "n_genes_by_counts": ("Genes with at least one UMI in the cell (genes of the library).", "genes"),
    "total_counts": ("UMIs of the cell (genes of the library). The row sum of X.", "UMIs"),
    "n_genes": ("Genes with at least one UMI in the cell, stored by an earlier step of the processing. It differs "
                "from n_genes_by_counts in about 3% of the cells.", "genes"),
    "barcode_rank": ("Rank of the barcode by UMI count before the quality filter (1 = most UMIs, ties get the mean "
                     "rank).", "rank"),
    "qc_score": ("Quality score q of the final filter. All cells have q > 0.9.", "0 to 1"),
    "gmm_label": ("Component of the Gaussian mixture of the quality prefilter: 0 is the cell component (all cells "
                  "here).", ""),
    "selected": ("Candidate cell of the prefilter: gmm_label 0, more than 100 UMIs and q > 0 (all cells here).", ""),
    "leiden": ("Leiden cluster of the cell within its library (not comparable between libraries).", ""),
    "qc_lvl": ("Quality level: .9 for q in (0.90, 0.95], .95 for q in (0.95, 1].", ""),
}
FIELDS = [
    ("X", "X", "Raw UMI counts, cells x genes, sparse CSR, unsigned 16-bit integers. A gene that is not in the "
     "gene set of a library (varm in_library) has no count in that library.", "UMIs"),
    ("obs", "index", "Cell name, <library>:<barcode>. Unique in the file.", ""),
    ("obs", "library", "Library name, as in the per_cell_tables workbook.", ""),
    ("obs", "barcode", "Cell barcode with the -1 suffix, unique within a library.", ""),
    ("obs", "factor", "Knocked-down factor of the library. WT for the wild-type library RH_221220.WT.", ""),
    ("obs", "condition", "KD (knockdown) or WT (wild type).", ""),
    ("obs", "hours_after_induction", "Hours of auxin (IAA) treatment before the cells were collected. 2 for "
     "each knockdown, empty for WT.", "h"),
    ("obs", "sra_library_ID", "Library name of the SRA record in BioProject PRJNA1573244 (empty for AP2XII-8).", ""),
    ("obs", "sra_run", "SRA run accession of the raw data of the library (AP2XII-8: SRR25532658 in BioProject "
     "PRJNA1002574).", ""),
    ("obs", "biosample", "BioSample accession of the SRA record (empty for AP2XII-8).", ""),
    *[("obs", k, v, u) for k, (v, u) in ORIGINAL_OBS.items()],
    ("obs", "scrublet_label", "Doublet call by Scrublet: singlet or doublet.", ""),
    ("obs", "scrublet_score", "Doublet score from Scrublet.", "0 to 1"),
    ("obs", "scDblFinder_label", "Doublet call by scDblFinder: singlet or doublet.", ""),
    ("obs", "scDblFinder_score", "Doublet score from scDblFinder.", "0 to 1"),
    ("obs", "singlet", "True if Scrublet and scDblFinder both call singlet. The paper removed the other cells.", ""),
    ("obs", "cc_phase", "Cell-cycle phase (G1a, G1b, S, M, C) transferred from the WT reference. Empty for doublets "
     "and for singlets without enough reference neighbors.", ""),
    ("obs", "cc_phase_proportion", "Connectivity-weighted share of the assigned phase among the reference "
     "neighbors. Empty for doublets.", "0 to 1"),
    ("obs", "pseudotime", "Periodic pseudotime. Empty for doublets.", "0 to 1"),
    ("obs", "pseudotime_error", "Weighted standard error of the pseudotime. Empty for doublets.", ""),
    ("obs", "time", "Cell-cycle time, 0 to 6 h. Empty for doublets.", "h"),
    ("obs", "time_error", "Weighted standard error of the cell-cycle time. Empty for doublets.", "h"),
    ("obs", "used_in_networks", "True for a singlet with a time error below 0.25 h: the cells of the pooled "
     "differential expression and of the networks.", ""),
    ("obs", "in_shared_space", "True if the cell is in the shared scVI embedding of the 22 libraries "
     "(obsm X_scvi, X_umap_shared and X_umap_library have values).", ""),
    ("obsm", "X_scvi", "Shared scVI embedding of the 22 libraries, 10 dimensions. NaN for cells that are not in the "
     "shared space.", ""),
    ("obsm", "X_umap_shared", "Shared UMAP of the 22 libraries, 2 dimensions. NaN for cells that are not in the "
     "shared space.", ""),
    ("obsm", "X_umap_library", "UMAP of the library alone (axes arbitrary), 2 dimensions, as in the "
     "per_cell_tables workbook. NaN for cells that are not in the shared space.", ""),
    ("obsm", "X_2Dumap", "UMAP stored in the filtered object of the library, all cells (the stored UMAP of the "
     "Fig 1F elements).", ""),
    ("var", "index", "Gene ID (ToxoDB, TGME49_...).", ""),
    ("var", "gene_ids", "Gene ID, as in the filtered objects.", ""),
    ("var", "feature_types", "Feature type of Cell Ranger (Gene Expression).", ""),
    ("varm", "in_library", "Table of genes x libraries. True if the gene is in the filtered object of the library.",
     ""),
    ("uns", "libraries", "One row per library: factor, condition, accessions, numbers of cells and genes.", ""),
    ("uns", "library_var", "The var table of each filtered object (gene statistics of the library). std is the "
     "scale factor of the normalization recipe.", ""),
    ("uns", "fields", "This table.", ""),
    ("uns", "provenance", "Source files with their size and sha256, the build script and the build date.", ""),
]


# ---------------------------------------------------------------- helpers
def sha256_file(path: Path) -> str:
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def peak_mb() -> float:
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024


def core_paths(name: str) -> dict[str, Path]:
    return {
        "doublets": SCRNA / "doublets" / f"{name}.filtered10.doublets.csv.gz",
        "annotations": SCRNA / "annotations" / f"{name}.filtered10.annotations.{ANNOT}.csv.gz",
        "embedding": SCRNA / "embedding" / f"{name}.filtered10.shared_embedding.csv.gz",
        "umap_library": SCRNA / "umap" / "per_library" / f"{name}.csv",
    }


SHARED_UMAP = SCRNA / "umap" / "shared_umap_cells.csv.gz"


def libraries() -> list[dict]:
    """The 22 libraries in the order of the per_cell_tables workbook (WT first)."""
    out = []
    for lib in T17C.Libraries():
        wt = lib["library"] == T17C.WT_LIBRARY
        out.append(dict(library=lib["library"], dataset=T17C.WT_FACTOR if wt else lib["raw"],
                        factor="WT" if wt else lib["factor"], condition="WT" if wt else "KD",
                        hours_after_induction=np.nan if wt else INDUCTION_H,
                        sra_library_ID=lib["sra_library_ID"], sra_run=lib["sra_run"], biosample=lib["biosample"]))
    return out


def read_original(path: Path, counts: bool = True) -> dict:
    """obs, var, X_2Dumap and (optional) the counts layer (CSC arrays) of a filtered object."""
    with h5py.File(path, "r") as f:
        out = dict(obs=read_elem(f["obs"]), var=read_elem(f["var"]), umap=f["obsm/X_2Dumap"][:])
        if counts:
            c = f["layers/counts"]
            if c.attrs["encoding-type"] != "csc_matrix":
                raise ValueError(f"{path.name}: the counts layer is not CSC")
            out["counts"] = sp.csc_matrix((c["data"][:], c["indices"][:], c["indptr"][:]),
                                          shape=tuple(c.attrs["shape"]))
    return out


def gene_order(gene_lists: list[list[str]]) -> list[str]:
    """One order of the union of the genes that keeps the order of each list (a topological sort of the
    neighbor pairs). Ties go to the gene seen first (library order, then position), so the result is fixed."""
    first: dict[str, tuple[int, int]] = {}
    after: dict[str, set[str]] = {}
    indeg: dict[str, int] = {}
    for li, genes in enumerate(gene_lists):
        for pos, g in enumerate(genes):
            first.setdefault(g, (li, pos))
            after.setdefault(g, set())
            indeg.setdefault(g, 0)
        for a, b in zip(genes, genes[1:]):
            if b not in after[a]:
                after[a].add(b)
                indeg[b] += 1
    heap = [(first[g], g) for g, d in indeg.items() if d == 0]
    heapq.heapify(heap)
    out = []
    while heap:
        _, g = heapq.heappop(heap)
        out.append(g)
        for b in after[g]:
            indeg[b] -= 1
            if indeg[b] == 0:
                heapq.heappush(heap, (first[b], b))
    if len(out) != len(first):
        raise ValueError("the gene orders of the filtered objects conflict: no common order")
    pos = {g: i for i, g in enumerate(out)}
    for genes in gene_lists:
        if not all(pos[a] < pos[b] for a, b in zip(genes, genes[1:])):
            raise ValueError("the common gene order does not keep the order of a library")
    return out


def read_core(lib: dict, shared: pd.DataFrame) -> dict:
    p = core_paths(lib["library"])
    dbl = pd.read_csv(p["doublets"], index_col=0)
    ann = pd.read_csv(p["annotations"], index_col=0, dtype={"cc_phase": str})
    emb = pd.read_csv(p["embedding"], index_col=0)
    lu = pd.read_csv(p["umap_library"], index_col=0)
    sh = shared[shared["dataset"] == lib["dataset"]]
    sh = sh.set_axis([i.rsplit("_", 1)[0] for i in sh.index])
    return dict(dbl=dbl, ann=ann, emb=emb, lu=lu, sh=sh)


def per_cell(lib: dict, obs: pd.DataFrame, umap: np.ndarray, core: dict) -> tuple[pd.DataFrame, dict]:
    """obs columns and obsm arrays of one library, in the order of its filtered object."""
    name = lib["library"]
    dbl, ann, emb, lu, sh = core["dbl"], core["ann"], core["emb"], core["lu"], core["sh"]
    bc = obs.index
    if not bc.is_unique:
        raise ValueError(f"{name}: a barcode occurs twice in the filtered object")
    if set(dbl.index) != set(bc) or dbl.index.has_duplicates:
        raise ValueError(f"{name}: the doublet calls do not have the cells of the filtered object")
    if dbl["singlet"].dtype != bool or set(ann.index) != set(dbl.index[dbl["singlet"]]) or ann.index.has_duplicates:
        raise ValueError(f"{name}: the annotation rows are not the singlets")
    if set(emb.index) != set(sh.index) or set(lu.index) != set(sh.index) or not set(sh.index) <= set(ann.index):
        raise ValueError(f"{name}: the embedding, the shared UMAP and the library UMAP have different cells, or "
                         "cells that are not annotated singlets")
    if emb.shape[1] != 10 or emb.index.has_duplicates or sh.index.has_duplicates or lu.index.has_duplicates:
        raise ValueError(f"{name}: the embedding does not have 10 dimensions, or a cell occurs twice")
    df = pd.DataFrame(index=pd.Index([f"{name}:{b}" for b in bc]))
    for k in LIB_COLS:
        df[k] = bc.to_numpy() if k == "barcode" else lib[k]
    df["barcode"] = df["barcode"].astype(str)
    for c in obs.columns:
        df[c] = obs[c].to_numpy() if not isinstance(obs[c].dtype, pd.CategoricalDtype) else obs[c].astype(str).to_numpy()
    d = dbl.reindex(bc)
    for c in DOUBLET_COLS:
        df[c] = d[c].to_numpy()
    a = ann.reindex(bc)
    for c in ANNOT_COLS:
        df[c] = a[c].to_numpy()
    df["used_in_networks"] = (df["singlet"] & (df["time_error"] < TIME_ERROR_MAX)).to_numpy(bool)
    df["in_shared_space"] = bc.isin(sh.index)
    n = len(bc)
    obsm = {
        "X_scvi": emb.reindex(bc).to_numpy(np.float32),
        "X_umap_shared": sh[["UMAP1", "UMAP2"]].reindex(bc).to_numpy(np.float64),
        "X_umap_library": lu[["lib_umap_1", "lib_umap_2"]].reindex(bc).to_numpy(np.float32),
        "X_2Dumap": np.asarray(umap, dtype=np.float32),
    }
    for k, v in obsm.items():
        if v.shape[0] != n:
            raise ValueError(f"{name}: obsm {k} has {v.shape[0]} rows, not {n}")
    return df, obsm


def finish_obs(frames: list[pd.DataFrame], libs: list[dict], originals: dict[str, pd.DataFrame]) -> pd.DataFrame:
    obs = pd.concat(frames)
    if not obs.index.is_unique:
        raise ValueError("the cell names <library>:<barcode> are not unique")
    obs["library"] = pd.Categorical(obs["library"], categories=[lib["library"] for lib in libs])
    for c in CATEGORICAL:
        cats = [x for x in pd.unique(obs[c].dropna())]
        if c == "factor":
            cats = ["WT", *sorted(x for x in cats if x != "WT")]
        elif c == "condition":
            cats = ["WT", "KD"]
        elif c == "cc_phase":
            cats = [p for p in ("G1a", "G1b", "S", "M", "C") if p in cats] + sorted(set(cats) - {"G1a", "G1b", "S", "M", "C"})
        else:
            cats = sorted(cats)
        obs[c] = pd.Categorical(obs[c], categories=cats)
    # the categorical obs columns of the filtered objects: the union of their categories, in their order
    one = next(iter(originals.values()))
    for c in one.columns:
        if isinstance(one[c].dtype, pd.CategoricalDtype):
            cats, ordered = [], bool(one[c].cat.ordered)
            for o in originals.values():
                cats += [str(x) for x in o[c].cat.categories if str(x) not in cats]
            if c == "leiden":
                cats = sorted(cats, key=int)
            obs[c] = pd.Categorical(obs[c], categories=cats, ordered=ordered)
    obs["hours_after_induction"] = obs["hours_after_induction"].astype(np.float64)
    for c in ("barcode",):
        obs[c] = obs[c].astype(str)
    obs.index = obs.index.astype(str)
    return obs


# ---------------------------------------------------------------- build
def build(h5ad_dir: Path, out: Path) -> None:
    t0 = time.time()
    libs = libraries()
    paths = {lib["library"]: h5ad_dir / f"{lib['library']}.filtered10.h5ad" for lib in libs}
    missing = [p.name for p in paths.values() if not p.is_file()]
    if missing:
        raise SystemExit(f"{len(missing)} filtered object(s) not in {h5ad_dir}, first: {missing[0]}")

    # pass 1: genes, cells and non-zero values of each object
    gene_lists, n_cells, nnz, var_tables = [], {}, {}, {}
    for lib in libs:
        with h5py.File(paths[lib["library"]], "r") as f:
            var = read_elem(f["var"])
            n_cells[lib["library"]] = int(f["layers/counts"].attrs["shape"][0])
            nnz[lib["library"]] = int(f["layers/counts/data"].shape[0])
        if not (var.index == var["gene_ids"]).all() or not var.index.is_unique:
            raise ValueError(f"{lib['library']}: the var index is not the unique gene_ids")
        gene_lists.append(list(var.index))
        var_tables[lib["library"]] = var
    genes = gene_order(gene_lists)
    gpos = pd.Index(genes)
    n_obs, n_nnz = sum(n_cells.values()), sum(nnz.values())
    if n_nnz >= 2 ** 31:
        raise ValueError("too many non-zero values for int32 indices")
    print(f"{len(libs)} libraries, {n_obs:,} cells, {len(genes):,} genes (union), {n_nnz:,} non-zero counts",
          flush=True)

    shared = pd.read_csv(SHARED_UMAP, index_col=0)
    sources = []
    frames, obsm_parts, originals = [], {}, {}
    tmp = out.with_name(out.name + ".part")
    tmp.unlink(missing_ok=True)
    with h5py.File(tmp, "w") as f:
        f.attrs["encoding-type"] = "anndata"
        f.attrs["encoding-version"] = "0.1.0"
        x = f.create_group("X")
        x.attrs["encoding-type"] = "csr_matrix"
        x.attrs["encoding-version"] = "0.1.0"
        x.attrs["shape"] = np.array([n_obs, len(genes)], dtype=np.int64)
        d_data = x.create_dataset("data", shape=(n_nnz,), dtype=COUNT_DTYPE, chunks=(CHUNK,), **GZIP)
        d_ind = x.create_dataset("indices", shape=(n_nnz,), dtype=np.int32, chunks=(CHUNK,), **GZIP)
        indptr = np.zeros(n_obs + 1, dtype=np.int32)
        row, pos = 0, 0
        for lib in libs:
            name = lib["library"]
            src = paths[name]
            o = read_original(src)
            counts = o["counts"]
            if counts.shape != (len(o["obs"]), len(o["var"])) or (o["var"].index != var_tables[name].index).any():
                raise ValueError(f"{name}: the counts layer does not match obs and var")
            data = counts.data
            if not (np.array_equal(data, np.round(data)) and data.min() > 0 and data.max() <= np.iinfo(COUNT_DTYPE).max):
                raise ValueError(f"{name}: the counts are not whole numbers from 1 to {np.iinfo(COUNT_DTYPE).max}")
            csr = counts.tocsr()
            csr.sort_indices()
            col = gpos.get_indexer(o["var"].index)
            ind = col[csr.indices].astype(np.int32)
            k = csr.nnz
            d_data[pos:pos + k] = csr.data.astype(COUNT_DTYPE)
            d_ind[pos:pos + k] = ind
            indptr[row + 1:row + 1 + csr.shape[0]] = pos + csr.indptr[1:]
            row += csr.shape[0]
            pos += k
            df, om = per_cell(lib, o["obs"], o["umap"], read_core(lib, shared))
            frames.append(df)
            originals[name] = o["obs"].iloc[:0]
            for key, v in om.items():
                obsm_parts.setdefault(key, []).append(v)
            sources.append(dict(path=src.name, role=f"filtered object of {name}", size=src.stat().st_size,
                                sha256=sha256_file(src)))
            for role, p in core_paths(name).items():
                sources.append(dict(path=p.relative_to(ROOT).as_posix(), role=f"{role} of {name}",
                                    size=p.stat().st_size, sha256=sha256_file(p)))
            print(f"  {name}: {csr.shape[0]:,} cells, {csr.shape[1]:,} genes, {k:,} non-zero, "
                  f"peak RAM {peak_mb():.0f} MB", flush=True)
            del o, counts, csr, ind, data
        if row != n_obs or pos != n_nnz:
            raise ValueError("the cells or the non-zero values do not add up")
        x.create_dataset("indptr", data=indptr, **GZIP)

        obs = finish_obs(frames, libs, originals)
        in_lib = pd.DataFrame({lib["library"]: gpos.isin(var_tables[lib["library"]].index) for lib in libs},
                              index=gpos)
        var = pd.DataFrame({"gene_ids": gpos.to_numpy(), "feature_types": "Gene Expression"}, index=gpos)
        ft = pd.concat([v["feature_types"].astype(str) for v in var_tables.values()]).unique()
        if list(ft) != ["Gene Expression"]:
            raise ValueError(f"feature_types other than Gene Expression: {ft}")
        var["feature_types"] = pd.Categorical(var["feature_types"])
        var["gene_ids"] = var["gene_ids"].astype(str)
        var.index = var.index.astype(str)
        sources.append(dict(path=SHARED_UMAP.relative_to(ROOT).as_posix(), role="shared UMAP of the 22 libraries",
                            size=SHARED_UMAP.stat().st_size, sha256=sha256_file(SHARED_UMAP)))
        lib_table = pd.DataFrame([{
            "library": lib["library"], "factor": lib["factor"], "condition": lib["condition"],
            "hours_after_induction": lib["hours_after_induction"],
            "sra_library_ID": lib["sra_library_ID"] or "", "sra_run": lib["sra_run"] or "",
            "biosample": lib["biosample"] or "",
            "n_cells": int(n_cells[lib["library"]]), "n_genes": len(var_tables[lib["library"]]),
            "n_singlets": int(obs.loc[obs["library"] == lib["library"], "singlet"].sum()),
            "n_used_in_networks": int(obs.loc[obs["library"] == lib["library"], "used_in_networks"].sum()),
            "n_in_shared_space": int(obs.loc[obs["library"] == lib["library"], "in_shared_space"].sum()),
            "source_file": paths[lib["library"]].name,
        } for lib in libs]).set_index("library")
        lib_table.index = lib_table.index.astype(str)
        fields = pd.DataFrame(FIELDS, columns=["slot", "field", "meaning", "units"])
        for c in fields.columns:
            fields[c] = fields[c].astype(str)
        if set(fields.loc[fields["slot"] == "obs", "field"]) - {"index"} != set(obs.columns):
            raise ValueError("the field dictionary and the obs columns differ: "
                             f"{set(fields.loc[fields['slot'] == 'obs', 'field']) ^ set(obs.columns)}")
        src = pd.DataFrame(sources)
        src["size"] = src["size"].astype(np.int64)
        for c in ("path", "role", "sha256"):
            src[c] = src[c].astype(str)
        uns = {
            "libraries": lib_table,
            "library_var": {lib["library"]: var_tables[lib["library"]] for lib in libs},
            "fields": fields,
            "provenance": {
                "build_script": BUILD_SCRIPT, "build_date": BUILD_DATE,
                "code": "https://github.com/umbibio/tgrn-paper-code",
                "note": "X holds the counts layer of each filtered object. The other layers are not stored. "
                        "docs/DATA.md gives the recipe that makes them again.",
                "sources": src,
            },
        }
        kw = dict(dataset_kwargs=dict(compression="gzip", compression_opts=4))
        write_elem(f, "layers", {})
        write_elem(f, "obs", obs, **kw)
        write_elem(f, "obsm", {k: np.concatenate(v) for k, v in obsm_parts.items()}, **kw)
        write_elem(f, "obsp", {})
        write_elem(f, "var", var, **kw)
        write_elem(f, "varm", {"in_library": in_lib}, **kw)
        write_elem(f, "varp", {})
        write_elem(f, "uns", uns, **kw)
    os.replace(tmp, out)  # never write into the old file: it can be a hard link
    print(f"wrote {out} ({out.stat().st_size:,} bytes) in {time.time() - t0:.0f}s, peak RAM {peak_mb():.0f} MB",
          flush=True)


# ---------------------------------------------------------------- normalization recipe (as in docs/DATA.md)
def recipe_layers(counts: sp.csr_matrix, total_counts: np.ndarray, std: np.ndarray) -> tuple[sp.csr_matrix, sp.csr_matrix]:
    """counts_log1p and counts_normt_log1p_scale of one library from its counts (the recipe of docs/DATA.md).

    counts: CSR, float32, cells x genes. total_counts: obs total_counts (float32). std: the std column of the
    var table of the library, in the order of the columns of counts (float64)."""
    log1p = counts.copy()
    log1p.data = np.log1p(log1p.data)
    rows = np.repeat(np.arange(counts.shape[0]), np.diff(counts.indptr))
    size = np.asarray(total_counts, dtype=np.float32) / np.float32(TARGET_SUM)
    scaled = counts.copy()
    scaled.data = np.log1p(counts.data / size[rows])
    scaled.data = (scaled.data / std[scaled.indices]).astype(np.float32)
    return log1p, scaled


# ---------------------------------------------------------------- check
def same_series(a: pd.Series, b: pd.Series) -> bool:
    """Same values and kind. Categoricals compare as strings. Floats compare bit for bit, NaN equals NaN."""
    if isinstance(a.dtype, pd.CategoricalDtype) or isinstance(b.dtype, pd.CategoricalDtype):
        return list(a.astype(object).where(a.notna(), None)) == list(b.astype(object).where(b.notna(), None))
    if a.dtype != b.dtype:
        return False
    x, y = a.to_numpy(), b.to_numpy()
    if x.dtype.kind == "f":
        return np.array_equal(x, y, equal_nan=True)
    return np.array_equal(x, y)


def check(h5ad_dir: Path | None, out: Path) -> int:
    t0 = time.time()
    bad, notes = [], []
    libs = libraries()
    with h5py.File(out, "r") as f:
        obs = read_elem(f["obs"])
        var = read_elem(f["var"])
        obsm = {k: f["obsm"][k][:] for k in f["obsm"]}
        in_lib = read_elem(f["varm/in_library"])
        uns_lib = read_elem(f["uns/libraries"])
        lib_var = read_elem(f["uns/library_var"])
        fields = read_elem(f["uns/fields"])
        src = read_elem(f["uns/provenance/sources"])
        x = f["X"]
        xinfo = dict(enc=x.attrs["encoding-type"], shape=tuple(x.attrs["shape"]), dtype=x["data"].dtype,
                     comp=x["data"].compression)
        indptr = x["indptr"][:].astype(np.int64)
    n = len(obs)
    # layout
    if xinfo["enc"] != "csr_matrix" or xinfo["shape"] != (n, len(var)) or xinfo["dtype"] != COUNT_DTYPE:
        bad.append(f"X is not a {COUNT_DTYPE.__name__} CSR matrix of the obs and var shape: {xinfo}")
    if not obs.index.is_unique or list(obs.index) != [f"{a}:{b}" for a, b in zip(obs["library"], obs["barcode"])]:
        bad.append("obs_names are not the unique <library>:<barcode>")
    if list(obs["library"].cat.categories) != [lib["library"] for lib in libs]:
        bad.append("the libraries are not the 22 libraries in table order")
    if list(in_lib.columns) != [lib["library"] for lib in libs] or list(in_lib.index) != list(var.index):
        bad.append("varm in_library does not have one column per library and one row per gene")
    if set(fields.loc[fields["slot"] == "obs", "field"]) - {"index"} != set(obs.columns) or \
            set(fields.loc[fields["slot"] == "obsm", "field"]) != set(obsm):
        bad.append("the field dictionary does not describe each obs column and obsm key")
    for k, v in obsm.items():
        if v.shape[0] != n:
            bad.append(f"obsm {k} does not have one row per cell")
    sha = dict(zip(src["path"], src["sha256"]))
    shared = pd.read_csv(SHARED_UMAP, index_col=0)
    for p in [SHARED_UMAP] + [q for lib in libs for q in core_paths(lib["library"]).values()]:
        rel = p.relative_to(ROOT).as_posix()
        if sha.get(rel) != sha256_file(p):
            bad.append(f"{rel}: its sha256 differs from uns provenance (the core file changed, build again)")
    notes.append(f"X: CSR {xinfo['dtype']}, {xinfo['comp']}, {n:,} cells x {len(var):,} genes, "
                 f"{int(indptr[-1]):,} non-zero")

    gene_lists = []
    for lib in libs:
        name = lib["library"]
        rows = S.library_rows(name, out)
        o = obs.iloc[rows]
        core = read_core(lib, shared)
        # library fields
        for k in ("factor", "condition", "sra_library_ID", "sra_run", "biosample"):
            want = lib[k]
            got = o[k].astype(object).where(o[k].notna(), None).unique()
            if list(got) != [want]:
                bad.append(f"{name}: obs {k} is {list(got)}, not {want!r}")
        if not np.array_equal(o["hours_after_induction"].to_numpy(), np.full(len(o), lib["hours_after_induction"]),
                              equal_nan=True):
            bad.append(f"{name}: obs hours_after_induction differs")
        # joined fields against the core files (the expected frame is built again from the core files)
        bc = pd.Index(o["barcode"].astype(str))
        dbl, ann = core["dbl"], core["ann"]
        if set(dbl.index) != set(bc):
            bad.append(f"{name}: the cells are not the cells of the doublet calls")
            continue
        for c in DOUBLET_COLS:
            if not same_series(o[c].reset_index(drop=True), dbl[c].reindex(bc).reset_index(drop=True)):
                bad.append(f"{name}: obs {c} differs from the doublet calls")
        a = ann.reindex(bc)
        for c in ANNOT_COLS:
            if not same_series(o[c].reset_index(drop=True), a[c].reset_index(drop=True)):
                bad.append(f"{name}: obs {c} differs from the annotation")
        net = (dbl["singlet"].reindex(bc) & (a["time_error"] < TIME_ERROR_MAX)).to_numpy(bool)
        if not np.array_equal(o["used_in_networks"].to_numpy(bool), net):
            bad.append(f"{name}: used_in_networks is not singlet and time_error < {TIME_ERROR_MAX}")
        sh = core["sh"]
        ins = bc.isin(sh.index)
        if not np.array_equal(o["in_shared_space"].to_numpy(bool), ins):
            bad.append(f"{name}: in_shared_space differs from the shared UMAP cells")
        for key, frame, cols, dt in (("X_scvi", core["emb"], list(core["emb"].columns), np.float32),
                                     ("X_umap_shared", sh, ["UMAP1", "UMAP2"], np.float64),
                                     ("X_umap_library", core["lu"], ["lib_umap_1", "lib_umap_2"], np.float32)):
            got = obsm[key][rows]
            want = frame[cols].reindex(bc).to_numpy(dt)
            if got.dtype != dt or not np.array_equal(got, want, equal_nan=True) or np.isnan(got[ins]).any() \
                    or not np.isnan(got[~ins]).all():
                bad.append(f"{name}: obsm {key} differs from the core file")
        # the library table of uns
        u = uns_lib.loc[name]
        if (int(u["n_cells"]), int(u["n_singlets"]), int(u["n_used_in_networks"]), int(u["n_in_shared_space"])) != \
                (len(o), int(o["singlet"].sum()), int(net.sum()), int(ins.sum())) or \
                int(u["n_genes"]) != int(in_lib[name].sum()) or len(lib_var[name]) != int(in_lib[name].sum()):
            bad.append(f"{name}: uns libraries or library_var differ from obs and varm")
        gene_lists.append(list(var.index[in_lib[name].to_numpy(bool)]))
        if list(lib_var[name].index) != gene_lists[-1]:
            bad.append(f"{name}: the genes of uns library_var are not the genes of varm in_library, in order")

        if h5ad_dir is None:
            continue
        # against the filtered object
        p = h5ad_dir / f"{name}.filtered10.h5ad"
        if sha.get(p.name) != sha256_file(p):
            bad.append(f"{p.name}: its sha256 differs from uns provenance")
        org = read_original(p)
        if list(org["obs"].index) != list(bc):
            bad.append(f"{name}: the barcodes or their order differ from the filtered object")
            continue
        for c in org["obs"].columns:
            got, want = o[c].reset_index(drop=True), org["obs"][c].reset_index(drop=True)
            if isinstance(want.dtype, pd.CategoricalDtype):
                ok = (isinstance(got.dtype, pd.CategoricalDtype) and got.cat.ordered == want.cat.ordered
                      and list(got.astype(str)) == list(want.astype(str))
                      and set(map(str, want.cat.categories)) <= set(got.cat.categories))
            else:
                ok = same_series(got, want)
            if not ok:
                bad.append(f"{name}: obs {c} differs from the filtered object")
        if not lib_var[name].equals(org["var"]) or \
                any(lib_var[name][c].dtype != org["var"][c].dtype for c in org["var"].columns):
            bad.append(f"{name}: uns library_var differs from the var table of the filtered object")
        if not np.array_equal(obsm["X_2Dumap"][rows], org["umap"]):
            bad.append(f"{name}: obsm X_2Dumap differs from the filtered object")
        # counts: the helper of the stages gives back the counts layer, array for array
        csc, cells, genes = S.library_counts(name, out)
        ref = org.pop("counts")
        if list(cells) != list(org["obs"].index) or list(genes) != list(org["var"].index):
            bad.append(f"{name}: library_counts() gives other cells or genes")
        same_arrays = (csc.dtype == ref.dtype and np.array_equal(csc.indptr, ref.indptr)
                       and np.array_equal(csc.indices, ref.indices) and np.array_equal(csc.data, ref.data))
        if not same_arrays:
            bad.append(f"{name}: the counts differ from the counts layer of the filtered object")
        del ref
        # the normalization recipe against the two layers and X of the filtered object
        counts = csc.tocsr()
        del csc
        counts.sort_indices()
        std = lib_var[name]["std"].to_numpy(np.float64)
        log1p, scaled = recipe_layers(counts, o["total_counts"].to_numpy(), std)
        del counts
        diffs = {}
        with h5py.File(p, "r") as h:
            for key, mine in (("layers/counts_log1p", log1p), ("layers/counts_normt_log1p_scale", scaled),
                              ("X", scaled)):
                g = h[key]
                kind = g.attrs["encoding-type"]
                cls = sp.csc_matrix if kind == "csc_matrix" else sp.csr_matrix
                m = cls((g["data"][:], g["indices"][:], g["indptr"][:]), shape=tuple(g.attrs["shape"])).tocsr()
                m.sort_indices()
                same = (m.dtype == mine.dtype and np.array_equal(m.indptr, mine.indptr)
                        and np.array_equal(m.indices, mine.indices) and np.array_equal(m.data, mine.data))
                if not same:
                    diffs[key] = float(np.abs((m - mine).data).max(initial=0.0)) if m.shape == mine.shape else None
                del m
        del log1p, scaled
        if diffs:
            bad.append(f"{name}: the normalization recipe differs from the filtered object: {diffs}")
        else:
            notes.append(f"{name}: counts, obs, var, X_2Dumap equal the filtered object. The recipe gives "
                         f"counts_log1p, counts_normt_log1p_scale and X bit for bit (peak RAM {peak_mb():.0f} MB)")
        del org
    try:
        order = gene_order(gene_lists)
        if order != list(var.index):
            bad.append("the gene order of var is not the common order of the libraries")
    except ValueError as e:
        bad.append(str(e))
    if h5ad_dir is None:
        notes.append("without --h5ad: the filtered objects were not compared")
    for line in notes:
        print(line)
    for line in bad:
        print("FAIL:", line)
    print(f"check: {time.time() - t0:.0f}s, peak RAM {peak_mb():.0f} MB")
    if bad:
        print(f"FAIL: {len(bad)} problem(s)")
        return 1
    print(f"PASS: {out.name} ({out.stat().st_size:,} bytes)" + ("" if h5ad_dir is None else
                                                                 ", equal to the 22 filtered objects"))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", type=Path, help="folder of the 22 filtered objects <library>.filtered10.h5ad")
    ap.add_argument("--out", type=Path, default=OUT, help=f"the combined object (default {OUT.relative_to(ROOT)})")
    ap.add_argument("--check", action="store_true", help="check the combined object, do not build it")
    args = ap.parse_args(argv)
    if args.check:
        return check(args.h5ad, args.out)
    if args.h5ad is None:
        ap.error("give --h5ad DIR to build, or --check")
    build(args.h5ad, args.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
