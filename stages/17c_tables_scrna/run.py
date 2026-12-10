"""Stage 17c: the three scRNA-seq QC tables from the processed single-cell files.

Writes outputs/17c_tables_scrna/<key>.xlsx and one TSV for each data sheet:

  scrna_qc_summary         one row per library: chemistry, thresholds, cell numbers, medians, Cell Ranger metrics
  scrna_filter_parameters  one row per library: filter parameters, cell numbers and the status of the re-run
  per_cell_tables          Summary (one row per library) and Per cell (249,877 cells with q > 0.9)

Reads data/scrna/ (the extract of the filtered objects, doublet calls, annotations, UMAP coordinates,
Cell Ranger metrics, BAM-QC tables, raw matrix headers, processing summaries, re-run tables),
data/common/factors.csv and data/sra/. The hand decisions come from decisions/ and the Info text from text/.

The extract (data/scrna/h5ad_extract/, core bundle) holds the obs columns and the gene counts that the
stage needs from the 22 filtered objects. extract_h5ad.py writes it. When a filtered object is in
data/scrna/h5ad/ (scrna bundle), the stage reads it and checks that the extract agrees with it exactly.

Run: uv run python stages/17c_tables_scrna/run.py [--key KEY ...]
"""
from __future__ import annotations

import argparse
import csv
import datetime
import hashlib
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

from tgrn_paper.supp_table import InfoStyle, Sheet, read_info, write_tsvs, write_xlsx

ROOT = Path(__file__).resolve().parents[2]
STAGE = Path(__file__).resolve().parent
TEXT = STAGE / "text"
DECISIONS = STAGE / "decisions"
OUT = ROOT / "outputs" / "17c_tables_scrna"
SCRNA = ROOT / "data" / "scrna"
PROC = SCRNA / "processing"
VALID = PROC / "validation"
EXTRACT = SCRNA / "h5ad_extract"
OBS_EXTRACT = EXTRACT / "filtered10_obs.tsv.gz"
LIB_EXTRACT = EXTRACT / "filtered10_libraries.tsv"
#: The obs columns of the filtered objects that the stage uses.
OBS_FIELDS = ["qc_score", "qc_lvl", "total_counts", "n_genes_by_counts", "n_reads"]
OBS_DTYPES = {"library": str, "barcode": str, "qc_score": np.float64, "qc_lvl": str, "total_counts": np.int64,
              "n_genes_by_counts": np.int64, "n_reads": np.int64}
#: The values of each library that need the counts layer, and the time filter that they used.
LIB_FIELDS = ["n_cells", "n_genes", "cells_time_filtered", "time_filtered_sha256", "genes_detected_qc_gt_0.9",
              "genes_detected_time_filtered"]
FACTORS = ROOT / "data" / "common" / "factors.csv"
SRA = ROOT / "data" / "sra" / "sra_accessions_PRJNA1573244.tsv"
KEYS = ["scrna_qc_summary", "scrna_filter_parameters", "per_cell_tables"]

WT_LIBRARY = "RH_221220.WT"
WT_FACTOR = "RH"
ANNOT_VERSION = "nodupsPureCCA"     # the annotation of Fig 2 and of the pooled DE
TIME_ERROR_MAX = 0.25               # the cells of the DE and the networks: singlet and time_error < 0.25 h
QC_FINAL = 0.9                      # the final filter: qc_score > 0.9

# Cell Ranger metrics of metrics_summary.csv that do not depend on the cell calling of Cell Ranger.
CR_METRICS = {
    "Number of Reads": "cr_number_of_reads",
    "Valid Barcodes": "cr_valid_barcodes_pct",
    "Valid UMIs": "cr_valid_umis_pct",
    "Q30 Bases in Barcode": "cr_q30_bases_barcode_pct",
    "Q30 Bases in RNA Read": "cr_q30_bases_rna_read_pct",
    "Q30 Bases in UMI": "cr_q30_bases_umi_pct",
    "Reads Mapped to Genome": "cr_reads_mapped_genome_pct",
    "Reads Mapped Confidently to Genome": "cr_reads_mapped_confidently_genome_pct",
    "Reads Mapped Confidently to Intergenic Regions": "cr_reads_mapped_confidently_intergenic_pct",
    "Reads Mapped Confidently to Intronic Regions": "cr_reads_mapped_confidently_intronic_pct",
    "Reads Mapped Confidently to Exonic Regions": "cr_reads_mapped_confidently_exonic_pct",
    "Reads Mapped Confidently to Transcriptome": "cr_reads_mapped_confidently_transcriptome_pct",
    "Reads Mapped Antisense to Gene": "cr_reads_mapped_antisense_pct",
}

# ---------------------------------------------------------------- layout of the published workbooks
CREATED = {
    "scrna_qc_summary": datetime.datetime(2026, 12, 5, 18, 39, 6),
    "scrna_filter_parameters": datetime.datetime(2026, 12, 5, 18, 39, 6),
    "per_cell_tables": datetime.datetime(2026, 12, 5, 18, 40, 19),
}
STYLE = InfoStyle(header="bold", wrap_names=True, info_first=True)
WIDTHS = {
    ("scrna_qc_summary", "Data"): [27, 24, 14, 14, 11, 15, 27, 13, 29, 11, 10, 11, 20, 14, 17, 15, 15, 10, 21, 19, 22,
                                   27, 22, 23, 28, 29, 25, 31, 17, 22, 11, 20, 16, 17, 18, 13, 22, 27, 28, 26, 24, 31,
                                   23],
    ("scrna_filter_parameters", "Data"): [27, 24, 14, 14, 11, 13, 11, 11, 30, 60, 20, 25, 10, 11, 25, 17, 15, 15, 10,
                                          20, 60],
    ("per_cell_tables", "Summary"): [27, 24, 14, 14, 11, 16, 10, 10, 27, 19, 27],
    ("per_cell_tables", "Per cell"): [22, 26, 24, 14, 14, 10, 10, 8, 12, 12, 12, 12, 12, 12, 8, 10, 12, 10, 12, 10, 12,
                                      12, 22, 12, 12, 12, 12],
}


# ---------------------------------------------------------------- small inputs
def read_tsv(path: Path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader((ln for ln in f if not ln.startswith("#")), delimiter="\t"))


def by_sample(path: Path, key: str = "sample") -> pd.DataFrame:
    d = pd.read_csv(path, sep="\t")
    if d[key].duplicated().any():
        raise ValueError(f"{path.name}: a {key} occurs twice")
    return d.set_index(key)


class Libraries:
    """The 22 libraries in table order, with the factor, the gene ID and the SRA accessions."""

    def __init__(self):
        rows = read_tsv(DECISIONS / "libraries.tsv")
        self.names = [r["library"] for r in rows]
        if self.names[0] != WT_LIBRARY or self.names[1:] != sorted(self.names[1:]) or len(self.names) != 22:
            raise ValueError("libraries.tsv: the WT library first, then the 21 knockdown libraries in name order")
        with open(FACTORS, newline="", encoding="utf-8") as f:
            factors = list(csv.DictReader(f))
        canonical = {r["factor"]: r for r in factors}
        canonical |= {a: r for r in factors for a in r["aliases"].split(";") if a}
        sra = {r["library_ID"]: (r["SRR"], r["BioSample"]) for r in read_tsv(SRA)}
        self.info = {}
        for r in rows:
            lib, raw = r["library"], r["library"].split("_", 1)[0]
            if lib == WT_LIBRARY:
                factor, gene = WT_FACTOR, None
            else:
                factor, gene = canonical[raw]["factor"], canonical[raw]["gene_id"]
            if r["library_ID"]:
                if r["library_ID"] not in sra or r["run"]:
                    raise ValueError(f"libraries.tsv: {lib} needs a library_ID of {SRA.name} and no run")
                if lib != WT_LIBRARY and r["library_ID"] != f"{factor}_2hIAA_scRNA":
                    raise ValueError(f"libraries.tsv: {lib} is not <factor>_2hIAA_scRNA")
                run, biosample = sra[r["library_ID"]]
                library_id = r["library_ID"]
            else:
                if not r["run"] or any(r["run"] == v[0] for v in sra.values()):
                    raise ValueError(f"libraries.tsv: {lib} has no library_ID, so it needs a run outside {SRA.name}")
                library_id, run, biosample = None, r["run"], None
            self.info[lib] = dict(library=lib, raw=raw, factor=factor, gene_id=gene,
                                  sra_library_ID=library_id, sra_run=run, biosample=biosample)

    def __iter__(self):
        return iter(self.info[n] for n in self.names)


def text_values() -> dict[str, str]:
    return {r["key"]: r["value"] for r in read_tsv(DECISIONS / "text_values.tsv")}


def value_maps() -> dict[str, dict[str, object]]:
    out: dict[str, dict[str, object]] = {}
    for r in read_tsv(DECISIONS / "value_maps.tsv"):
        p = r["published"]
        out.setdefault(r["field"], {})[r["stored"]] = float(p) if p.replace(".", "", 1).isdigit() else p
    return out


def columns(key: str, sheet: str) -> list[dict]:
    return [r for r in read_tsv(DECISIONS / "columns.tsv") if r["key"] == key and r["sheet"] == sheet]


def read_metrics(path: Path) -> dict[str, float]:
    """A Cell Ranger metrics_summary.csv (one header row, one value row). Percent values stay in percent."""
    with open(path, newline="") as f:
        head, values = list(csv.reader(f))
    out = {}
    for k, v in zip(head, values):
        v = v.replace(",", "")
        out[k] = float(v[:-1]) if v.endswith("%") else float(v)
    return out


def h5_metadata() -> dict[str, dict]:
    """Header values of the raw Cell Ranger matrices: chemistry, version, barcodes and features."""
    return {r["file"].removesuffix(".raw_matrix.h5"): r for r in read_tsv(SCRNA / "h5_metadata.tsv")
            if r["kind"] == "h5_raw"}


def read_shared() -> pd.DataFrame:
    return pd.read_csv(SCRNA / "umap" / "shared_umap_cells.csv.gz", index_col=0,
                       usecols=["cell", "dataset", "cc_phase", "UMAP1", "UMAP2"])


# ---------------------------------------------------------------- filtered objects and their extract
def h5ad_path(lib: str) -> Path:
    return SCRNA / "h5ad" / f"{lib}.filtered10.h5ad"


def read_h5ad(lib: str) -> tuple[pd.DataFrame, dict]:
    """obs columns of the filtered object, and the counts layer (CSC: cells x genes) as arrays."""
    with h5py.File(h5ad_path(lib), "r") as f:
        o = f["obs"]
        lvl = o["qc_lvl"]
        cats = [c.decode() if isinstance(c, bytes) else c for c in lvl["categories"][:]]
        obs = pd.DataFrame({
            "qc_score": o["qc_score"][:],
            "qc_lvl": np.array(cats, dtype=object)[lvl["codes"][:]],
            "total_counts": o["total_counts"][:],
            "n_genes_by_counts": o["n_genes_by_counts"][:],
            "n_reads": o["n_reads"][:],
        }, index=pd.Index([b.decode() for b in o["_index"][:]], name="barcode"))
        c = f["layers/counts"]
        if c.attrs["encoding-type"] != "csc_matrix":
            raise ValueError(f"{lib}: the counts layer is not a CSC matrix")
        counts = dict(shape=tuple(c.attrs["shape"]), data=c["data"][:], indices=c["indices"][:],
                      indptr=c["indptr"][:])
    return obs, counts


def check_counts(lib: str, obs: pd.DataFrame, counts: dict) -> None:
    """obs.total_counts and obs.n_genes_by_counts must agree with the counts layer."""
    n = counts["shape"][0]
    nz = counts["data"] != 0
    tot = np.bincount(counts["indices"], weights=counts["data"].astype(np.float64), minlength=n)
    ngn = np.bincount(counts["indices"][nz], minlength=n)
    if not (np.allclose(tot, obs["total_counts"].to_numpy()) and (ngn == obs["n_genes_by_counts"].to_numpy()).all()):
        raise ValueError(f"{lib}: obs.total_counts or obs.n_genes_by_counts differs from the counts layer")


def genes_detected(counts: dict, cells: np.ndarray) -> int:
    """Genes with at least one UMI in at least one of the cells (a boolean mask over the rows)."""
    nz = counts["data"] > 0
    gene = np.repeat(np.arange(counts["shape"][1]), np.diff(counts["indptr"]))
    return int(np.unique(gene[nz & cells[counts["indices"]]]).size)


def time_filter(df: pd.DataFrame) -> dict:
    """The number of cells that pass the time filter, and a hash of their barcodes."""
    net = df["used_in_networks"].to_numpy()
    sha = hashlib.sha256("\n".join(df.loc[net, "barcode"]).encode()).hexdigest()[:16]
    return {"cells_time_filtered": int(net.sum()), "time_filtered_sha256": sha}


def h5ad_values(counts: dict, df: pd.DataFrame) -> dict:
    """The values of one library that need the counts layer (LIB_FIELDS). df is the frame of per_cell."""
    net = df["used_in_networks"].to_numpy()
    return {"n_cells": int(counts["shape"][0]), "n_genes": int(counts["shape"][1]), **time_filter(df),
            "genes_detected_qc_gt_0.9": genes_detected(counts, np.ones(len(df), dtype=bool)),
            "genes_detected_time_filtered": genes_detected(counts, net)}


def read_obs_extract() -> dict[str, pd.DataFrame]:
    """library -> obs columns (OBS_FIELDS) of its filtered object, from the extract."""
    d = pd.read_csv(OBS_EXTRACT, sep="\t", dtype=OBS_DTYPES, float_precision="round_trip", keep_default_na=False)
    return {lib: g.drop(columns="library").set_index("barcode")[OBS_FIELDS] for lib, g in d.groupby("library", sort=False)}


def read_lib_extract() -> dict[str, dict]:
    """library -> LIB_FIELDS, from the extract."""
    out = {}
    for r in read_tsv(LIB_EXTRACT):
        out[r["library"]] = {k: r[k] if k == "time_filtered_sha256" else int(r[k]) for k in LIB_FIELDS}
    return out


def same_obs(a: pd.DataFrame, b: pd.DataFrame) -> bool:
    """True if the two obs frames have the same barcodes in the same order and the same values."""
    return (list(a.index) == list(b.index)
            and np.array_equal(a["qc_score"].to_numpy(np.float64), b["qc_score"].to_numpy(np.float64))
            and list(a["qc_lvl"]) == list(b["qc_lvl"])
            and all(np.array_equal(a[c].to_numpy(np.float64), b[c].to_numpy(np.float64))
                    for c in ("total_counts", "n_genes_by_counts", "n_reads")))


def check_extract(name: str, obs: pd.DataFrame, df: pd.DataFrame, values: dict) -> None:
    """The extract of one library must agree exactly with its filtered object (scrna bundle)."""
    obs_h5, counts = read_h5ad(name)
    check_counts(name, obs_h5, counts)
    if not same_obs(obs_h5[OBS_FIELDS], obs):
        raise ValueError(f"{name}: {OBS_EXTRACT.name} differs from the filtered object. Run extract_h5ad.py")
    got = h5ad_values(counts, df)
    if got != values:
        raise ValueError(f"{name}: {LIB_EXTRACT.name} differs from the filtered object: {values} in place of "
                         f"{got}. Run extract_h5ad.py")


def per_cell(lib: dict, obs: pd.DataFrame, shared: pd.DataFrame) -> pd.DataFrame:
    """All cells of a library with q > 0.9, in the order of the filtered object."""
    name = lib["library"]
    if not obs.index.is_unique or not (obs["qc_score"] > QC_FINAL).all():
        raise ValueError(f"{name}: barcodes not unique, or a cell with qc_score <= {QC_FINAL}")
    dbl = pd.read_csv(SCRNA / "doublets" / f"{name}.filtered10.doublets.csv.gz", index_col=0)
    ann = pd.read_csv(SCRNA / "annotations" / f"{name}.filtered10.annotations.{ANNOT_VERSION}.csv.gz",
                      index_col=0, dtype={"cc_phase": str})
    lu = pd.read_csv(SCRNA / "umap" / "per_library" / f"{name}.csv", index_col=0)
    if set(dbl.index) != set(obs.index) or not set(ann.index) <= set(obs.index):
        raise ValueError(f"{name}: the doublet calls or the annotations have other cells")
    if dbl["singlet"].dtype != bool or ann.index.isin(dbl.index[~dbl["singlet"]]).any():
        raise ValueError(f"{name}: the singlet flag is not boolean, or a doublet is annotated")
    sh = shared[shared["dataset"] == (WT_FACTOR if name == WT_LIBRARY else lib["raw"])]
    sh = sh.set_axis([i.rsplit("_", 1)[0] for i in sh.index])
    if set(sh.index) != set(lu.index) or not set(sh.index) <= set(ann.index):
        raise ValueError(f"{name}: the shared and per-library UMAP cells differ, or are not annotated singlets")

    df = pd.DataFrame(index=obs.index)
    df["library"] = name
    for k in ("sra_library_ID", "sra_run", "biosample", "factor"):
        df[k] = lib[k]
    df["qc_score"] = obs["qc_score"]
    df["qc_lvl"] = obs["qc_lvl"]
    df["total_counts"] = obs["total_counts"].astype(np.int64)
    df["n_genes_by_counts"] = obs["n_genes_by_counts"].astype(np.int64)
    df = df.join(dbl[["scrublet_label", "scrublet_score", "scDblFinder_label", "scDblFinder_score", "singlet"]])
    df = df.join(ann[["cc_phase", "cc_phase_proportion", "pseudotime", "pseudotime_error", "time", "time_error"]])
    df["used_in_networks"] = df["singlet"] & (df["time_error"] < TIME_ERROR_MAX)
    in_shared = df.index.isin(sh.index)
    df["shared_space_status"] = np.where(in_shared, "in_shared_space",
                                         np.where(~df["singlet"], "doublet_removed", "singlet_not_in_scVI_embedding"))
    df["shared_umap_1"] = sh["UMAP1"].reindex(df.index)
    df["shared_umap_2"] = sh["UMAP2"].reindex(df.index)
    df["library_umap_1"] = lu["lib_umap_1"].reindex(df.index)
    df["library_umap_2"] = lu["lib_umap_2"].reindex(df.index)
    phase = sh["cc_phase"].reindex(df.index[in_shared]).astype(object).fillna("NA").to_numpy()
    if not (phase == df.loc[in_shared, "cc_phase"].astype(object).fillna("NA").to_numpy()).all():
        raise ValueError(f"{name}: the phase of the shared UMAP file differs from the annotation")
    return df.rename_axis("barcode").reset_index()


def bam_qc(lib: dict, obs: pd.DataFrame) -> dict:
    """Barcodes and reads of the BAM-QC table."""
    name = lib["library"]
    bq = pd.read_csv(SCRNA / "cellranger" / f"{name}.bam_qc_per_cell.csv.gz", usecols=["cb", "n_reads"],
                     index_col="cb")
    if not obs.index.isin(bq.index).all() or \
            (bq["n_reads"].reindex(obs.index).to_numpy() != obs["n_reads"].to_numpy()).any():
        raise ValueError(f"{name}: the BAM-QC table does not give the n_reads of each cell of the filtered object")
    if bq.index.has_duplicates:
        raise ValueError(f"{name}: a barcode occurs twice in the BAM-QC table")
    return dict(bam_qc_barcodes=len(bq), bam_qc_reads_with_cb=int(bq["n_reads"].sum()))


def rerun_status(name: str, prefilter_n: int, texts: dict) -> tuple[int, str, str]:
    """Mixture components, status and detail of the re-run of the filter (validation tables)."""
    stage = pd.read_csv(VALID / "stage_counts.tsv", sep="\t")
    sets = pd.read_csv(VALID / "barcode_sets.tsv", sep="\t")
    nct = pd.read_csv(VALID / "n_components_test.tsv", sep="\t")
    qcc = by_sample(VALID / "qc_score_comparison.tsv")
    st = stage[stage["sample"] == name]
    compared = st[st["match"].astype(str).isin(["True", "False"])]
    mismatch = compared[compared["match"].astype(str) == "False"]
    final = sets[(sets["sample"] == name) & sets["set"].str.startswith("qc_score > 0.9")]
    n2 = nct[(nct["sample"] == name) & (nct["n_components"] == 2)]
    pre = st[st["stage"].str.startswith("prefilter selected")]
    if len(final) != 1 or len(n2) != 1 or len(pre) != 1:
        raise ValueError(f"{name}: not in the validation tables")
    final, n2, pre = final.iloc[0], n2.iloc[0], pre.iloc[0]
    if final["jaccard"] != 1.0 or final["symmetric_difference"] != 0 or int(pre["stored"]) != prefilter_n:
        raise ValueError(f"{name}: the re-run does not give the final barcode set or the stored prefilter count")
    # n_components = 2 is confirmed when it gives the q > 0.8 and final sets and the prefilter count closest to
    # the stored count (within 1 %). The Info text says 2 in all libraries.
    if not (str(n2["reproduces_0p8_and_final"]) == "True" and int(n2["closest_prefilter_N_n_components"]) == 2
            and abs(float(n2["prefilter_N_rel_diff"])) < 0.01):
        raise ValueError(f"{name}: the re-run does not confirm n_components = 2")
    detail = texts["detail"].format(max_abs_diff=float(qcc.loc[name, "max_abs_diff"]), jaccard=float(final["jaccard"]))
    if mismatch.empty:
        return 2, texts["status_exact"], detail
    if set(mismatch["stage"]) != {"prefilter selected (n_components=2)"}:
        raise ValueError(f"{name}: the re-run differs in {sorted(mismatch['stage'])}")
    rerun, stored = int(pre["rerun"]), int(pre["stored"])
    detail += texts["detail_prefilter"].format(rerun=rerun, stored=stored, diff=rerun - stored,
                                               pct=100 * (rerun - stored) / stored)
    return 2, texts["status_tolerance"], detail


def library_rows(libs: Libraries, need_cells: bool) -> tuple[list[dict], list[pd.DataFrame]]:
    """One record for each library (all published per-library values), and the per-cell frames."""
    texts = text_values()
    meta = h5_metadata()
    prefilter = by_sample(PROC / "prefilter10_summary.tsv")
    filt = by_sample(PROC / "filter10_summary.tsv")
    stage = pd.read_csv(VALID / "stage_counts.tsv", sep="\t")
    hand = {r["library"]: r for r in read_tsv(DECISIONS / "filter_parameters.tsv")}
    shared = read_shared()
    obs_extract, lib_extract = read_obs_extract(), read_lib_extract()
    if set(obs_extract) != set(libs.names) or set(lib_extract) != set(libs.names):
        raise ValueError(f"the libraries of {EXTRACT.name}/ are not the 22 libraries of libraries.tsv")
    rows, cells, checked = [], [], 0
    for lib in libs:
        name = lib["library"]
        print(f"  {name}", flush=True)
        obs = obs_extract[name]
        df = per_cell(lib, obs, shared)
        values = lib_extract[name]
        if values["n_cells"] != len(df) or any(values[k] != v for k, v in time_filter(df).items()):
            raise ValueError(f"{name}: the cells or the time filter differ from those of {LIB_EXTRACT.name}. "
                             f"Run extract_h5ad.py")
        if h5ad_path(name).is_file():
            check_extract(name, obs, df, values)
            checked += 1
        p, f, h, m = prefilter.loc[name], filt.loc[name], hand[name], meta[name]

        # hand-read filter parameters: they must be the values of the prefilter summary
        min_counts, min_score = int(h["min_counts"]), float(h["min_score"])
        if (min_counts, min_score) != (int(p["min_counts"]), float(p["min_score"])):
            raise ValueError(f"{name}: filter_parameters.tsv differs from prefilter10_summary.tsv")
        st = stage[stage["sample"] == name].set_index("stage")["rerun"]
        if int(st["raw barcodes (raw_matrix.h5)"]) != int(m["n_barcodes"]):
            raise ValueError(f"{name}: the raw barcodes of h5_metadata.tsv and stage_counts.tsv differ")
        if int(st["KDE fit cells (n_reads > min_reads & mean_nm < 1)"]) != int(p["kde_fit_cells"]):
            raise ValueError(f"{name}: the barcodes in the density fit of the nb00 printout and of the re-run differ")
        n = len(df)
        n_after = int(f["n_qc_gt0"])
        if not (int(f["n_qc_gt_0p9"]) == n and n_after == int(p["n_selected_after_prefilter"])
                and int(f["n_qc_gt_0p95"]) == int((df["qc_lvl"] == ".95").sum())):
            raise ValueError(f"{name}: the cell numbers of the summaries differ from the filtered object")
        n_comp, status, detail = rerun_status(name, n_after, texts)

        singlet = df["singlet"].to_numpy()
        net = df["used_in_networks"].to_numpy()
        tc, ng = df["total_counts"], df["n_genes_by_counts"]
        met = read_metrics(SCRNA / "cellranger" / f"{name}.metrics_summary.csv")
        cr = {col: met.get(metric) for metric, col in CR_METRICS.items()}
        cr["cr_number_of_reads"] = int(cr["cr_number_of_reads"])
        row = dict(lib)
        row.update(
            chemistry=m["chemistry"], cellranger_version=m["cellranger_version"].removeprefix("cellranger-"),
            reference=texts["reference"].format(genes=int(m["n_features"])),
            min_reads=int(p["min_reads"]), cells_entering_kde=int(p["kde_fit_cells"]),
            min_counts=min_counts, min_score=min_score, n_components=n_comp,
            raw_barcodes=int(m["n_barcodes"]), cells_after_prefilter=n_after,
            **{"cells_qc_gt_0.8": int(f["n_qc_gt_0p8"]), "cells_qc_gt_0.9": n},
            cells_singlets=int(singlet.sum()), cells_time_filtered=int(net.sum()), n_doublets=int((~singlet).sum()),
            n_scrublet_doublets=int((df["scrublet_label"] == "doublet").sum()),
            n_scDblFinder_doublets=int((df["scDblFinder_label"] == "doublet").sum()),
            n_annotated_singlets=int(df["time"].notna().sum()),
            cells_in_shared_space=int((df["shared_space_status"] == "in_shared_space").sum()),
            **{"median_umi_qc_gt_0.9": float(tc.median()), "median_genes_qc_gt_0.9": float(ng.median()),
               "genes_detected_qc_gt_0.9": values["genes_detected_qc_gt_0.9"]},
            median_umi_time_filtered=float(tc[net].median()), median_genes_time_filtered=float(ng[net].median()),
            genes_detected_time_filtered=values["genes_detected_time_filtered"],
            mismatch_cap=texts["mismatch_cap"], density_features=texts["density_features"],
            component_kept=texts["component_kept"], rerun_status=status, rerun_detail=detail,
            **bam_qc(lib, obs), **cr)
        rows.append(row)
        if need_cells:
            cells.append(df)
    if checked:
        print(f"the extract agrees exactly with {checked} of {len(rows)} filtered objects", flush=True)
    else:
        print("the filtered objects (scrna bundle) are not in data/: the extract is not checked against them",
              flush=True)
    return rows, cells


# ---------------------------------------------------------------- tables
def significant(x: pd.Series, digits: int) -> pd.Series:
    """Round to `digits` significant digits, as the text "%.<digits>g" of the original build."""
    return x.map(lambda v: v if pd.isna(v) else float(f"{v:.{digits}g}"))


def publish(key: str, sheet: str, records: pd.DataFrame, maps: dict) -> tuple[pd.DataFrame, dict[str, str]]:
    """Keep, order, rename, map and round the fields as columns.tsv and value_maps.tsv say."""
    out, formats = {}, {}
    for c in columns(key, sheet):
        v = records[c["field"]]
        if c["field"] in maps:
            m = maps[c["field"]]
            stored = v.map(lambda x: x if pd.isna(x) else str(x))
            if not stored.dropna().isin(list(m)).all():
                raise ValueError(f"{c['field']}: a value is not in value_maps.tsv")
            v = stored.map(lambda x: m.get(x) if isinstance(x, str) else None).astype(object)
        if c["significant"]:
            v = significant(v.astype(float), int(c["significant"]))
        out[c["column"]] = v.astype(object).where(v.notna(), None)
        if c["format"]:
            formats[c["column"]] = c["format"]
    return pd.DataFrame(out), formats


def check_claims(key: str, sheets: list[Sheet]) -> None:
    """The Info text states some facts about the data. Stop if the data no longer agree."""
    d = {s.name: s.frame for s in sheets}
    bad = []
    if key in ("scrna_qc_summary", "scrna_filter_parameters"):
        t = d["Data"]
        if not ((t["Min UMIs"] == 100).all() and (t["Min score"] == 0).all() and (t["Mixture components"] == 2).all()):
            bad.append("Min UMIs is not 100, Min score is not 0 or Mixture components is not 2 in all libraries")
        if not (t["SRA library_ID"].isna() == (t["Factor"] == "AP2XII-8")).all():
            bad.append("SRA library_ID is not empty for AP2XII-8 only")
    if key == "scrna_qc_summary":
        t = d["Data"]
        v7 = t["Cell Ranger"] == "7.2.0"
        if v7.sum() != 15 or not t.loc[v7, "Valid UMIs (%)"].isna().all() or t.loc[~v7, "Valid UMIs (%)"].isna().any():
            bad.append("Valid UMIs is not empty for exactly the 15 libraries of Cell Ranger 7.2.0")
        if not (t["Reference"] == "ToxoDB-68 ME49, 8,778 genes").all():
            bad.append("the reference is not ToxoDB-68 ME49 with 8,778 genes in all libraries")
    if key == "per_cell_tables":
        s, c = d["Summary"], d["Per cell"]
        if s["Cells, q > 0.9"].sum() != len(c) or len(c) != 249_877:
            bad.append("the cells of the Summary do not sum to the 249,877 rows of Per cell")
        if not (c["qc_score"] > QC_FINAL).all():
            bad.append("a cell has qc_score <= 0.9")
    if bad:
        raise ValueError(f"{key}: the Info text does not agree with the data: {bad}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--key", action="append", choices=KEYS, help="make only this table (repeatable)")
    keys = ap.parse_args().key or KEYS
    OUT.mkdir(parents=True, exist_ok=True)
    maps = value_maps()
    print("reading the 22 libraries", flush=True)
    rows, cells = library_rows(Libraries(), need_cells="per_cell_tables" in keys)
    records = pd.DataFrame(rows)
    for key in keys:
        if key == "per_cell_tables":
            sheets = []
            for name, frame in (("Summary", records), ("Per cell", pd.concat(cells, ignore_index=True))):
                t, formats = publish(key, name, frame, maps)
                sheets.append(Sheet(name, t, WIDTHS[(key, name)], formats))
            cells = None
        else:
            t, formats = publish(key, "Data", records, maps)
            sheets = [Sheet("Data", t, WIDTHS[(key, "Data")], formats)]
        check_claims(key, sheets)
        info = read_info(TEXT / f"{key}.info.json")
        write_xlsx(OUT / f"{key}.xlsx", info, sheets, CREATED[key], STYLE)
        tsvs = write_tsvs(OUT, key, info, sheets)
        size = ", ".join(f"{s.name} {len(s.frame)} x {len(s.frame.columns)}" for s in sheets)
        print(f"{key}: {size}; wrote {key}.xlsx, {', '.join(tsvs)}", flush=True)


if __name__ == "__main__":
    main()
