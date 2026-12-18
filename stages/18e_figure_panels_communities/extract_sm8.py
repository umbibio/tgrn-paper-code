"""Maintainers: make (or check) the small extract of the clustering rerun cache that the panels Fig 3F and
supp_clustering (C, D, E) read, and the rows of the scaled profiles that they read.

The per-layer distance matrices and the co-association matrix of the 4,619 clustered genes are not
stored by the pipeline. The rerun of the consensus clustering (tgrn 1.2.0, the frozen REA universe of
the consensus network at 50%) writes them to a cache folder: d_R.npy, d_E.npy, d_A.npy, d_fused.npy and
coassoc.npy (4,619 x 4,619, float32, 85 MB each), genes.txt, rerun_labels.csv and rerun_check.json.
The cache is 408 MB. It is not in the repository. This script keeps only what the panels plot:

  genes.txt                       the 4,619 genes of the cache, in matrix order (as the cache file)
  fp_anchor_rows.npy.gz           co-association and fused distance of the 3 tracked genes of Fig 3F
                                  (ROP65, ROP67, ACM1) to all 4,619 genes: float32, 2 x 3 x 4,619
  fp_block.npy.gz                 d_R, d_E, d_A, d_fused and co-association of the 15 genes of Fig 3F
                                  and ROP48: float32, 5 x 16 x 16
  fp_block_genes.txt              the 16 genes of fp_block, in order
  coassoc_block.npy.gz            co-association of the 392 genes of supp_clustering D: float32
  coassoc_block_genes.txt         the 392 genes, in consensus-tree order
  support.npy.gz                  support kappa_g of the 4,619 genes (float64, genes.txt order)
  layer_distance_histograms.csv   pairs per 0.02 bin of d_R, d_E, d_A and d_fused over all 10,665,271
                                  gene pairs and over the 143,246 pairs within communities
  layer_distance_summary.csv      medians, means and shares over the same pairs (full precision)
  profiles_rnaexpr_scaled_v2_rows.csv.gz, profiles_chraccs_scaled_v2_rows.csv.gz
                                  the header and the rows of the scaled expression and accessibility
                                  profiles of the 16 genes of fp_block (ROP65 and ROP48 among them), the
                                  lines of the source files, unchanged
  manifest.json                   sizes and SHA-256 of the source files and of the extract files, the
                                  checks of this script and their results

The selection of the 15 genes, the support and the histograms use the code of the original figure
scripts (build_fingerprint_schematic.py, build_ensemble_clustering_commitment.py and
build_layer_distance_distributions.py; see NOTICE.txt of this stage).

Run (one process, at most about 0.8 GB of memory):
  uv run python stages/18e_figure_panels_communities/extract_sm8.py --cache CACHE_DIR --profiles PROFILE_DIR
  uv run python stages/18e_figure_panels_communities/extract_sm8.py --cache CACHE_DIR --profiles PROFILE_DIR --check
CACHE_DIR holds the files of the rerun. PROFILE_DIR holds rnaexpr_scaled_v2.csv.gz and
chraccs_scaled_v2.csv.gz. With --check, the script makes the extract again in memory and compares it
with the files in data/ (exact). It writes nothing.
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
OUTDIR = DATA / "communities" / "fingerprint_extract"
CL_DIR = DATA / "consensus" / "front_rea__cons50" / "clusters" / "ml_rea_dtc_eunone_lkaverage_cons"
GENE_SUPPORT = DATA / "communities" / "gene_support.csv"
REF_LD = DATA / "reference" / "figures" / "layer-distance-distributions"

GENE, PARTNER = "TGME49_305270", "TGME49_218270"            # ROP65, ROP48
COMMUNITY = "ml002"                                           # = rea002, the community of ROP65
ANCHORS = [("TGME49_305270", "ROP65"), ("TGME49_308010", "ROP67"), ("TGME49_213950", "ACM1")]
TAU, KMIN, MCOM = 0.3, 0.3, 10
N_SIDE = 6
EDGES = np.round(np.arange(0, 1.0001, 0.02), 2)
PROFILE_FILES = ("rnaexpr_scaled_v2.csv.gz", "chraccs_scaled_v2.csv.gz")


def sha256(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def file_sha(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def gz(data: bytes) -> bytes:
    """gzip with a fixed header (no name, time 0): the same input gives the same bytes."""
    buf = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=buf, mtime=0, compresslevel=9) as fh:
        fh.write(data)
    return buf.getvalue()


def npy_bytes(a: np.ndarray) -> bytes:
    buf = io.BytesIO()
    np.save(buf, a, allow_pickle=False)
    return buf.getvalue()


# ------------------------------------------------- Fig 3F (Fig 5A before v8): the 15 genes
def fig5a_part(cache: Path, genes: list[str], labels: pd.DataFrame) -> tuple[dict, dict]:
    """The selection of build_fingerprint_schematic.build_redesign_tables (unchanged), then the rows and
    the blocks that the panel reads."""
    fused_all = np.load(cache / "d_fused.npy", mmap_mode="r")
    co_all = np.load(cache / "coassoc.npy", mmap_mode="r")
    sel, taken = [], {a for a, _ in ANCHORS}
    for a_id, _ in ANCHORS:
        assert a_id in genes
    for a_id, a_name in ANCHORS:
        ia = genes.index(a_id)
        drow = np.asarray(fused_all[ia], dtype=float)
        crow = np.asarray(co_all[ia], dtype=float)
        assert abs(crow[ia] - 1.0) < 1e-6
        others = np.array([k for k in range(len(genes)) if k != ia])
        order = others[np.lexsort((drow[others], -crow[others]))]
        sel.append(a_id)
        got = 0
        for k in order:
            g = genes[k]
            if g in taken:
                continue
            sel.append(g)
            taken.add(g)
            got += 1
            if got == 4:
                break
    assert len(sel) == 15 == len(set(sel)) and PARTNER not in sel
    ids = sel + [PARTNER]
    idx = [genes.index(g) for g in ids]
    ia = [genes.index(a) for a, _ in ANCHORS]
    rows = np.stack([np.asarray(co_all[ia]), np.asarray(fused_all[ia])]).astype(np.float32)
    blocks = []
    for lay in ("R", "E", "A", "fused"):
        m = np.load(cache / f"d_{lay}.npy", mmap_mode="r")
        blocks.append(np.asarray(m[np.ix_(idx, idx)]))
    blocks.append(np.asarray(co_all[np.ix_(idx, idx)]))
    blk = np.stack(blocks).astype(np.float32)
    pair = [float(blk[k][0, 15]) for k in range(3)]
    assert [round(v, 3) for v in pair] == [0.590, 0.079, 0.150], pair
    assert np.allclose(blk[3][:15, :15], (blk[0] + blk[1] + blk[2])[:15, :15] / 3.0, atol=2e-7)
    files = {"fp_anchor_rows.npy.gz": gz(npy_bytes(rows)), "fp_block.npy.gz": gz(npy_bytes(blk)),
             "fp_block_genes.txt": ("\n".join(ids) + "\n").encode()}
    checks = {"fig5a_selection": ids[:15], "fig5a_rop65_rop48_dR_dE_dA": pair}
    return files, checks


# ------------------------------------------------------------------ supp_clustering D, E: support and block
def ensemble_part(cache: Path, genes: list[str], labels: pd.DataFrame) -> tuple[dict, dict]:
    """The consensus tree and the support of build_ensemble_clustering_commitment.build_tables (unchanged),
    checked against the bundled gene_support.csv, then the block of panel D."""
    import scipy.cluster.hierarchy as sch
    from scipy.spatial.distance import squareform
    C = np.load(cache / "coassoc.npy").astype(np.float64)
    rer = pd.read_csv(cache / "rerun_labels.csv")
    chk = json.loads((cache / "rerun_check.json").read_text())
    assert list(rer.gene_id) == genes and C.shape == (4619, 4619)
    assert chk["ari_vs_stored"] == 1.0 and chk["genes_same_label"] == 4619
    Dc = 1.0 - C
    np.fill_diagonal(Dc, 0.0)
    Z = sch.linkage(squareform(Dc, checks=False), method="average")
    del Dc
    raw = sch.fcluster(Z, t=1.0 - TAU, criterion="distance")
    kappa = np.zeros(len(genes))
    for cl in np.unique(raw):
        idx = np.flatnonzero(raw == cl)
        if idx.size > 1:
            kappa[idx] = (C[np.ix_(idx, idx)].sum(1) - 1.0) / (idx.size - 1)
    kept = np.where(kappa >= KMIN, raw, -1)
    vc = pd.Series(kept).value_counts()
    big = {c for c, s in vc.items() if c != -1 and s >= MCOM}
    fin = np.array([c if c in big else -1 for c in kept])
    outcome = np.where(fin != -1, "committed",
                       np.where(kappa < KMIN, "below_support_floor", "group_below_size_floor"))
    st = labels.set_index("target_ids").loc[genes]
    assert ((fin != -1) == (st.cluster_ids != "ml-NA").to_numpy()).all()
    assert (outcome == rer.outcome.to_numpy()).all()
    com = fin != -1
    assert np.allclose(kappa[com], st.support.to_numpy()[com], atol=1e-12)
    leaves = sch.leaves_list(Z)
    leaf_pos = np.empty(len(genes), int)
    leaf_pos[leaves] = np.arange(len(genes))
    gs = pd.read_csv(GENE_SUPPORT)
    assert list(gs.gene_id) == genes
    assert (gs.consensus_group.to_numpy() == raw).all()
    assert (gs.consensus_tree_position.to_numpy() == leaf_pos).all()
    assert (gs.outcome.to_numpy() == outcome).all()
    assert (gs.support.to_numpy() == pd.Series(kappa).round(6).to_numpy()).all()
    order_groups = list(dict.fromkeys(raw[leaves]))
    g0 = raw[genes.index(GENE)]
    k = order_groups.index(g0)
    sel_groups = order_groups[max(0, k - N_SIDE):k + N_SIDE + 1]
    blk = [i for i in leaves if raw[i] in sel_groups]
    B = C[np.ix_(blk, blk)].astype(np.float32)
    del C
    assert len(blk) == 392
    files = {"coassoc_block.npy.gz": gz(npy_bytes(B)), "support.npy.gz": gz(npy_bytes(kappa)),
             "coassoc_block_genes.txt": ("\n".join(genes[i] for i in blk) + "\n").encode()}
    checks = {"support_equals_stored_for_committed_atol": 1e-12,
              "gene_support_csv_groups_tree_outcome_support6_equal": True,
              "rerun_ari_vs_stored": chk["ari_vs_stored"], "block_genes": len(blk),
              "block_groups": len(sel_groups)}
    return files, checks


# ------------------------------------------------------------------ supp_clustering C: distance histograms
def distance_part(cache: Path, genes: list[str], labels: pd.DataFrame) -> tuple[dict, dict]:
    """build_layer_distance_distributions.build_tables (unchanged arithmetic), one matrix in memory at a
    time. The summary is written at full precision (the original rounded it to 6 decimals)."""
    n = len(genes)
    lab = pd.read_csv(cache / "rerun_labels.csv")
    assert list(lab.gene_id) == genes
    st = labels.set_index("target_ids").loc[genes]
    assert (st.cluster_ids.to_numpy() == lab.community.to_numpy()).all()
    c = lab.community.to_numpy()
    iu = np.triu_indices(n, 1)
    within = (c[iu[0]] == c[iu[1]]) & (c[iu[0]] != "ml-NA")
    i, j = genes.index(GENE), genes.index(PARTNER)
    rop = np.flatnonzero(c == c[i])
    v, pair = {}, {}
    rop_within = None
    for L in ("R", "E", "A", "fused"):
        D = np.load(cache / f"d_{L}.npy")
        pair[L] = float(D[i, j])
        if L == "fused":
            blk = D[np.ix_(rop, rop)].astype(np.float64)
            rop_within = blk.sum() / (len(rop) * (len(rop) - 1))
        v[L] = D[iu]
        del D
    del iu
    assert [round(pair[L], 2) for L in ("R", "E", "A", "fused")] == [0.59, 0.08, 0.15, 0.27]
    cl = pd.read_csv(CL_DIR / "clusters.csv").set_index("cluster_id")
    assert abs(rop_within - cl.loc[c[i], "within_dist"]) < 1e-5, (rop_within, cl.loc[c[i], "within_dist"])
    assert np.abs(v["fused"] - (v["R"] + v["E"] + v["A"]) / 3).max() < 1e-6
    r1 = v["R"] == 1.0
    rows, summ = [], dict(genes=n, pairs=int(len(r1)), within_community_pairs=int(within.sum()),
                          share_pairs_dR1=float(r1.mean()),
                          share_within_pairs_dR1=float(r1[within].mean()),
                          fused_min_dR1=float(v["fused"][r1].min()),
                          fused_median_dR1=float(np.median(v["fused"][r1])),
                          rop65_rop48_dR=pair["R"], rop65_rop48_dE=pair["E"],
                          rop65_rop48_dA=pair["A"], rop65_rop48_fused=pair["fused"],
                          rop65_community_mean_fused_within=float(rop_within))
    for L in ("R", "E", "A", "fused"):
        x = v[L]
        summ[f"{L}_median_all"] = float(np.median(x))
        summ[f"{L}_median_within"] = float(np.median(x[within]))
        summ[f"{L}_mean_all"] = float(x.mean(dtype=np.float64))
        summ[f"{L}_mean_within"] = float(x[within].mean(dtype=np.float64))
        sel = ~r1 if L == "R" else np.ones_like(r1)
        h_all = np.histogram(x[sel], bins=EDGES)[0]
        h_w = np.histogram(x[sel & within], bins=EDGES)[0]
        h_r1 = np.histogram(x[r1], bins=EDGES)[0] if L == "fused" else np.zeros_like(h_all)
        for k in range(len(EDGES) - 1):
            rows.append(dict(layer=L, bin_lo=EDGES[k], bin_hi=EDGES[k + 1], pairs_all=int(h_all[k]),
                             pairs_within=int(h_w[k]), pairs_all_dR1=int(h_r1[k])))
        if L == "R":
            rows.append(dict(layer=L, bin_lo=1.0, bin_hi=1.0, pairs_all=int(r1.sum()),
                             pairs_within=int((r1 & within).sum()), pairs_all_dR1=int(r1.sum())))
    Hh = pd.DataFrame(rows)
    S = pd.Series(summ, name="value").rename_axis("key")
    # the tables of the original build (references): the histograms equal, the summary equal after
    # rounding to 6 decimals, as the original wrote it
    ref_h = pd.read_csv(REF_LD / "distance_histograms.csv")
    assert ref_h.equals(pd.read_csv(io.StringIO(Hh.to_csv(index=False))))
    ref_s = pd.read_csv(REF_LD / "distance_summary.csv").set_index("key")["value"]
    assert (ref_s.index == S.index).all() and (ref_s.to_numpy() == S.round(6).astype(float).to_numpy()).all()
    files = {"layer_distance_histograms.csv": Hh.to_csv(index=False, lineterminator="\n").encode(),
             "layer_distance_summary.csv": S.to_csv(lineterminator="\n").encode()}
    checks = {"histograms_equal_reference": True, "summary_round6_equal_reference": True,
              "rop65_community_mean_fused_within_vs_clusters_csv": abs(rop_within - float(
                  cl.loc[c[i], "within_dist"]))}
    return files, checks


# ------------------------------------------------------------------ profile rows
def profile_part(prof: Path, genes: list[str], labels: pd.DataFrame, fp_ids: list[str],
                 network_genes: list[str]) -> tuple[dict, dict]:
    """The header and the lines of the genes that the panels read, unchanged. Also two checks that need
    all rows: (1) Fig 3F: the 4,619 clustered genes are the target genes whose E and A profiles are not
    flat; (2) supp_clustering F (build_community_profile_timing.build_tables): the stored mean and SD
    profile of the community of ROP65 (profiles_long.csv.gz) equal the mean and population SD of its
    176 member profiles (atol 1e-9)."""
    members = labels.target_ids[labels.cluster_ids == COMMUNITY].tolist()
    assert len(members) == 176 and GENE in members and PARTNER in members
    want = set(fp_ids) | {GENE, PARTNER}
    pl = pd.read_csv(DATA / "communities" / "profiles_long.csv.gz")
    files, checks, std_ok = {}, {}, {}
    for fn, layer in zip(PROFILE_FILES, ("expression", "accessibility")):
        raw = gzip.open(prof / fn, "rb").read()
        lines = raw.split(b"\n")
        head, body = lines[0], [ln for ln in lines[1:] if ln]
        keep = [ln for ln in body if ln.split(b",", 1)[0].decode() in want]
        assert len(keep) == len(want), (fn, len(keep), len(want))
        files[f"profiles_{fn.replace('.csv.gz', '')}_rows.csv.gz"] = gz(b"\n".join([head] + keep) + b"\n")
        df = pd.read_csv(io.BytesIO(raw), index_col=0)
        std_ok[fn] = df.std(axis=1) > 0
        q = pl[(pl.cluster_id == "rea002") & (pl.modality == layer)]
        assert np.allclose(df.columns.astype(float).to_numpy(), q.time_h.to_numpy(), atol=1e-4)
        M = df.loc[members].to_numpy(float)
        assert np.allclose(M.mean(0), q["mean"].to_numpy(), atol=1e-9), layer
        assert np.allclose(M.std(0, ddof=0), q["std"].to_numpy(), atol=1e-9), layer
        checks[f"rea002_{layer}_mean_sd_max_abs_diff"] = float(max(
            np.abs(M.mean(0) - q["mean"].to_numpy()).max(), np.abs(M.std(0, ddof=0) - q["std"].to_numpy()).max()))
        del raw, lines, body, df
    e_ok, a_ok = std_ok[PROFILE_FILES[0]], std_ok[PROFILE_FILES[1]]
    has_ea = [g for g in network_genes if e_ok.loc[g] and a_ok.loc[g]]
    assert len(network_genes) == 4713 and set(has_ea) == set(labels.target_ids) == set(genes)
    checks["fig5a_universe_4619_equals_target_genes_with_nonflat_E_and_A"] = True
    checks["profile_rows"] = len(want)
    return files, checks


def make(cache: Path, prof: Path) -> dict[str, bytes]:
    labels = pd.read_csv(CL_DIR / "labels.csv.gz")
    genes_raw = (cache / "genes.txt").read_bytes()
    genes = genes_raw.decode().split()
    assert genes == labels.target_ids.tolist()
    net_genes = list(pd.read_csv(DATA / "consensus" / "front_rea__cons50" / "network_wide.csv.gz",
                                 nrows=1).columns[2:])
    files = {"genes.txt": genes_raw}
    checks = {"genes_equal_labels_order": True}
    for part in (fig5a_part, ensemble_part, distance_part):
        f, c = part(cache, genes, labels)
        files.update(f)
        checks.update(c)
        print(f"{part.__name__}: done", flush=True)
    fp_ids = files["fp_block_genes.txt"].decode().split()
    f, c = profile_part(prof, genes, labels, fp_ids, net_genes)
    files.update(f)
    checks.update(c)
    src = {}
    for name in ("coassoc.npy", "d_R.npy", "d_E.npy", "d_A.npy", "d_fused.npy", "genes.txt",
                 "rerun_labels.csv", "rerun_check.json"):
        p = cache / name
        src[f"cache/{name}"] = {"bytes": p.stat().st_size, "sha256": file_sha(p)}
    for fn in PROFILE_FILES:
        p = prof / fn
        src[f"profiles/{fn}"] = {"bytes": p.stat().st_size, "sha256": file_sha(p)}
    man = {"made_by": "stages/18e_figure_panels_communities/extract_sm8.py",
           "sources": src,
           "files": {k: {"bytes": len(v), "sha256": sha256(v)} for k, v in sorted(files.items())},
           "checks": checks}
    files["manifest.json"] = (json.dumps(man, indent=1, sort_keys=True) + "\n").encode()
    return files


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cache", required=True, type=Path, help="folder of the clustering rerun cache")
    ap.add_argument("--profiles", required=True, type=Path,
                    help="folder of rnaexpr_scaled_v2.csv.gz and chraccs_scaled_v2.csv.gz")
    ap.add_argument("--check", action="store_true", help="compare with the files in data/, write nothing")
    a = ap.parse_args(argv)
    files = make(a.cache, a.profiles)
    if a.check:
        bad = []
        for name, b in files.items():
            p = OUTDIR / name
            if not p.is_file():
                bad.append(f"{name}: missing")
            elif p.read_bytes() != b:
                bad.append(f"{name}: differs")
        extra = sorted(set(p.name for p in OUTDIR.iterdir()) - set(files)) if OUTDIR.is_dir() else []
        bad += [f"{x}: not made by this script" for x in extra]
        for b in bad:
            print("FAIL", b)
        print("PASS" if not bad else "FAIL", f"({len(files)} files compared)")
        return 1 if bad else 0
    OUTDIR.mkdir(parents=True, exist_ok=True)
    for name, b in files.items():
        (OUTDIR / name).write_bytes(b)
        print(f"wrote {name} ({len(b):,} bytes)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
