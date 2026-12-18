"""Checks of supp_clustering ("Clustering") A to F.

  AB  The figure JSON equals the JSON of the original code number by number (relative difference
      1e-12; the run gives 0). The original build wrote no JSON for this item. The reference
      gene-fingerprint-schematic.regenerated.json was made with the original script, the original Python
      environment and the original inputs (2026-12-17). That run wrote tables with the same bytes as the
      tables of the original build. The tables must equal those tables exactly.
  C   The histogram table equals distance_histograms.csv exactly. The summary, rounded to 6 decimals as
      the original wrote it, equals distance_summary.csv exactly.
  DE  The co-association block, rounded to 4 decimals as the original wrote it, equals coassoc_block.csv.gz
      exactly, and it equals the extract (float32) exactly. The block genes (support rounded to 6
      decimals), the support histogram and the numbers equal the tables of the original build exactly.
  F   The profiles and the members (rounded to 6 decimals, as the original wrote them) and the timing
      descriptors equal the tables of the original build exactly.

With images: the PDF and PNG files are there, and each PNG has the size of its region (600 dpi) or, for
AB, of the item (691 x 200 px at scale 3.2). The original build has no image of the regions only.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

import fingerprint_inputs as I
from common import REF
from fp_verify import compare_table, extract_integrity, read_tsv
from panels_supp_clustering import REGIONS
from verify_common import check_images, check_spec, compare_frames

ORDER = 60
PANELS = {
    "supp_clustering_AB": "supp_clustering A and B, gene fingerprints and per-layer distances",
    "supp_clustering_C": "supp_clustering C, distributions of the layer distances",
    "supp_clustering_DE": "supp_clustering D and E, co-association and support",
    "supp_clustering_F": "supp_clustering F, profiles and timing of the community of ROP65",
}
RG = REF / "gene-fingerprint-schematic"
RL = REF / "layer-distance-distributions"
RE = REF / "ensemble-clustering-commitment"
RP = REF / "community-profile-timing"


def rounded(tsv: str, ref, cols_round: list[str], digits: int, **kw) -> tuple[list[str], list[str]]:
    """OUT/tsv with cols_round rounded to digits decimals (as the original wrote its table), exactly
    against the reference table."""
    got = read_tsv(tsv)
    for c in cols_round:
        got[c] = got[c].round(digits)
    r = pd.read_csv(ref, **kw)
    bad = compare_frames(tsv, got, r, cols=list(r.columns), rtol=0.0, atol=0.0)
    return bad, [f"{tsv}: {len(got):,} rows vs {ref.name} (exact after rounding {', '.join(cols_round)} "
                 f"to {digits} decimals)"]


def check_ab() -> tuple[list[str], list[str]]:
    out = [check_spec("supp_clustering_AB", RG / "gene-fingerprint-schematic.regenerated.json"),
           compare_table("supp_clustering_AB_fingerprint_R.tsv", RG / "fingerprint_rop65_R.csv"),
           compare_table("supp_clustering_AB_profiles_EA.tsv", RG / "fingerprint_EA.csv"),
           compare_table("supp_clustering_AB_pair_distances.tsv", RG / "pair_distances.csv"),
           compare_table("supp_clustering_AB_summary.tsv", RG / "summary.csv", as_text=True)]
    return [b for x in out for b in x[0]], [n for x in out for n in x[1]]


def check_c() -> tuple[list[str], list[str]]:
    out = [compare_table("supp_clustering_C_distance_histograms.tsv", RL / "distance_histograms.csv"),
           rounded("supp_clustering_C_distance_summary.tsv", RL / "distance_summary.csv", ["value"], 6)]
    return [b for x in out for b in x[0]], [n for x in out for n in x[1]]


def check_de() -> tuple[list[str], list[str]]:
    bad, notes = [], []
    got = read_tsv("supp_clustering_DE_coassoc_block.tsv").set_index("gene_id")
    g32 = got.to_numpy(float).astype(np.float32)
    ext = I.extract_array("coassoc_block")
    if g32.shape != ext.shape or not np.array_equal(g32, ext):
        bad.append("supp_clustering_DE_coassoc_block.tsv: values differ from the extract (float32)")
    ref = pd.read_csv(RE / "coassoc_block.csv.gz", index_col=0)
    r4 = pd.DataFrame(g32.astype(np.float64), index=got.index, columns=got.columns).round(4)
    if list(ref.index) != list(got.index) or list(ref.columns) != list(got.columns):
        bad.append("supp_clustering_DE_coassoc_block.tsv: genes differ from coassoc_block.csv.gz")
    else:
        nd = int((r4.to_numpy() != ref.to_numpy()).sum())
        if nd:
            bad.append(f"supp_clustering_DE_coassoc_block.tsv: {nd} values differ from coassoc_block.csv.gz "
                       "after rounding to 4 decimals")
    notes.append(f"supp_clustering_DE_coassoc_block.tsv: {g32.shape[0]} x {g32.shape[1]} values, equal to the "
                 "extract (float32, exact) and to coassoc_block.csv.gz after rounding to 4 decimals (exact)")
    for b, n in (rounded("supp_clustering_DE_block_genes.tsv", RE / "block_groups.csv", ["support"], 6),
                 compare_table("supp_clustering_DE_support_histogram.tsv", RE / "support_histogram.csv"),
                 compare_table("supp_clustering_DE_numbers.tsv", RE / "flow_numbers.csv", as_text=True)):
        bad += b
        notes += n
    return bad, notes


def check_f() -> tuple[list[str], list[str]]:
    out = [rounded("supp_clustering_F_profiles.tsv", RP / "profiles.csv",
                   ["time_h", "community_mean", "community_sd", "rop65", "rop48"], 6),
           compare_table("supp_clustering_F_timing.tsv", RP / "timing_descriptors.csv"),
           rounded("supp_clustering_F_members.tsv", RP / "members.csv", ["support"], 6)]
    return [b for x in out for b in x[0]], [n for x in out for n in x[1]]


def region_px(name: str) -> tuple[float, float]:
    x0, y0, x1, y1 = REGIONS[name][1]
    return (x1 - x0) / 25.4 * 600, (y1 - y0) / 25.4 * 600


def check(names: set[str], images: bool = True) -> tuple[list[str], list[str]]:
    bad, notes = [], []
    parts = {"supp_clustering_AB": check_ab, "supp_clustering_C": check_c,
             "supp_clustering_DE": check_de, "supp_clustering_F": check_f}
    for name, fn in parts.items():
        if name in names:
            b, n = fn()
            bad += b
            notes += n
    if names & {"supp_clustering_DE", "supp_clustering_F", "supp_clustering_C"}:
        b, n = extract_integrity()
        bad += b
        notes += n
    if images:
        if "supp_clustering_AB" in names:
            b, n = check_images("supp_clustering_AB", (691, 200))
            bad += b
            notes += n
        for name in ("supp_clustering_C", "supp_clustering_DE", "supp_clustering_F", "supp_clustering_F_legend"):
            if name.rsplit("_legend", 1)[0] in names:
                b, n = check_images(name, region_px(name), scale=1.0)
                bad += b
                notes += n
    return bad, notes
