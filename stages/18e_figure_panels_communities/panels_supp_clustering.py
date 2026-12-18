"""supp_clustering ("Clustering"): the data panels A to F.

  supp_clustering_AB  panels A and B: the gene-fingerprint schematic (plotly; one region of the page)
  supp_clustering_C   panel C: distributions of the per-layer and fused distances (matplotlib)
  supp_clustering_DE  panels D and E: co-association block and support (matplotlib; one region)
  supp_clustering_F   panel F: mean profiles and timing of the community of ROP65 (matplotlib; the plots
                      and, in supp_clustering_F_legend, the legend)

Each matplotlib panel is the region of the page in the full figure of the original item (mm from the
top-left corner of the item). The JSON of supp_clustering_AB holds the full item gene-fingerprint-schematic.
The page uses its region 0, 2.5, 131.5, 52.9 mm (the item part D, community sizes, is not on the page).
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

import common

ORDER = 60
PANELS = {
    "supp_clustering_AB": "supp_clustering A and B, gene fingerprints and per-layer distances",
    "supp_clustering_C": "supp_clustering C, distributions of the layer distances",
    "supp_clustering_DE": "supp_clustering D and E, co-association and support",
    "supp_clustering_F": "supp_clustering F, profiles and timing of the community of ROP65",
}
# item of the original build and the regions of the page (mm, x0, y0, x1, y1 from the top-left corner)
REGIONS = {
    "supp_clustering_AB": ("gene-fingerprint-schematic", (0.0, 2.5, 131.5, 52.9)),
    "supp_clustering_C": ("layer-distance-distributions", (0.0, 1.4, 182.9, 51.5)),
    "supp_clustering_DE": ("ensemble-clustering-commitment", (0.0, 43.6, 182.9, 123.1)),
    "supp_clustering_F": ("community-profile-timing", (0.0, 0.0, 182.9, 52.3)),
    "supp_clustering_F_legend": ("community-profile-timing", (0.0, 54.6, 182.9, 57.8)),
}

H_AB = {
    "fingerprint_R": [
        "supp_clustering A (gene fingerprint): the R fingerprint of ROP65 (TGME49_305270).",
        "One row for each half (activation, repression), window (time_h, the window center) and factor.",
        "weight: the consensus edge weight w. half_weight: max(w, 0) for activation, max(-w, 0) for repression.",
        "fingerprint_value: the square root of half_weight divided by the length of the vector of the gene.",
        "The panel colors the heatmap tiles with fingerprint_value > 0.",
    ],
    "profiles_EA": [
        "supp_clustering A (gene fingerprint): the expression (E) and accessibility (A) embedding of ROP65 and ROP48.",
        "sample: 0 to 255 (the 6 h end point is not used). profile_unit and derivative_unit: the centered profile",
        "and its periodic central difference, each scaled to unit length. The panel draws those of ROP65.",
    ],
    "pair_distances": [
        "supp_clustering B: the per-layer distance of ROP65 (gene_g) and ROP48 (gene_h).",
        "s: the cosine similarity of the two fingerprints of the layer. theta: the layer normalizer.",
        "d = arccos(s) / theta. The fused distance is the mean of the three layer distances.",
    ],
    "summary": [
        "supp_clustering A and B: the numbers of the consensus network, the clustering and the ROP65 fingerprint.",
    ],
}
H_C = {
    "histograms": [
        "supp_clustering C: gene pairs per 0.02 bin of each distance (layer R, E, A or fused).",
        "pairs_all: all pairs of the 4,619 clustered genes. pairs_within: the pairs of genes of the same community.",
        "pairs_all_dR1 (fused only): the pairs with d_R = 1 (no shared regulatory coordinate), hatched in the panel.",
        "For R, the bins hold the pairs with d_R < 1. The row with bin_lo = bin_hi = 1 holds the pairs with d_R = 1.",
        "The panel shows the counts as percent of all pairs or of the pairs within communities.",
    ],
    "summary": [
        "supp_clustering C: the numbers of the panel (medians, means, shares) over the same pairs.",
    ],
}
H_DE = {
    "coassoc_block": [
        "supp_clustering D: the co-association a(g, h) of the 392 genes of the panel, in consensus-tree order.",
        "a(g, h): the share of the replicates that drew both genes and put them in one cluster (float32 values).",
    ],
    "block_genes": [
        "supp_clustering D: the 392 genes of the block, in the order of the rows and columns.",
        "consensus_group: the group of the consensus tree (cut at 0.7). outcome: the side-bar color.",
        "support: the mean co-association of the gene to the other genes of its group.",
    ],
    "support_histogram": [
        "supp_clustering E: genes per 0.02 bin of support, by outcome (stacked bars of the panel).",
    ],
    "numbers": [
        "supp_clustering D and E: the numbers of the ensemble clustering and of the block.",
    ],
}
H_F = {
    "profiles": [
        "supp_clustering F: the profiles of the community of ROP65 (rea002) at 257 times, 0 to 6 h.",
        "community_mean and community_sd: the mean and the SD of the 176 member profiles (band: mean +/- SD).",
        "rop65, rop48: the scaled profiles of ROP65 and ROP48.",
    ],
    "timing": [
        "supp_clustering F: the timing descriptors of the mean profile (rounded to 6 decimals, as plotted).",
        "half_level: trough + amplitude / 2. rise_time and fall_time: the crossings of half_level around the peak.",
        "fwhm: the time from rise to fall (the shaded interval).",
    ],
    "members": [
        "supp_clustering F: the 176 genes of the community of ROP65, with their support.",
    ],
}


def _items_dir() -> Path | None:
    return Path(common.RUN["items"]) if common.RUN["images"] and common.RUN["items"] else None


def _save(fig, names: list[str], item: str) -> None:
    """The regions of the page (or, with --items, the full figure as the original build saved it)."""
    import matplotlib.pyplot as plt
    out = _items_dir()
    if out is not None:
        out.mkdir(parents=True, exist_ok=True)
        fig.savefig(out / f"{item}.pdf", facecolor="white")
        fig.savefig(out / f"{item}.png", dpi=600, facecolor="white")
    else:
        for n in names:
            common.save_mpl(fig, n, crop_mm=REGIONS[n][1], png_dpi=600)
    plt.close(fig)


def make(names: set[str]) -> None:
    if "supp_clustering_AB" in names:
        import gene_fingerprint_schematic as G
        d = G.build_tables()
        common.export_plotly(G.draw(d), "supp_clustering_AB")
        common.write_tsv(d["r"], "supp_clustering_AB_fingerprint_R.tsv", H_AB["fingerprint_R"])
        common.write_tsv(d["ea"], "supp_clustering_AB_profiles_EA.tsv", H_AB["profiles_EA"])
        common.write_tsv(d["dist"], "supp_clustering_AB_pair_distances.tsv", H_AB["pair_distances"])
        common.write_tsv(pd.Series(d["summary"], name="value").rename_axis("key").reset_index(),
                         "supp_clustering_AB_summary.tsv", H_AB["summary"])
    if "supp_clustering_C" in names:
        import layer_distance_distributions as L
        Hh, s = L.build_tables()
        common.write_tsv(Hh, "supp_clustering_C_distance_histograms.tsv", H_C["histograms"])
        common.write_tsv(pd.Series(s, name="value").rename_axis("key").reset_index(),
                         "supp_clustering_C_distance_summary.tsv", H_C["summary"])
        if common.RUN["images"]:
            _save(L.plot(Hh, s), ["supp_clustering_C"], L.ID)
    if "supp_clustering_DE" in names:
        import ensemble_clustering_commitment as E
        G_, bg, B, Ht, n = E.build_tables()
        blk = pd.DataFrame(B.astype("float32"), columns=bg.gene_id.tolist())
        blk.insert(0, "gene_id", bg.gene_id.to_numpy())
        common.write_tsv(blk, "supp_clustering_DE_coassoc_block.tsv", H_DE["coassoc_block"])
        common.write_tsv(bg, "supp_clustering_DE_block_genes.tsv", H_DE["block_genes"])
        common.write_tsv(Ht, "supp_clustering_DE_support_histogram.tsv", H_DE["support_histogram"])
        common.write_tsv(pd.Series(n, name="value").rename_axis("key").reset_index(),
                         "supp_clustering_DE_numbers.tsv", H_DE["numbers"])
        if common.RUN["images"]:
            _save(E.plot(G_, bg, B, Ht, n), ["supp_clustering_DE"], E.ID)
    if "supp_clustering_F" in names:
        import community_profile_timing as T
        P, Tm, Mb = T.build_tables()
        common.write_tsv(P, "supp_clustering_F_profiles.tsv", H_F["profiles"])
        common.write_tsv(Tm, "supp_clustering_F_timing.tsv", H_F["timing"])
        common.write_tsv(Mb, "supp_clustering_F_members.tsv", H_F["members"])
        if common.RUN["images"]:
            _save(T.plot(P, Tm), ["supp_clustering_F", "supp_clustering_F_legend"], T.ID)
