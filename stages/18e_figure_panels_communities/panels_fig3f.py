"""Fig 3F: the gene fingerprint schematic (plotly). See fingerprint_schematic.py.

The v8 manuscript moves this panel from Fig 5A to Fig 3F."""
from __future__ import annotations

import common

ORDER = 10
PANELS = {"fig3f": "Fig 3F, gene fingerprint schematic"}

HEADERS = {
    "fingerprint_R": [
        "Fig 3F, step 2 (R+ and R- rows): the R fingerprint of ROP65 (TGME49_305270).",
        "One row for each half (activation, repression), window (time_h, the window center) and factor.",
        "row_in_network: the network has a row for this window and factor.",
        "weight: the consensus edge weight w. half_weight: max(w, 0) for activation, max(-w, 0) for repression.",
        "sqrt_half_weight: the square root of half_weight.",
        "fingerprint_value: sqrt_half_weight divided by the length of the vector of the gene (all halves).",
        "The panel colors the heatmap tiles with fingerprint_value > 0.",
    ],
    "profiles_EA": [
        "Fig 3F, step 2 (E and A rows): the expression (E) and accessibility (A) embedding of ROP65 and ROP48.",
        "sample: 0 to 255 (the 6 h end point is not used). time_h: the time of the sample.",
        "profile_scaled: the scaled profile. derivative: its periodic central difference.",
        "profile_unit, derivative_unit: the two after centering and scaling to unit length.",
        "The panel draws profile_unit (solid line) and derivative_unit (dashed line) of ROP65 only.",
    ],
    "genes": [
        "Fig 3F, steps 3 and 4: the 15 genes of the heatmaps, in the order of the rows and columns.",
        "For each tracked gene (anchor: ROP65, ROP67, ACM1): the anchor and the 4 genes with the highest",
        "co-association to it (120 resamples, 4,619 genes). Ties go to the smaller fused distance d_REA.",
        "community: the gene community (unassigned: no community). support: the support of the gene.",
        "anchor_cutoff_coassoc and anchor_n_tied_at_cutoff: the co-association of the last gene taken and",
        "the number of genes with that value. bar_color: the color of the side bar.",
    ],
    "distances": [
        "Fig 3F, steps 3 and 4: the matrices of the heatmaps, one row for each pair of the 15 genes.",
        "layer: R, E, A (the per-view distances), fused (d_REA, their mean) or coassoc (the co-association).",
        "The panel scales each distance map to its off-diagonal range. The co-association scale is 0 to 1.",
    ],
    "summary": [
        "Fig 3F, step 4: the numbers of the consensus clustering and of the selection of the 15 genes.",
        "recompute_max_abs_diff: the largest difference between the distances of the clustering rerun and",
        "the distances computed again here from the fingerprints (R, E, A).",
    ],
}

#: The tables with hex colors (bar_color). Their text fields are written in quotes.
QUOTED = {"genes"}


def make(names: set[str]) -> None:
    if "fig3f" not in names:
        return
    import fingerprint_schematic as F
    fig, tables = F.make()
    common.export_plotly(fig, "fig3f")
    for key, df in tables.items():
        common.write_tsv(df, f"fig3f_{key}.tsv", HEADERS[key], quote_text=key in QUOTED)
