"""Fig 3E, regulator similarity: the fingerprint overview (upper part) and the similarity networks of
the six 1 h blocks (lower part).

  fig3e_overview   steps 1 to 4 (factor slice, R fingerprints of AAF1 and AP2XI-5 in the 3.25 h window,
                   compare by angle, calibrate and call) and the per-window calls of the three
                   highlighted pairs. Drawing code: fig3e_fingerprint_overview.py.
  fig3e_networks   one circle per 1 h block. An edge joins two factors of the similarity family when
                   the pair is called in at least 2 of the 4 windows of the block. Drawing code:
                   fig3e_coreg_networks.py.

Reads data/consensus/front_rea__cons50/ (consensus network and gene roster), data/coregulation/
(Functional Annotator Suite, variant "final") and data/cnr/ (CUT&RUN peak counts, for the node order).
"""
from __future__ import annotations

import pandas as pd

import fig3e_coreg_networks as CN
import fig3e_fingerprint_overview as FO
from common import export_plotly, write_tsv

ORDER = 30
PANELS = {"fig3e_overview": "Fig 3E (upper part)", "fig3e_networks": "Fig 3E (lower part)"}


def make_overview() -> None:
    d = FO.load()
    export_plotly(FO.draw(d), "fig3e_overview")
    write_tsv(d["genes"], "fig3e_overview_fingerprints.tsv", [
        "Fig 3E, upper part, step 2: the R fingerprints of AAF1 (a) and AP2XI-5 (b) in the window at 3.25 h.",
        "One row for each gene that is a target of one or both factors in this window, in the order of the plot.",
        "w_a, w_b: the edge weight of the consensus network (empty when the gene is not a target).",
        "f_a, f_b: sign(w) x sqrt(|w|), the plotted fingerprint value.",
        "group: shared_activation, shared_repression (same sign), shared_opposite, AAF1_only or AP2XI-5_only.",
        "product: |f_a| x |f_b| for genes with the same sign, else 0. product_signed: product with the sign of w.",
        "size_key: the sort key in each group (product, or the larger |f| for the other genes). group_rank: the group order.",
    ])
    write_tsv(d["pair_calls"], "fig3e_overview_calls.tsv", [
        "Fig 3E, upper part, call rows: the per-window calls of the three highlighted pairs.",
        "time: the time of the window (h), 0.00 to 5.75 in steps of 0.25. closeness_observed and null_q99: the stored values of the window.",
        "active: the window is called (all four gates hold). block: the 1 h block of the window.",
        "block_called: the number of called windows in the block. block_edge_solid: block_called is 2 or more.",
        "label, color: the row label and the row color in the plot.",
    ])
    s = pd.Series(d["s"], name="value").rename_axis("key").reset_index()
    write_tsv(s, "fig3e_overview_summary.tsv", [
        "Fig 3E, upper part: the numbers of the worked pair AAF1 and AP2XI-5 in the window at 3.25 h.",
        "The panel text shows these values. They are the stored values of pair_frames.csv.gz, params.json and method.json.",
        "dot: the sum of the same-sign products. norm2_a, norm2_b: the squared lengths. unit_length: sqrt of norm2.",
        "cos, theta_deg, closeness: the angle between the two fingerprints. closeness = 1 - theta / 90 degrees.",
        "null_mean, null_q99, null_max: the null of the window (null_B randomized networks).",
        "gate_*: the fixed limits of the call. excess_closeness = closeness - null_mean.",
    ])


def make_networks() -> None:
    fig, edges, radius = CN.build_strip()
    export_plotly(fig, "fig3e_networks")
    write_tsv(edges, "fig3e_networks_edges.tsv", [
        "Fig 3E, lower part: the edges of the similarity networks, one row for each similarity-family pair and 1 h block.",
        "n_active: the number of called windows of the pair in the block. n_windows: the windows in the block (4).",
        "fraction_active = n_active / n_windows.",
        "drawn: the edge is in the plot (fraction_active is 0.5 or more, or the pair is highlighted).",
        "highlighted: one of the three pairs in their own colors. A highlighted pair with fraction_active below 0.5 is a dotted line.",
        f"Circle radius: {radius:g} px (1 px = 0.75 pt).",
    ])


def make(names: set[str]) -> None:
    if "fig3e_overview" in names:
        make_overview()
    if "fig3e_networks" in names:
        make_networks()
