"""Fig 3E, regulator similarity: the fingerprint overview of the worked pair HDAC3 and MORC.

  fig3e   steps 1 to 4: factor slice, R fingerprints of HDAC3 and MORC in one window (1.00 h, picked by
          the window rule), compare by angle, and the regulator-similarity circle of the 1 h block of
          that window (1-2 h). Drawing code: fig3e_fingerprint_overview.py, with a second instance of
          coreg_networks.py for the circle.

The v8 manuscript places this build in Fig 3E. The six-block circles that were the lower part of Fig 3E
before v8 are now Fig 5A (panels_fig5a.py). The gene fingerprint schematic under Fig 3E is Fig 3F
(panels_fig3f.py).

Reads data/consensus/front_rea__cons50/ (consensus network and gene roster), data/coregulation/
(Functional Annotator Suite, variant "final") and data/cnr/ (CUT&RUN peak counts, for the node order).
"""
from __future__ import annotations

import pandas as pd

import fig3e_fingerprint_overview as FO
from common import export_plotly, write_tsv

ORDER = 5
PANELS = {"fig3e": "Fig 3E, regulator similarity"}


def make_fig3e() -> None:
    d = FO.load()
    export_plotly(FO.draw(d), "fig3e")
    w = d["s"]["window_h"]
    write_tsv(d["genes"], "fig3e_fingerprints.tsv", [
        f"Fig 3E, step 2: the R fingerprints of HDAC3 (a) and MORC (b) in the window at {w:.2f} h.",
        "One row for each gene that is a target of one or both factors in this window, in the order of the plot.",
        "w_a, w_b: the edge weight of the consensus network (empty when the gene is not a target).",
        "f_a, f_b: sign(w) x sqrt(|w|), the plotted fingerprint value.",
        "group: shared_activation, shared_repression (same sign), shared_opposite, HDAC3_only or MORC_only.",
        "product: |f_a| x |f_b| for genes with the same sign, else 0. product_signed: product with the sign of w.",
        "size_key: the sort key in each group (product, or the larger |f| for the other genes). group_rank: the group order.",
    ])
    write_tsv(d["pair_calls"], "fig3e_calls.tsv", [
        "Fig 3E: the per-window calls of the worked pair HDAC3 and MORC (not drawn in this build).",
        "time: the time of the window (h), 0.00 to 5.75 in steps of 0.25. closeness_observed and null_q99: the stored values of the window.",
        "active: the window is called (all four gates hold). block: the 1 h block of the window.",
        "block_called: the number of called windows in the block. block_edge_solid: block_called is 2 or more.",
        "label, color: the row label and the row color of the original build.",
    ], quote_text=True)
    s = pd.Series(d["s"], name="value").rename_axis("key").reset_index()
    write_tsv(s, "fig3e_summary.tsv", [
        f"Fig 3E: the numbers of the worked pair HDAC3 and MORC in the window at {w:.2f} h, and of the circle of step 4.",
        "The panel text shows these values. They are the stored values of pair_frames.csv.gz, params.json and method.json.",
        "window_rule: how the window is picked. dot: the sum of the same-sign products. norm2_a, norm2_b: the squared lengths.",
        "cos, theta_deg, closeness: the angle between the two fingerprints. closeness = 1 - theta / 90 degrees.",
        "null_mean, null_q99, null_max: the null of the window (null_B randomized networks).",
        "gate_*: the fixed limits of the call. excess_closeness = closeness - null_mean.",
        "circle_*: the 1 h block of step 4, its windows, the calls of the pair in the block, the drawn edges and the labeled nodes.",
    ])
    write_tsv(d["circle"]["edges"], "fig3e_circle_edges.tsv", [
        "Fig 3E, step 4: the edges of the circle, one row for each similarity-family pair, in the 1 h block of the worked window.",
        "sum: the called windows of the pair in the block. count: the windows in the block (4). fraction = sum / count.",
        "highlighted: the worked pair (magenta). drawn: fraction is 0.5 or more, or the pair is highlighted.",
        "color, opacity: the drawn line (gray for the other pairs, opacity from 0.35 at fraction 0.5 to 1 at fraction 1).",
        f"Circle radius: {d['circle']['radius']:g} px (1 px = 0.75 pt).",
    ], quote_text=True)


def make(names: set[str]) -> None:
    if "fig3e" in names:
        make_fig3e()
