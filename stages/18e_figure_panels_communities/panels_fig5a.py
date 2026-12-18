"""Fig 5A, regulator similarity over time: the similarity networks of the six 1 h blocks.

  fig5a   one circle per 1 h block. An edge joins two factors of the similarity family when the pair
          is called in at least 2 of the 4 windows of the block. Three pairs are highlighted in their
          own colors (AAF1 and AP2XI-5, Cdc5 and SNIP1, DMAP1 and EPL1). Drawing code: coreg_networks.py.

This strip was the lower part of Fig 3E before the v8 manuscript. The v8 manuscript places the same
circles in Fig 5A, in a later layout of the original script (a title, a key and the per-window call
rows, 180 mm wide). See NOTES.md.

Reads data/coregulation/ (Functional Annotator Suite, variant "final") and data/cnr/ (CUT&RUN peak
counts, for the node order).
"""
from __future__ import annotations

import coreg_networks as CN
from common import export_plotly, write_tsv

ORDER = 30
PANELS = {"fig5a": "Fig 5A, similarity networks of the six 1 h blocks"}


def make_fig5a() -> None:
    fig, edges, radius = CN.build_strip()
    export_plotly(fig, "fig5a")
    write_tsv(edges, "fig5a_edges.tsv", [
        "Fig 5A: the edges of the similarity networks, one row for each similarity-family pair and 1 h block.",
        "n_active: the number of called windows of the pair in the block. n_windows: the windows in the block (4).",
        "fraction_active = n_active / n_windows.",
        "drawn: the edge is in the plot (fraction_active is 0.5 or more, or the pair is highlighted).",
        "highlighted: one of the three pairs in their own colors. A highlighted pair with fraction_active below 0.5 is a dotted line.",
        f"Circle radius: {radius:g} px (1 px = 0.75 pt).",
    ])


def make(names: set[str]) -> None:
    if "fig5a" in names:
        make_fig5a()
