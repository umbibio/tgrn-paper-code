"""Checks of Fig 5A: the similarity networks of the six 1 h blocks (the lower part of Fig 3E before v8).

The figure JSON is compared with the JSON of the original build (data/reference/figures/fig3/,
relative tolerance 1e-12, nothing ignored). The edge table is compared with the table of the original
build, cell by cell. The fixed values of the original build (node order, highlighted pairs, edge rule)
are checked again.
"""
from __future__ import annotations

import math

import pandas as pd

import coreg_networks as CN
from common import REF
from verify_common import check_images, check_spec, compare_frames, read_tsv

ORDER = 30
PANELS = {"fig5a": "Fig 5A, similarity networks of the six 1 h blocks"}
FIG3 = REF / "fig3"                     # reference folder of the original build (its name is kept)
REF_NETWORKS = "fig4_coreg_similarity_time_6block_1x6_1page_pairs_provisional"
SIZE_PX = (624, 142)


def fixed(bad: list[str], what: str, got, want) -> None:
    if got != want:
        bad.append(f"{what}: {got!r}, original build {want!r}")


def check_fig5a(bad: list[str], notes: list[str]) -> None:
    b, n = check_spec("fig5a", FIG3 / f"{REF_NETWORKS}.json")
    bad += b
    notes += n
    e = read_tsv("fig5a_edges.tsv")
    ref = pd.read_csv(FIG3 / f"{REF_NETWORKS}_edges.csv")
    cols = [c for c in ref.columns if c not in ("panel", "base")]   # file name columns of the original build
    bad += compare_frames("fig5a_edges.tsv", e, ref, cols=cols)
    notes.append("fig5a_edges.tsv: columns panel and base of the original table not compared "
                 "(the name of the original output)")
    # fixed values: node order, highlighted pairs, edge rule
    fixed(bad, "networks: node order by CUT&RUN peaks", CN.load_factor_order(), CN.CNR_ORDER)
    fixed(bad, "networks: blocks", sorted(e.block.unique()), sorted(b_[0] for b_ in CN.BLOCKS_6EQUAL))
    fixed(bad, "networks: highlighted pairs", sorted(e[e.highlighted].pair_id.unique()), sorted(CN.HIGHLIGHT_PIDS))
    rule = (e.fraction_active >= 0.5) | e.highlighted
    fixed(bad, "networks: drawn = (fraction >= 0.5) or highlighted", bool((rule == e.drawn).all()), True)
    fixed(bad, "networks: 4 windows per block", sorted(e.n_windows.unique().tolist()), [4])
    bad_frac = [i for i, (a, w, f) in enumerate(zip(e.n_active, e.n_windows, e.fraction_active))
                if not math.isclose(a / w, f, rel_tol=0, abs_tol=0)]
    fixed(bad, "networks: fraction_active = n_active / n_windows", bad_frac, [])


def check(names: set[str], images: bool = True) -> tuple[list[str], list[str]]:
    bad, notes = [], []
    if "fig5a" not in names:
        return bad, notes
    check_fig5a(bad, notes)
    if images:
        b, n = check_images("fig5a", SIZE_PX, FIG3 / f"{REF_NETWORKS}.png")
        bad += b
        notes += n
    return bad, notes
