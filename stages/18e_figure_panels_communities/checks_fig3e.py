"""Checks of Fig 3E: the fingerprint overview of HDAC3 and MORC, with the similarity circle of one block.

The figure JSON is compared with the JSON of the original build (data/reference/figures/fig3/,
fig3_fp3e_rearr2_overview_provisional, relative tolerance 1e-12, nothing ignored). The TSV files are
compared with the tables of the original build, cell by cell. The fixed values of the original build
(its assertions and its printed numbers) are checked again on the TSV files. The drawn edges of the
circle must be the edges of the same block in the six-block circles of Fig 5A (the check of the
original build, against the reference of that edge table).
"""
from __future__ import annotations

import pandas as pd

from common import REF
from verify_common import check_images, check_spec, compare_frames, read_tsv, same

ORDER = 5
PANELS = {"fig3e": "Fig 3E, regulator similarity"}
FIG3 = REF / "fig3"
REF_BASE = "fig3_fp3e_rearr2"
REF_OVERVIEW = f"{REF_BASE}_overview_provisional"
REF_STRIP_EDGES = "fig4_coreg_similarity_time_6block_1x6_1page_pairs_provisional_edges.csv"
SIZE_PX = (624, 128)


def ref_table(kind: str) -> pd.DataFrame:
    return pd.read_csv(FIG3 / f"{REF_BASE}_{kind}_provisional.csv")


def fixed(bad: list[str], what: str, got, want) -> None:
    if got != want:
        bad.append(f"{what}: {got!r}, original build {want!r}")


def check_summary(bad: list[str]) -> None:
    got = read_tsv("fig3e_summary.tsv").set_index("key")["value"]
    ref = ref_table("summary").set_index("key")["value"]
    if list(got.index) != list(ref.index):
        bad.append(f"fig3e_summary.tsv: keys {list(got.index)}, reference {list(ref.index)}")
        return
    for k in ref.index:
        a, b = str(got[k]), str(ref[k])
        try:
            ok = same(float(a), float(b))
        except ValueError:
            ok = a == b
        if not ok:
            bad.append(f"fig3e_summary.tsv: {k}: {a!r}, reference {b!r}")
    s = got.to_dict()
    fixed(bad, "summary pair", s["pair"], "HDAC3__MORC")
    fixed(bad, "summary window_h", float(s["window_h"]), 1.0)
    fixed(bad, "summary consensus_edges", int(s["consensus_edges"]), 308098)
    fixed(bad, "summary genes_roster", int(s["genes_roster"]), 4619)
    fixed(bad, "summary pair_windows_called", s["pair_windows_called"], "HDAC3__MORC:24/24")
    fixed(bad, "summary null_B", int(s["null_B"]), 1000)
    fixed(bad, "summary r_layer_transform", s["r_layer_transform"], "sqrt")
    fixed(bad, "summary circle_block", s["circle_block"], "1–2 h")
    fixed(bad, "summary circle_block_windows_h", s["circle_block_windows_h"], "1.00;1.25;1.50;1.75")
    fixed(bad, "summary circle_pair_called_in_block", s["circle_pair_called_in_block"], "4/4")
    fixed(bad, "summary circle edges (drawn, gray, labeled nodes)",
          (int(s["circle_edges_drawn"]), int(s["circle_edges_gray"]), int(s["circle_nodes_labeled"])), (16, 15, 13))
    c = float(s["closeness"])
    if not abs(float(s["theta_deg"]) - 90 * (1 - c)) < 1e-6:
        bad.append("summary: theta_deg is not 90 (1 - closeness)")
    if not abs(float(s["excess_closeness"]) - (c - float(s["null_mean"]))) < 1e-5:
        bad.append("summary: excess_closeness is not closeness - null_mean")


def check_fig3e(bad: list[str], notes: list[str]) -> None:
    b, n = check_spec("fig3e", FIG3 / f"{REF_OVERVIEW}.json")
    bad += b
    notes += n
    fp = read_tsv("fig3e_fingerprints.tsv")
    bad += compare_frames("fig3e_fingerprints.tsv", fp, ref_table("fingerprints"))
    calls = read_tsv("fig3e_calls.tsv")
    bad += compare_frames("fig3e_calls.tsv", calls, ref_table("calls"))
    edges = read_tsv("fig3e_circle_edges.tsv")
    bad += compare_frames("fig3e_circle_edges.tsv", edges, ref_table("circle_edges"))
    check_summary(bad)
    # fixed values of the original build
    fixed(bad, "fingerprints: genes", len(fp), 1578)
    groups = fp.group.value_counts().to_dict()
    fixed(bad, "fingerprints: HDAC3 only", groups.get("HDAC3_only"), 311)
    fixed(bad, "fingerprints: MORC only", groups.get("MORC_only"), 219)
    fixed(bad, "fingerprints: opposite sign", groups.get("shared_opposite"), 9)
    fixed(bad, "fingerprints: same sign", groups.get("shared_activation", 0) + groups.get("shared_repression", 0), 1039)
    fixed(bad, "calls: rows", len(calls), 24)
    fixed(bad, "calls: called windows", int(calls.active.sum()), 24)
    # the drawn edges of the circle = the edges of the same block in the six-block circles (Fig 5A)
    block = edges.block.iloc[0]
    st = pd.read_csv(FIG3 / REF_STRIP_EDGES)
    st = st[(st.block == block) & (st.fraction_active >= 0.5)]
    fixed(bad, "circle: drawn edges = edges of the block in the six-block circles",
          sorted(edges.pair_id[edges.drawn]), sorted(st.pair_id))
    notes.append(f"fig3e: the {int(edges.drawn.sum())} drawn edges of the circle are the edges of block {block} "
                 "of the six-block circles (reference of Fig 5A)")


def check(names: set[str], images: bool = True) -> tuple[list[str], list[str]]:
    bad, notes = [], []
    if "fig3e" not in names:
        return bad, notes
    check_fig3e(bad, notes)
    if images:
        b, n = check_images("fig3e", SIZE_PX, FIG3 / f"{REF_OVERVIEW}.png")
        bad += b
        notes += n
    return bad, notes
