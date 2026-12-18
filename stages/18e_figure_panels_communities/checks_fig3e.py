"""Checks of Fig 3E: the fingerprint overview (fig3e_overview) and the similarity networks (fig3e_networks).

The figure JSON files are compared with the JSON files of the original build (data/reference/figures/fig3/,
relative tolerance 1e-12, nothing ignored). The TSV files are compared with the tables of the original
build, cell by cell. The fixed values of the original build (its assertions) are checked again on the
TSV files.
"""
from __future__ import annotations

import math

import pandas as pd

import fig3e_coreg_networks as CN
from common import REF
from verify_common import check_images, check_spec, compare_frames, read_tsv, same

ORDER = 30
PANELS = {"fig3e_overview": "Fig 3E (upper part)", "fig3e_networks": "Fig 3E (lower part)"}
FIG3 = REF / "fig3"
REF_OVERVIEW = "fig3_fp3e_v3_overview_provisional"
REF_NETWORKS = "fig4_coreg_similarity_time_6block_1x6_1page_pairs_provisional"
SIZE_PX = {"fig3e_overview": (624, 138), "fig3e_networks": (624, 142)}


def fixed(bad: list[str], what: str, got, want) -> None:
    if got != want:
        bad.append(f"{what}: {got!r}, original build {want!r}")


def check_summary(bad: list[str]) -> None:
    got = read_tsv("fig3e_overview_summary.tsv").set_index("key")["value"]
    ref = pd.read_csv(FIG3 / f"{REF_OVERVIEW.replace('overview', 'summary')}.csv").set_index("key")["value"]
    if list(got.index) != list(ref.index):
        bad.append(f"fig3e_overview_summary.tsv: keys {list(got.index)}, reference {list(ref.index)}")
        return
    for k in ref.index:
        a, b = str(got[k]), str(ref[k])
        try:
            ok = same(float(a), float(b))
        except ValueError:
            ok = a == b
        if not ok:
            bad.append(f"fig3e_overview_summary.tsv: {k}: {a!r}, reference {b!r}")
    s = got.to_dict()
    fixed(bad, "summary consensus_edges", int(s["consensus_edges"]), 308098)
    fixed(bad, "summary genes_roster", int(s["genes_roster"]), 4619)
    fixed(bad, "summary pair_windows_called", s["pair_windows_called"],
          "AAF1__AP2XI-5:18/24;Cdc5__SNIP1:3/24;DMAP1__EPL1:24/24")
    fixed(bad, "summary cdc5_snip1_windows_h", s["cdc5_snip1_windows_h"], "0.25;5.25;5.50")
    fixed(bad, "summary null_B", int(s["null_B"]), 1000)
    fixed(bad, "summary r_layer_transform", s["r_layer_transform"], "sqrt")
    c = float(s["closeness"])
    if not abs(float(s["theta_deg"]) - 90 * (1 - c)) < 1e-6:
        bad.append("summary: theta_deg is not 90 (1 - closeness)")
    if not abs(float(s["excess_closeness"]) - (c - float(s["null_mean"]))) < 1e-5:
        bad.append("summary: excess_closeness is not closeness - null_mean")


def check_overview(bad: list[str], notes: list[str]) -> None:
    b, n = check_spec("fig3e_overview", FIG3 / f"{REF_OVERVIEW}.json")
    bad += b
    notes += n
    fp = read_tsv("fig3e_overview_fingerprints.tsv")
    bad += compare_frames("fig3e_overview_fingerprints.tsv", fp,
                          pd.read_csv(FIG3 / "fig3_fp3e_v3_fingerprints_provisional.csv"))
    calls = read_tsv("fig3e_overview_calls.tsv")
    bad += compare_frames("fig3e_overview_calls.tsv", calls, pd.read_csv(FIG3 / "fig3_fp3e_v3_calls_provisional.csv"))
    check_summary(bad)
    # fixed values of the original build
    fixed(bad, "fingerprints: genes", len(fp), 753)
    groups = fp.group.value_counts().to_dict()
    fixed(bad, "fingerprints: AAF1 only", groups.get("AAF1_only"), 105)
    fixed(bad, "fingerprints: AP2XI-5 only", groups.get("AP2XI-5_only"), 453)
    fixed(bad, "fingerprints: opposite sign", groups.get("shared_opposite"), 16)
    fixed(bad, "fingerprints: same sign", groups.get("shared_activation", 0) + groups.get("shared_repression", 0), 179)
    n_called = calls.groupby("pair_id").active.sum().to_dict()
    fixed(bad, "calls: called windows per pair", n_called, {"AAF1__AP2XI-5": 18, "Cdc5__SNIP1": 3, "DMAP1__EPL1": 24})
    fixed(bad, "calls: rows", len(calls), 72)


def check_networks(bad: list[str], notes: list[str]) -> None:
    b, n = check_spec("fig3e_networks", FIG3 / f"{REF_NETWORKS}.json")
    bad += b
    notes += n
    e = read_tsv("fig3e_networks_edges.tsv")
    ref = pd.read_csv(FIG3 / f"{REF_NETWORKS}_edges.csv")
    cols = [c for c in ref.columns if c not in ("panel", "base")]   # file name columns of the original build
    bad += compare_frames("fig3e_networks_edges.tsv", e, ref, cols=cols)
    notes.append("fig3e_networks_edges.tsv: columns panel and base of the original table not compared "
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
    if "fig3e_overview" in names:
        check_overview(bad, notes)
    if "fig3e_networks" in names:
        check_networks(bad, notes)
    if images:
        for base, ref in (("fig3e_overview", REF_OVERVIEW), ("fig3e_networks", REF_NETWORKS)):
            if base in names:
                b, n = check_images(base, SIZE_PX[base], FIG3 / f"{ref}.png")
                bad += b
                notes += n
    return bad, notes
