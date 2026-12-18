"""Fig 4A to 4H, the gene communities: the data panels of the placed page (FA "final" variant).

The v8 manuscript makes the community figure Fig 4 (it was Fig 5). The panels moved up one letter
(5B to 4A ... 5I to 4H). The original builds and the reference files keep their names.

  fig4a   community timing (108 rows, 3 to 15 h), hyperLOPIT enrichment block (gray, -log10 q) and
          FA enrichment block (teal, and the budding column in olive). Code: fig4a_profiles.py.
  fig4b   peak wheel (the 108 communities at their expression peak) and the 8 FA annotation cards.
          Code: fig4b_peak_wheel.py, card numbers fig4b_fa_counts.py.
  fig4c   regulatory detail of rea002 (ROP65), narrow version. Code: fig4cfh_community_detail.py.
  fig4d   the ROP65 neighborhood in rea002 (network, expression and accessibility). Matplotlib.
          Code: fig4d_rop65_network.py.
  fig4f   regulatory detail of rea009 (ROP67).
  fig4h   regulatory detail of rea028 (ACM1).

Fig 4E, 4G and 4I are microscopy images (not made here).
Reads data/communities/, data/annotation/ (variant "final"), the GO table of data/consensus/ and the
output of stage 17e (community_compositions_fa_enrichment.tsv).
"""
from __future__ import annotations

import pandas as pd

import assets as A
from common import OUT, write_tsv

ORDER = 20
PANELS = {
    "fig4a": "Fig 4A, community timing and enrichment",
    "fig4b": "Fig 4B, peak wheel and annotation cards",
    "fig4c": "Fig 4C, regulatory detail of rea002",
    "fig4d": "Fig 4D, ROP65 neighborhood",
    "fig4f": "Fig 4F, regulatory detail of rea009",
    "fig4h": "Fig 4H, regulatory detail of rea028",
}
DETAIL = {"fig4c": "rea002", "fig4f": "rea009", "fig4h": "rea028"}


def make_fig4a() -> None:
    import fig4a_profiles as P
    P.FIG5B_FAE_BASE = "fig4a"
    timing = P.load_row_order()
    cyc = P.compute_row_cycle(timing)
    r = P.build_fig5b(timing, cyc, budding=True, fa_enrich=True)
    write_tsv(r["heat"], "fig4a_heat.tsv", [
        "Fig 4A, gray block: hyperLOPIT compartment enrichment of each community, one row per community in the row order of the panel.",
        "row: the row (1 = top). One column per compartment with at least one significant community, in the column order of the panel.",
        "Value: -log10 q (BH over the 108 x 17 compartment tests). Empty: q >= 0.05 (not drawn). The color is capped at 10.",
    ])
    write_tsv(r["annotation"], "fig4a_fa_enrichment_drawn.tsv", [
        "Fig 4A, teal block and budding column: enrichment of the Functional Annotator (FA) calls, one row per community in the row order of the panel.",
        "Columns: the 8 teal columns, as 'compartment (term of the column)', and the budding (curated) column.",
        "Value: -log10 q of the one-sided hypergeometric test (BH over 108 x 9 = 972 tests). Empty: q >= 0.05 (not drawn). The color is capped at 10.",
    ])
    write_tsv(fig4a_timeline(P, timing, cyc["order"]), "fig4a_timeline.tsv", [
        "Fig 4A, timeline: one row per community, in the row order of the panel (row 1 = top).",
        "rise_h, peak_h, fall_h: the rise, peak and fall times of the mean expression profile, in cycle hours (0 to 6). They are the columns E rise, E peak and E fall of the table gene_communities.",
        "The panel draws them on an unrolled axis of two cycles (3 to 15 h, ticks 3, 0, 3, 0, 3): the cycle hour t is drawn at t + 6 k. When fall_h < rise_h, the on time wraps past 6 h.",
        "markers: the regulator markers of the row, as 'window mode factor' items, separated by '; '. window: the window center (h, 0 to 5.75). mode: activation (up triangle) or repression (down triangle).",
        "A marker shows a window in which at least 70% of the significant regulator tests of the community (fdr < 1e-10) have the same mode. factor: the factor of that mode with the smallest fdr. Empty: no marker.",
    ], quote_text=True)
    write_tsv(P.fa_enrichment_table(), "fig4a_fa_enrichment.tsv", [
        "Fig 4A: all 972 FA enrichment tests (108 communities x 9 columns), from stage 17e.",
        "k: members with the term imputed. n: community size. K: analysis genes with the term imputed. N: 4,619 analysis genes.",
        "fold = (k / n) / (K / N). p = P(X >= k), hypergeometric. q: BH over the 972 tests. These are computed again from k, n, K and N.",
        "column: the Fig 4A column (apical complex = the conoid term GO:0020010). bucket: the header of the column.",
    ])


def fig4a_timeline(P, timing: pd.DataFrame, order: list[str]) -> pd.DataFrame:
    """Fig 4A, the timeline in cycle hours: rise, peak and fall of each row, and its regulator markers.

    The values are those that the panel draws (fig4a_profiles.build_main_traces with reg_mode="vote").
    The panel shifts them by whole cycles onto its axis of 3 to 15 h. verify.py checks the table against
    the figure JSON and against the published table gene_communities.
    """
    t = timing.set_index("cluster_id")
    markers = P.load_regulation_overlay_vote(order)
    rows = []
    for i, cid in enumerate(order, start=1):
        hits = sorted(markers.get(cid, []), key=lambda h: h["time_h"])
        rows.append({"row": i, "community": cid,
                     "rise_h": float(t.at[cid, "expr_rise_time"]),
                     "peak_h": float(t.at[cid, "expr_peak_time"]),
                     "fall_h": float(t.at[cid, "expr_fall_time"]),
                     "markers": "; ".join(f"{h['time_h']:.2f} {h['mode']} {h['factor']}" for h in hits)})
    return pd.DataFrame(rows)


def make_fig4b() -> None:
    import fig4b_peak_wheel as W
    W.FA_BASE = "fig4b"
    r = W.build_cards8(fa_cards=True)
    write_tsv(r["cards"], "fig4b_cards.tsv", [
        "Fig 4B, annotation cards: one row per card, top to bottom (the 8 badged communities by peak time).",
        "badge: the badge in the wheel and on the card (1 to 3 = the communities of Fig 4C, 4F and 4H, in their link colors).",
        "members: community size. imputed: members with the card term among their FA calls (the term or a catalog descendant). For rea028: a BUD call.",
        "known_imputed, new_imputed, known_not_imputed, other_call, no_call_segment: the bar segments (known = curated annotation with the term).",
        "new_hypothetical: new imputed members with a 'hypothetical protein' description.",
        "hl_flag, go_flag, fa_flag: the three squares (pass = q < 0.05, fail = not significant, na = no hyperLOPIT analog). hl_q, go_q, fa_q: the q values.",
    ], quote_text=True)
    write_tsv(r["counts"], "fig4b_fa_counts.tsv", [
        "Fig 4B: all card numbers and test values (the FA-final fa_imputation_counts.csv), one row per card.",
        "fa_k, fa_n, fa_K, fa_N, fa_fold, fa_p, fa_q: the FA test (hypergeometric, BH over 108 communities x 7 card terms = 756 tests).",
        "hl_*: hyperLOPIT compartment enrichment. go_*: curated GO enrichment (toxodb annotation, q_global). fa_tightness_null_p: the tightness test of the community.",
    ])
    write_tsv(A.community_timing()[["cluster_id", "size", "expr_peak_time"]], "fig4b_wheel.tsv", [
        "Fig 4B, wheel: each community is a block at its expression peak time (bins of 0.125 h), with a length proportional to its size.",
        "expr_peak_time: the peak of the mean expression profile (h, 0 to 6). The G1 wave peaks before 2 h.",
    ])


def make_detail(names: set[str]) -> None:
    import fig4cfh_community_detail as D
    reg = D.load_all()[0]
    if "fig4c" in names:
        D.ROP65_DETAIL_BASE = "fig4c"
        D.build_rop65_narrow(reg)
    cids = tuple(DETAIL[n] for n in ("fig4f", "fig4h") if n in names)
    if cids:
        D.build_onepage(reg, cids=cids, base_of={c: n for n, c in DETAIL.items()})
    prof = A.community_profiles_long()
    for n in sorted(names & set(DETAIL)):
        cid = DETAIL[n]
        t = reg[(reg["cluster_id"] == cid) & (reg["fdr"] < 0.05)]
        write_tsv(t[["factor", "time_h", "mode", "fdr", "signed_score"]].reset_index(drop=True), f"{n}_tests.tsv", [
            f"{PANELS[n]}: the significant regulator tests (fdr < 0.05) of {cid}, one dot each.",
            "factor: the row. time_h: the window (h). mode: activation (blue) or repression (red). fdr: BH over all tests; the dot size grows with -log10 fdr.",
            "Rows by factor: the factor with the smallest fdr on top.",
        ])
        p = prof[(prof["cluster_id"] == cid) & (prof["modality"] == "expression")].sort_values("time_h")
        write_tsv(p[["time_h", "mean", "std"]].reset_index(drop=True), f"{n}_profile.tsv", [
            f"{PANELS[n]}: the strip under the dots, the mean z-scored expression profile of {cid} (257 times, 0 to 6 h).",
            "mean: the plotted value. std: the SD over the members (not plotted).",
        ])


def make_fig4d() -> None:
    import fig4d_rop65_network as E
    E.BASE = "fig4d"
    r = E.main()
    OUT.mkdir(parents=True, exist_ok=True)
    # the two tables in the formats of the original files (compared byte for byte by verify.py)
    (OUT / "fig4d_numbers.tsv").write_text(r["d"]["numbers"].to_csv(sep="\t", index=False))
    r["nodes"].to_csv(OUT / "fig4d_nodes.csv", index=False)


def make(names: set[str]) -> None:
    if "fig4a" in names:
        make_fig4a()
    if "fig4b" in names:
        make_fig4b()
    if names & set(DETAIL):
        make_detail(names)
    if "fig4d" in names:
        make_fig4d()
