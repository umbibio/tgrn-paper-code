"""Fig 5B to 5I, the gene communities: the data panels of the placed page (FA "final" variant).

  fig5b   community timing (108 rows, 3 to 15 h), hyperLOPIT enrichment block (gray, -log10 q) and
          FA enrichment block (teal, and the budding column in olive). Code: fig5b_profiles.py.
  fig5c   peak wheel (the 108 communities at their expression peak) and the 8 FA annotation cards.
          Code: fig5c_peak_wheel.py, card numbers fig5c_fa_counts.py.
  fig5d   regulatory detail of rea002 (ROP65), narrow version. Code: fig5dgi_community_detail.py.
  fig5e   the ROP65 neighborhood in rea002 (network, expression and accessibility). Matplotlib.
          Code: fig5e_rop65_network.py.
  fig5g   regulatory detail of rea009 (ROP67).
  fig5i   regulatory detail of rea028 (ACM1).

Fig 5F, 5H and 5J are microscopy images (not made here).
Reads data/communities/, data/annotation/ (variant "final"), the GO table of data/consensus/ and the
output of stage 17e (community_compositions_fa_enrichment.tsv).
"""
from __future__ import annotations

import pandas as pd

import assets as A
from common import OUT, write_tsv

ORDER = 20
PANELS = {
    "fig5b": "Fig 5B, community timing and enrichment",
    "fig5c": "Fig 5C, peak wheel and annotation cards",
    "fig5d": "Fig 5D, regulatory detail of rea002",
    "fig5e": "Fig 5E, ROP65 neighborhood",
    "fig5g": "Fig 5G, regulatory detail of rea009",
    "fig5i": "Fig 5I, regulatory detail of rea028",
}
DETAIL = {"fig5d": "rea002", "fig5g": "rea009", "fig5i": "rea028"}


def make_fig5b() -> None:
    import fig5b_profiles as P
    P.FIG5B_FAE_BASE = "fig5b"
    timing = P.load_row_order()
    r = P.build_fig5b(timing, P.compute_row_cycle(timing), budding=True, fa_enrich=True)
    write_tsv(r["heat"], "fig5b_heat.tsv", [
        "Fig 5B, gray block: hyperLOPIT compartment enrichment of each community, one row per community in the row order of the panel.",
        "row: the row (1 = top). One column per compartment with at least one significant community, in the column order of the panel.",
        "Value: -log10 q (BH over the 108 x 17 compartment tests). Empty: q >= 0.05 (not drawn). The color is capped at 10.",
    ])
    write_tsv(r["annotation"], "fig5b_fa_enrichment_drawn.tsv", [
        "Fig 5B, teal block and budding column: enrichment of the Functional Annotator (FA) calls, one row per community in the row order of the panel.",
        "Columns: the 8 teal columns, as 'compartment (term of the column)', and the budding (curated) column.",
        "Value: -log10 q of the one-sided hypergeometric test (BH over 108 x 9 = 972 tests). Empty: q >= 0.05 (not drawn). The color is capped at 10.",
    ])
    write_tsv(P.fa_enrichment_table(), "fig5b_fa_enrichment.tsv", [
        "Fig 5B: the FA enrichment test of all 972 cells (108 communities x 9 columns), from stage 17e.",
        "k: members with the term imputed. n: community size. K: analysis genes with the term imputed. N: 4,619 analysis genes.",
        "fold = (k / n) / (K / N). p = P(X >= k), hypergeometric. q: BH over the 972 tests. These are computed again from k, n, K and N.",
        "column: the Fig 5B column (apical complex = the conoid term GO:0020010). bucket: the header of the column.",
    ])


def make_fig5c() -> None:
    import fig5c_peak_wheel as W
    W.FA_BASE = "fig5c"
    r = W.build_cards8(fa_cards=True)
    write_tsv(r["cards"], "fig5c_cards.tsv", [
        "Fig 5C, annotation cards: one row per card, top to bottom (the 8 badged communities by peak time).",
        "badge: the badge in the wheel and on the card (1 to 3 = the communities of Fig 5D, 5G and 5I, in their link colors).",
        "members: community size. imputed: members with the card term among their FA calls (the term or a catalog descendant). For rea028: a BUD call.",
        "known_imputed, new_imputed, known_not_imputed, other_call, no_call_segment: the bar segments (known = curated annotation with the term).",
        "new_hypothetical: new imputed members with a 'hypothetical protein' description.",
        "hl_flag, go_flag, fa_flag: the three squares (pass = q < 0.05, fail = not significant, na = no hyperLOPIT analog). hl_q, go_q, fa_q: the q values.",
    ])
    write_tsv(r["counts"], "fig5c_fa_counts.tsv", [
        "Fig 5C: all card numbers and test values (the FA-final fa_imputation_counts.csv), one row per card.",
        "fa_k, fa_n, fa_K, fa_N, fa_fold, fa_p, fa_q: the FA test (hypergeometric, BH over 108 communities x 7 card terms = 756 tests).",
        "hl_*: hyperLOPIT compartment enrichment. go_*: curated GO enrichment (toxodb annotation, q_global). fa_tightness_null_p: the tightness test of the community.",
    ])
    write_tsv(A.community_timing()[["cluster_id", "size", "expr_peak_time"]], "fig5c_wheel.tsv", [
        "Fig 5C, wheel: each community is a block at its expression peak time (bins of 0.125 h), with a length proportional to its size.",
        "expr_peak_time: the peak of the mean expression profile (h, 0 to 6). The G1 wave peaks before 2 h.",
    ])


def make_detail(names: set[str]) -> None:
    import fig5dgi_community_detail as D
    reg = D.load_all()[0]
    if "fig5d" in names:
        D.ROP65_DETAIL_BASE = "fig5d"
        D.build_rop65_narrow(reg)
    cids = tuple(DETAIL[n] for n in ("fig5g", "fig5i") if n in names)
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


def make_fig5e() -> None:
    import fig5e_rop65_network as E
    E.BASE = "fig5e"
    r = E.main()
    OUT.mkdir(parents=True, exist_ok=True)
    # the two tables in the formats of the original files (compared byte for byte by verify.py)
    (OUT / "fig5e_numbers.tsv").write_text(r["d"]["numbers"].to_csv(sep="\t", index=False))
    r["nodes"].to_csv(OUT / "fig5e_nodes.csv", index=False)


def make(names: set[str]) -> None:
    if "fig5b" in names:
        make_fig5b()
    if "fig5c" in names:
        make_fig5c()
    if names & set(DETAIL):
        make_detail(names)
    if "fig5e" in names:
        make_fig5e()
