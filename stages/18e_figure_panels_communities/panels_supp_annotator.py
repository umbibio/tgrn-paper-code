"""supp_annotator, "Functional annotator": panels D and E.

  D  composition of the community rea101: gene equivalents of each term, the unresolved and the
     unavailable members, as a share of all members
  E  tightness of the rhoptry community rea002 against its 1,000 matched random sets (left), and the
     observed tightness of all 108 communities against their matched-null mean (right)

Reads the outputs of the Functional Annotator (variant "final") in data/annotation/. The 1,000 null
draws of rea002 are a fixed input (data/annotation/tightness_null_draws/), see the README of the stage.
Panels A, B and C are drawn schematics and are not made. The drawing code is supp_render_panels.py.
"""
from __future__ import annotations

import pandas as pd

import supp_render_panels as R
from common import DATA, RUN, save_mpl, write_tsv
from legacy_csv import read_csv

ORDER = 70
KEY, TITLE = "supp_annotator", "Functional annotator"
PANELS = {f"{KEY}_D": f"{KEY} D", f"{KEY}_E": f"{KEY} E"}
CT = DATA / "annotation" / "community_functional_tightness"
DRAWS = DATA / "annotation" / "tightness_null_draws" / "rhoptry_community_null_draws.csv"
ITEM = {f"{KEY}_D": "annot_composition", f"{KEY}_E": "annot_tightness"}
CID = "ml101"


def emit(name: str, fig) -> None:
    import matplotlib.pyplot as plt
    save_mpl(fig, name, png_dpi=600, pdf_dpi=600)
    if RUN["items"] and RUN["images"]:
        from pathlib import Path
        d = Path(RUN["items"])
        d.mkdir(parents=True, exist_ok=True)
        fig.savefig(d / f"{ITEM[name]}.pdf", dpi=600)
    plt.close(fig)


def summary() -> pd.DataFrame:
    return read_csv(CT / "community_tightness_summary.csv")


def tightness_tables(summ: pd.DataFrame) -> tuple[pd.DataFrame, pd.Series]:
    """The tables of panel E that the original read from the item builds community-tightness-all_fa4619
    (community_tightness.csv) and community-composition-tightness_fa4619 (rhoptry_community_tightness.csv).
    Both hold the values of the stored REA tightness summary. Here they are taken from that summary."""
    rea = summ[summ["geometry"] == "REA"].copy()
    rea.insert(0, "community", rea["community_id"].str.replace(r"^ml", "rea", regex=True))
    allc = rea[["community", "community_id", "n_members_delivered", "n_members_analysis", "n_resolved",
                "raw_tightness", "null_mean", "null_sd", "null_z", "null_percentile", "p_plus1",
                "null_draws"]].sort_values("community").reset_index(drop=True)
    assert len(allc) == 108
    obs = allc[allc["community"] == "rea002"].iloc[0]
    return allc, obs


def make(names: set[str]) -> None:
    summ = summary()
    if f"{KEY}_D" in names:
        comp = read_csv(CT / "community_composition.csv")
        emit(f"{KEY}_D", R.annot_composition(comp, summ))
        rea = summ[summ["geometry"] == "REA"]
        s = rea[rea["community_id"] == CID].iloc[0]
        c = comp[(comp["geometry"] == "REA") & (comp["community_id"] == CID)].sort_values("composition_rank")
        n = int(s["n_members_analysis"])
        t = pd.concat([c[["set_id", "set_name", "namespace", "fractional_gene_equivalents"]],
                       pd.DataFrame({"set_id": ["", ""], "set_name": ["unresolved members", "unavailable members"],
                                     "namespace": ["", ""],
                                     "fractional_gene_equivalents": [s["n_unresolved"], s["n_unavailable"]]})],
                      ignore_index=True).rename(columns={"fractional_gene_equivalents": "gene_equivalents"})
        t.insert(0, "row", range(1, len(t) + 1))
        t["share_of_members_pct"] = t["gene_equivalents"] / n * 100
        write_tsv(t, f"{KEY}_D.tsv", [
            f"{KEY} ({TITLE}), panel D: composition of the community rea101 (REA, suite id {CID}), {n} members, "
            f"{int(s['n_resolved'])} resolved. One row per bar, top to bottom.",
            "set_id, set_name, namespace: the term and its GO namespace (bar color). The last two rows are the unresolved and the unavailable members.",
            "gene_equivalents: each resolved gene counts 1, split equally over its calls (the number at the bar). "
            "share_of_members_pct: gene_equivalents / members x 100 (bar length).",
        ])
        print(f"{KEY} D: rea101, {n} members, {len(c)} terms")
    if f"{KEY}_E" in names:
        draws = read_csv(DRAWS)
        allc, obs = tightness_tables(summ)
        emit(f"{KEY}_E", R.annot_tightness(draws, obs, allc))
        write_tsv(allc.assign(p_below_005=allc["p_plus1"] < 0.05), f"{KEY}_E.tsv", [
            f"{KEY} ({TITLE}), panel E, right: the 108 communities (REA). community: rea id. community_id: suite id.",
            "raw_tightness: observed tightness T_C (y axis). null_mean, null_sd: mean and SD of the 1,000 matched random sets (x axis, error bar). "
            "null_z: (T_C - null mean) / null SD. p_plus1: (1 + draws at or above T_C) / 1,001.",
            "p_below_005: p_plus1 < 0.05 (filled point), else open point. rea002 is circled.",
        ])
        write_tsv(draws, f"{KEY}_E_null_draws.tsv", [
            f"{KEY} ({TITLE}), panel E, left: the tightness of the 1,000 matched random sets of rea002 (suite id ml002), the histogram (30 bins).",
            f"Observed T_C {obs['raw_tightness']:.6f} (off scale), null mean {obs['null_mean']:.6f}, SD {obs['null_sd']:.6f}, "
            f"z {obs['null_z']:.4f}, p_C = 1/1,001.",
        ])
        print(f"{KEY} E: rea002 T_C {obs['raw_tightness']:.3f}, {int((allc.p_plus1 < 0.05).sum())} of 108 with p_C < 0.05")
