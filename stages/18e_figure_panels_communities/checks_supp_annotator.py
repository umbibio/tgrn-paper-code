"""Checks of supp_annotator (Functional annotator), panels D and E.

Panel E is compared with the tables of the item builds community-tightness-all_fa4619 and
community-composition-tightness_fa4619 (data/reference/figures/), equal to the 12th significant digit.
Panel D has no table of the original build. Its TSV is compared with the source tables in
data/annotation/ and with the fixed values of the figure caption (2026-10-28 draft, FA final). The full
figures of the original build are checked with run.py --items (see the README of the stage).
"""
from __future__ import annotations

import numpy as np

from common import REF
from legacy_csv import read_csv
from panels_supp_annotator import CID, CT, DRAWS, KEY, PANELS, summary
from verify_common import check_images, compare_frames, read_tsv, same

ORDER = 70
SIZE_MM = {f"{KEY}_D": (78.0, 56.0), f"{KEY}_E": (94.0, 56.0)}
ALL = REF / "community-tightness-all_fa4619" / "community_tightness.csv"
RHO = REF / "community-composition-tightness_fa4619" / "rhoptry_community_tightness.csv"


def fixed(bad: list[str], what: str, got, want) -> None:
    if got != want:
        bad.append(f"{what}: {got!r}, caption {want!r}")


def check(names: set[str], images: bool = True) -> tuple[list[str], list[str]]:
    bad, notes = [], []
    summ = summary()
    rea = summ[summ["geometry"] == "REA"]
    fixed(bad, "REA communities", len(rea), 108)
    fixed(bad, "unavailable members in REA communities", int(rea["n_unavailable"].sum()), 0)
    if f"{KEY}_D" in names:
        t = read_tsv(f"{KEY}_D.tsv").fillna({"set_id": "", "namespace": ""})
        comp = read_csv(CT / "community_composition.csv")
        c = comp[(comp["geometry"] == "REA") & (comp["community_id"] == CID)].sort_values("composition_rank")
        s = rea[rea["community_id"] == CID].iloc[0]
        terms = t.iloc[: len(c)].reset_index(drop=True)
        bad += compare_frames(f"{KEY}_D.tsv", terms.rename(columns={"gene_equivalents": "fractional_gene_equivalents"}),
                              c.reset_index(drop=True), cols=["set_id", "set_name", "namespace",
                                                              "fractional_gene_equivalents"])
        tail = t.iloc[len(c):]
        fixed(bad, "D last rows", list(tail["set_name"]), ["unresolved members", "unavailable members"])
        fixed(bad, "D unresolved, unavailable", [float(x) for x in tail["gene_equivalents"]], [1.0, 0.0])
        fixed(bad, "D members", int(s["n_members_analysis"]), 10)
        fixed(bad, "D resolved", int(s["n_resolved"]), 9)
        mass = float(t["gene_equivalents"].sum())
        if not same(mass, 10.0, rtol=1e-9):
            bad.append(f"{KEY}_D: gene equivalents and unresolved members sum to {mass!r}, not the 10 members")
        unres = sorted(rea.loc[rea["n_unresolved"] > 0, "community_id"].str.replace("ml", "rea"))
        fixed(bad, "communities with unresolved members", unres, ["rea006", "rea041", "rea064", "rea101"])
        notes.append(f"{KEY}_D.tsv: {len(c)} terms of rea101 equal to community_composition.csv (rtol 1e-12). "
                     f"10 members, 9 resolved, 1 unresolved, 0 unavailable. The bars sum to the 10 members")
    if f"{KEY}_E" in names:
        t = read_tsv(f"{KEY}_E.tsv")
        ref = read_csv(ALL)
        cols = ["community", "community_id", "n_members_delivered", "n_members_analysis", "n_resolved",
                "raw_tightness", "null_mean", "null_sd", "null_z", "null_percentile", "p_plus1", "null_draws"]
        bad += compare_frames(f"{KEY}_E.tsv", t, ref, cols=cols)
        sig = int((t["p_plus1"] < 0.05).sum())
        fixed(bad, "E communities with p_C < 0.05", sig, 96)
        fixed(bad, "E p_below_005", list(t["p_below_005"].astype(bool)), list(t["p_plus1"] < 0.05))
        o = t[t["community"] == "rea002"].iloc[0]
        fixed(bad, "E rea002 T_C", f"{o['raw_tightness']:.3f}", "0.284")
        fixed(bad, "E rea002 null mean", f"{o['null_mean']:.3f}", "0.043")
        fixed(bad, "E rea002 null SD", f"{o['null_sd']:.4f}", "0.0027")
        fixed(bad, "E rea002 z", f"{o['null_z']:.1f}", "90.5")
        fixed(bad, "E rea002 members", int(o["n_members_analysis"]), 176)
        fixed(bad, "E rea002 p_C x 1,001", round(o["p_plus1"] * 1001), 1)
        d = read_tsv(f"{KEY}_E_null_draws.tsv")
        dref = read_csv(DRAWS)
        bad += compare_frames(f"{KEY}_E_null_draws.tsv", d, dref, rtol=0)
        rho = read_csv(RHO).iloc[0]
        v = d["tightness"].to_numpy()
        for what, got, want in (("mean", v.mean(), o["null_mean"]), ("SD", v.std(ddof=1), o["null_sd"]),
                                ("rerun mean", v.mean(), rho["rerun_null_mean"]),
                                ("rerun SD", v.std(ddof=1), rho["rerun_null_sd"])):
            if not same(got, want, rtol=1e-12):
                bad.append(f"{KEY}_E: null draws {what} {got!r}, stored {want!r}")
        fixed(bad, "E null draws", len(v), 1000)
        fixed(bad, "E draws at or above T_C", int((v >= o["raw_tightness"]).sum()), int(rho["rerun_draws_at_or_above"]))
        for c in ("raw_tightness", "null_mean", "null_sd", "null_z", "p_plus1"):
            if not same(o[c], rho[c]):
                bad.append(f"{KEY}_E: rea002 {c} {o[c]!r}, rhoptry_community_tightness.csv {rho[c]!r}")
        mx = float(np.abs(v.mean() - o["null_mean"]))
        notes.append(f"{KEY}_E.tsv: 108 communities equal to community-tightness-all_fa4619/community_tightness.csv "
                     f"(rtol 1e-12). 96 with p_C < 0.05. rea002 values match the caption and "
                     f"rhoptry_community_tightness.csv")
        notes.append(f"{KEY}_E_null_draws.tsv: 1,000 draws. Their mean and SD equal the stored null mean and SD "
                     f"(|diff| of the mean {mx:.1g}). 0 draws at or above T_C")
    if images:
        for n in sorted(names & set(PANELS)):
            w, h = SIZE_MM[n]
            b, nt = check_images(n, (w / 25.4 * 600, h / 25.4 * 600), scale=1.0)
            bad += b
            notes += nt
    return bad, notes
