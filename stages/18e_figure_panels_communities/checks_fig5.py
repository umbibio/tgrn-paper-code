"""Checks of Fig 5B to 5I (panels_fig5.py).

Plotly panels (5B, 5C, 5D, 5G, 5I): the figure JSON is compared with the JSON of the original build
(data/reference/figures/fig5/), value by value, relative tolerance 1e-12. Not compared: the metadata
strings that name the source file of the FA tables (absolute paths of the original workspace).
In 5B the -log10 q values of the FA block differ from the original by up to 2e-14 (relative): the
q values are identical, the log10 function of the two Python builds differs in the last digits.
The drawn tables of 5B and the card table of 5C are compared with the tables of the original build,
the full card numbers of 5C with the FA-final fa_imputation_counts.csv.

Fig 5E (matplotlib): the node table (positions of the seeded spring layout) and the numbers table
must have the same bytes as the original files.
"""
from __future__ import annotations

import filecmp
import json

import pandas as pd

from common import OUT, REF
from verify_common import check_images, check_spec, compare_frames, read_tsv

ORDER = 20
PANELS = {"fig5b": "Fig 5B", "fig5c": "Fig 5C", "fig5d": "Fig 5D", "fig5e": "Fig 5E", "fig5g": "Fig 5G",
          "fig5i": "Fig 5I"}
FIG5 = REF / "fig5"
REF_BASE = {
    "fig5b": "fig4_community_profiles_faenrich_fa4619_provisional",
    "fig5c": "fig4_peak_wheel_fa_fa4619_provisional",
    "fig5d": "fig4_community_detail_rea002_1page_narrow_provisional",
    "fig5e": "fig4_rop65_network",
    "fig5g": "fig4_community_detail_rea009_1page",
    "fig5i": "fig4_community_detail_rea028_1page",
}
IGNORE = {
    "fig5b": ("layout.meta.fig5b.annotation_source", "layout.meta.fig5b.budding_source"),
    "fig5c": ("layout.meta.peak_wheel_fa_provisional.source",),
}
# fixed values of the placed panels (from the original builds and captions)
FIG5B_CELLS = 105          # FA cells with q < 0.05 (teal block + budding column)
FIG5C_IMPUTED = {"rea012": (78, 92), "rea007": (46, 128), "rea028": (38, 38), "rea009": (104, 106),
                 "rea002": (176, 176), "rea005": (130, 130), "rea018": (42, 58), "rea006": (124, 129)}


def size_of(ref_json) -> tuple[float, float]:
    with open(ref_json) as fh:
        lay = json.load(fh)["layout"]
    return float(lay["width"]), float(lay["height"])


def check_fig5b(bad: list[str], notes: list[str]) -> None:
    hb = REF_BASE["fig5b"]
    got = read_tsv("fig5b_heat.tsv")
    ref = pd.read_csv(FIG5 / f"{hb}_heat_neglog10q.csv")
    bad += compare_frames("fig5b_heat.tsv", got, ref)
    got = read_tsv("fig5b_fa_enrichment_drawn.tsv")
    ref = pd.read_csv(FIG5 / f"{hb}_annotation_neglog10q.csv")
    bad += compare_frames("fig5b_fa_enrichment_drawn.tsv", got, ref, rtol=1e-12)
    n = int(got.iloc[:, 2:].notna().to_numpy().sum())
    if n != FIG5B_CELLS:
        bad.append(f"fig5b: {n} FA cells drawn, original {FIG5B_CELLS}")
    full = read_tsv("fig5b_fa_enrichment.tsv")
    if len(full) != 972 or int((full["q"] < 0.05).sum()) != FIG5B_CELLS:
        bad.append("fig5b_fa_enrichment.tsv: not 972 tests with 105 q < 0.05")
    notes.append(f"fig5b: heat and FA tables equal the original tables; {n} FA cells drawn")


def check_fig5c(bad: list[str], notes: list[str]) -> None:
    got = read_tsv("fig5c_cards.tsv")
    ref = pd.read_csv(FIG5 / f"{REF_BASE['fig5c']}_cards.csv", dtype={"badge": str})
    got["badge"] = got["badge"].astype(str)
    bad += compare_frames("fig5c_cards.tsv", got, ref)
    cnt = read_tsv("fig5c_fa_counts.tsv")
    cnt["badge"] = cnt["badge"].astype(str)
    bad += compare_frames("fig5c_fa_counts.tsv", cnt,
                          pd.read_csv(FIG5 / "fa_imputation_counts.csv", dtype={"badge": str}))
    for r in cnt.itertuples():
        if FIG5C_IMPUTED.get(r.cluster_id) != (r.imputed, r.members):
            bad.append(f"fig5c: {r.cluster_id} imputed {r.imputed}/{r.members}, original "
                       f"{FIG5C_IMPUTED.get(r.cluster_id)}")
    notes.append("fig5c: card table and fa_imputation_counts.csv equal the original tables")


def check_fig5e(bad: list[str], notes: list[str], images: bool) -> None:
    for got, ref in (("fig5e_nodes.csv", "fig4_rop65_network_nodes.csv"),
                     ("fig5e_numbers.tsv", "fig4_rop65_network_numbers.tsv")):
        if not (OUT / got).is_file():
            bad.append(f"{got}: missing")
        elif not filecmp.cmp(OUT / got, FIG5 / ref, shallow=False):
            bad.append(f"{got}: bytes differ from the original {ref}")
    with open(OUT / "fig5e.json") as fh, open(FIG5 / f"{REF_BASE['fig5e']}.json") as fr:
        if json.load(fh) != json.load(fr):
            bad.append("fig5e.json: differs from the original (size and metadata)")
    notes.append("fig5e: node positions (fig5e_nodes.csv) and numbers table: identical bytes to the original files")
    if images:
        b, n = check_images("fig5e", size_of(FIG5 / f"{REF_BASE['fig5e']}.json"), FIG5 / f"{REF_BASE['fig5e']}.png")
        bad += b
        notes += n


def check(names: set[str], images: bool = True) -> tuple[list[str], list[str]]:
    bad: list[str] = []
    notes: list[str] = []
    for p in PANELS:
        if p not in names:
            continue
        if p == "fig5e":
            check_fig5e(bad, notes, images)
            continue
        ref = FIG5 / f"{REF_BASE[p]}.json"
        b, n = check_spec(p, ref, ignore=IGNORE.get(p, ()))
        bad += b
        notes += n
        if p == "fig5b":
            check_fig5b(bad, notes)
        if p == "fig5c":
            check_fig5c(bad, notes)
        if p in ("fig5d", "fig5g", "fig5i"):
            for suffix in ("tests", "profile"):
                if not (OUT / f"{p}_{suffix}.tsv").is_file():
                    bad.append(f"{p}_{suffix}.tsv: missing")
        if images:
            b, n = check_images(p, size_of(ref), FIG5 / f"{REF_BASE[p]}.png")
            bad += b
            notes += n
    return bad, notes
