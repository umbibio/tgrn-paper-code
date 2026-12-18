"""Checks of Fig 4A to 4H (panels_fig4.py). These were Fig 5B to 5I before the v8 manuscript.

Plotly panels (4A, 4B, 4C, 4F, 4H): the figure JSON is compared with the JSON of the original build
(data/reference/figures/fig5/), value by value, relative tolerance 1e-12. Not compared: the metadata
strings that name the source file of the FA tables (absolute paths of the original workspace).
In 4A the -log10 q values of the FA block differ from the original by up to 2e-14 (relative): the
q values are identical, the log10 function of the two Python builds differs in the last digits.
The drawn tables of 4A and the card table of 4B are compared with the tables of the original build,
the full card numbers of 4B with the FA-final fa_imputation_counts.csv.

Fig 4D (matplotlib): the node table (positions of the seeded spring layout) and the numbers table
must have the same bytes as the original files.
"""
from __future__ import annotations

import filecmp
import json

import pandas as pd

from common import DATA, OUT, REF, ROOT
from verify_common import check_images, check_spec, compare_frames, read_tsv

ORDER = 20
CYCLE = 6.0
PANELS = {"fig4a": "Fig 4A", "fig4b": "Fig 4B", "fig4c": "Fig 4C", "fig4d": "Fig 4D", "fig4f": "Fig 4F",
          "fig4h": "Fig 4H"}
FIG5 = REF / "fig5"                 # reference folder of the original builds (their names are kept)
REF_BASE = {
    "fig4a": "fig4_community_profiles_faenrich_fa4619_provisional",
    "fig4b": "fig4_peak_wheel_fa_fa4619_provisional",
    "fig4c": "fig4_community_detail_rea002_1page_narrow_provisional",
    "fig4d": "fig4_rop65_network",
    "fig4f": "fig4_community_detail_rea009_1page",
    "fig4h": "fig4_community_detail_rea028_1page",
}
IGNORE = {
    "fig4a": ("layout.meta.fig5b.annotation_source", "layout.meta.fig5b.budding_source"),
    "fig4b": ("layout.meta.peak_wheel_fa_provisional.source",),
}
# fixed values of the placed panels (from the original builds and captions)
FIG4A_CELLS = 105          # FA heatmap tiles with q < 0.05 (teal block + budding column)
FIG4B_IMPUTED = {"rea012": (78, 92), "rea007": (46, 128), "rea028": (38, 38), "rea009": (104, 106),
                 "rea002": (176, 176), "rea005": (130, 130), "rea018": (42, 58), "rea006": (124, 129)}


def size_of(ref_json) -> tuple[float, float]:
    with open(ref_json) as fh:
        lay = json.load(fh)["layout"]
    return float(lay["width"]), float(lay["height"])


def check_fig4a(bad: list[str], notes: list[str]) -> None:
    hb = REF_BASE["fig4a"]
    got = read_tsv("fig4a_heat.tsv")
    ref = pd.read_csv(FIG5 / f"{hb}_heat_neglog10q.csv")
    bad += compare_frames("fig4a_heat.tsv", got, ref)
    got = read_tsv("fig4a_fa_enrichment_drawn.tsv")
    ref = pd.read_csv(FIG5 / f"{hb}_annotation_neglog10q.csv")
    bad += compare_frames("fig4a_fa_enrichment_drawn.tsv", got, ref, rtol=1e-12)
    n = int(got.iloc[:, 2:].notna().to_numpy().sum())
    if n != FIG4A_CELLS:
        bad.append(f"fig4a: {n} FA heatmap tiles drawn, original {FIG4A_CELLS}")
    full = read_tsv("fig4a_fa_enrichment.tsv")
    if len(full) != 972 or int((full["q"] < 0.05).sum()) != FIG4A_CELLS:
        bad.append("fig4a_fa_enrichment.tsv: not 972 tests with 105 q < 0.05")
    notes.append(f"fig4a: heat and FA tables equal the original tables; {n} FA heatmap tiles drawn")
    check_fig4a_timeline(bad, notes)


def _on_cycle(x: float, t: float) -> bool:
    """True if the axis value x is the cycle hour t shifted by a whole number of cycles."""
    k = (x - t) / CYCLE
    return abs(k - round(k)) * CYCLE < 1e-9


def check_fig4a_timeline(bad: list[str], notes: list[str]) -> None:
    """fig4a_timeline.tsv against the figure JSON of Fig 4A and against the published per-community
    values of gene_communities (E rise, E peak, E fall, rounded to 2 decimals)."""
    name = "fig4a_timeline.tsv"
    if not (OUT / name).is_file():
        bad.append(f"{name}: missing")
        return
    tl = read_tsv(name)
    tl["markers"] = tl["markers"].fillna("")
    n_bad = len(bad)
    if len(tl) != 108 or list(tl["row"]) != list(range(1, 109)) or tl["community"].duplicated().any():
        bad.append(f"{name}: not 108 rows 1 to 108 with one row per community")
        return
    for col in ("rise_h", "peak_h", "fall_h"):
        if not tl[col].between(0, CYCLE).all():
            bad.append(f"{name}: {col} outside 0 to 6 h")
    marks = {}
    for r in tl.itertuples():
        for item in filter(None, r.markers.split("; ")):
            window, mode, factor = item.split(" ")
            marks[(r.row - 1, float(window), mode)] = factor

    # 1. The figure JSON: each drawn rise, fall, peak and marker is a value of the table, shifted by
    # whole cycles, and each value of the table is drawn.
    with open(OUT / "fig4a.json") as fh:
        fig = json.load(fh)
    traces = {t.get("name"): t for t in fig["data"]}
    if fig["layout"]["xaxis"]["range"] != [3.0, 15.0]:
        bad.append("fig4a.json: the x axis is not 3 to 15 h")
    for trace, col in (("Rise", "rise_h"), ("Fall", "fall_h"), ("Peak", "peak_h")):
        seen = set()
        for x, y in zip(traces[trace]["x"], traces[trace]["y"]):
            if not _on_cycle(x, tl.at[int(y), col]):
                bad.append(f"{name}: {trace} at x = {x} in row {int(y) + 1} is not {col} = {tl.at[int(y), col]}")
            seen.add(int(y))
        if seen != set(range(108)):
            bad.append(f"{name}: {trace} is not drawn in all 108 rows")
    drawn = set()
    for trace, mode in (("Activation", "activation"), ("Repression", "repression")):
        for x, y, hover in zip(traces[trace]["x"], traces[trace]["y"], traces[trace]["hovertext"]):
            key = next((k for k in marks if k[0] == int(y) and k[2] == mode and _on_cycle(x, k[1])), None)
            if key is None:
                bad.append(f"{name}: the {mode} marker at x = {x} in row {int(y) + 1} is not in the table")
                continue
            if f"top regulator: {marks[key]}<br>" not in hover:
                bad.append(f"{name}: the {mode} marker at x = {x} in row {int(y) + 1} is not of factor {marks[key]}")
            drawn.add(key)
    if drawn != set(marks):
        bad.append(f"{name}: {len(set(marks) - drawn)} markers of the table are not drawn")

    # 2. The published per-community values (E rise, E peak, E fall), and the stage 17d TSV when it is there.
    pub = pd.read_excel(DATA / "reference" / "gene_communities.xlsx", sheet_name="Per community")
    sources = [("gene_communities.xlsx", pub)]
    tsv17d = ROOT / "outputs" / "17d_tables_communities" / "gene_communities_per_community.tsv"
    if tsv17d.is_file():
        sources.append((tsv17d.name, pd.read_csv(tsv17d, sep="\t", comment="#")))
    for label, ref in sources:
        ref = ref.set_index("Community")
        for col, rcol in (("rise_h", "E rise"), ("peak_h", "E peak"), ("fall_h", "E fall")):
            want = ref.loc[tl["community"], rcol].to_numpy()
            if not (abs(tl[col].round(2).to_numpy() - want) < 1e-9).all():
                bad.append(f"{name}: {col} differs from {rcol} of {label}")
    if len(bad) == n_bad:
        notes.append(f"fig4a_timeline.tsv: rise, peak, fall and {len(marks)} markers agree with fig4a.json and "
                     f"with E rise, E peak and E fall of {' and '.join(s for s, _ in sources)}")


def check_fig4b(bad: list[str], notes: list[str]) -> None:
    got = read_tsv("fig4b_cards.tsv")
    ref = pd.read_csv(FIG5 / f"{REF_BASE['fig4b']}_cards.csv", dtype={"badge": str})
    got["badge"] = got["badge"].astype(str)
    bad += compare_frames("fig4b_cards.tsv", got, ref)
    cnt = read_tsv("fig4b_fa_counts.tsv")
    cnt["badge"] = cnt["badge"].astype(str)
    bad += compare_frames("fig4b_fa_counts.tsv", cnt,
                          pd.read_csv(FIG5 / "fa_imputation_counts.csv", dtype={"badge": str}))
    for r in cnt.itertuples():
        if FIG4B_IMPUTED.get(r.cluster_id) != (r.imputed, r.members):
            bad.append(f"fig4b: {r.cluster_id} imputed {r.imputed}/{r.members}, original "
                       f"{FIG4B_IMPUTED.get(r.cluster_id)}")
    notes.append("fig4b: card table and fa_imputation_counts.csv equal the original tables")


def check_fig4d(bad: list[str], notes: list[str], images: bool) -> None:
    for got, ref in (("fig4d_nodes.csv", "fig4_rop65_network_nodes.csv"),
                     ("fig4d_numbers.tsv", "fig4_rop65_network_numbers.tsv")):
        if not (OUT / got).is_file():
            bad.append(f"{got}: missing")
        elif not filecmp.cmp(OUT / got, FIG5 / ref, shallow=False):
            bad.append(f"{got}: bytes differ from the original {ref}")
    with open(OUT / "fig4d.json") as fh, open(FIG5 / f"{REF_BASE['fig4d']}.json") as fr:
        if json.load(fh) != json.load(fr):
            bad.append("fig4d.json: differs from the original (size and metadata)")
    notes.append("fig4d: node positions (fig4d_nodes.csv) and numbers table: identical bytes to the original files")
    if images:
        b, n = check_images("fig4d", size_of(FIG5 / f"{REF_BASE['fig4d']}.json"), FIG5 / f"{REF_BASE['fig4d']}.png")
        bad += b
        notes += n


def check(names: set[str], images: bool = True) -> tuple[list[str], list[str]]:
    bad: list[str] = []
    notes: list[str] = []
    for p in PANELS:
        if p not in names:
            continue
        if p == "fig4d":
            check_fig4d(bad, notes, images)
            continue
        ref = FIG5 / f"{REF_BASE[p]}.json"
        b, n = check_spec(p, ref, ignore=IGNORE.get(p, ()))
        bad += b
        notes += n
        if p == "fig4a":
            check_fig4a(bad, notes)
        if p == "fig4b":
            check_fig4b(bad, notes)
        if p in ("fig4c", "fig4f", "fig4h"):
            for suffix in ("tests", "profile"):
                if not (OUT / f"{p}_{suffix}.tsv").is_file():
                    bad.append(f"{p}_{suffix}.tsv: missing")
        if images:
            b, n = check_images(p, size_of(ref), FIG5 / f"{REF_BASE[p]}.png")
            bad += b
            notes += n
    return bad, notes
