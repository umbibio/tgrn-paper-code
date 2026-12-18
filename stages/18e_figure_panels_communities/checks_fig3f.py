"""Checks of Fig 3F (the gene fingerprint schematic; Fig 5A before the v8 manuscript).

The figure JSON must equal the JSON of the original build that v8 places
(fig4_fingerprint_schematic_1page_5a_v8nums_provisional) number by number (relative difference 1e-12;
the run gives 0). The tables must equal the tables of the original build exactly:
fig4_fingerprint_rop65_R.csv and fig4_fingerprint_EA.csv (the gene slice; written by the same code of
the original build) and the three fig4_fingerprint_5a_v8nums_*_provisional.csv tables of the run.
"""
from __future__ import annotations

from common import REF
from fp_verify import compare_table, extract_integrity
from verify_common import check_images, check_spec

ORDER = 10
PANELS = {"fig3f": "Fig 3F, gene fingerprint schematic"}
R5 = REF / "fig5"                     # reference folder of the original build (its name is kept)
BASE = "fig4_fingerprint_schematic_1page_5a_v8nums_provisional"
TAG = "5a_v8nums"


def check(names: set[str], images: bool = True) -> tuple[list[str], list[str]]:
    bad, notes = [], []
    if "fig3f" not in names:
        return bad, notes
    for b, n in (check_spec("fig3f", R5 / f"{BASE}.json"),
                 compare_table("fig3f_fingerprint_R.tsv", R5 / "fig4_fingerprint_rop65_R.csv"),
                 compare_table("fig3f_profiles_EA.tsv", R5 / "fig4_fingerprint_EA.csv"),
                 compare_table("fig3f_genes.tsv", R5 / f"fig4_fingerprint_{TAG}_genes_provisional.csv"),
                 compare_table("fig3f_distances.tsv", R5 / f"fig4_fingerprint_{TAG}_distances_provisional.csv"),
                 compare_table("fig3f_summary.tsv", R5 / f"fig4_fingerprint_{TAG}_summary_provisional.csv",
                               as_text=True),
                 extract_integrity()):
        bad += b
        notes += n
    if images:
        b, n = check_images("fig3f", (624, 141), R5 / f"{BASE}.png")
        bad += b
        notes += n
    return bad, notes
