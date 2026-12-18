"""Checks of Fig 5A (the gene fingerprint schematic).

The figure JSON must equal the JSON of the original build (fig4_fingerprint_schematic_1page_5a_v3_provisional)
number by number (relative difference 1e-12; the run gives 0). The tables must equal the tables of the
original build exactly: fig4_fingerprint_rop65_R.csv and fig4_fingerprint_EA.csv (the gene slice;
written by the same code of the original build) and the three fig4_fingerprint_5a_v3_*_provisional.csv
tables of the run.
"""
from __future__ import annotations

from common import REF
from fp_verify import compare_table, extract_integrity
from verify_common import check_images, check_spec

ORDER = 10
PANELS = {"fig5a": "Fig 5A, gene fingerprint schematic"}
R5 = REF / "fig5"
BASE = "fig4_fingerprint_schematic_1page_5a_v3_provisional"


def check(names: set[str], images: bool = True) -> tuple[list[str], list[str]]:
    bad, notes = [], []
    if "fig5a" not in names:
        return bad, notes
    for b, n in (check_spec("fig5a", R5 / f"{BASE}.json"),
                 compare_table("fig5a_fingerprint_R.tsv", R5 / "fig4_fingerprint_rop65_R.csv"),
                 compare_table("fig5a_profiles_EA.tsv", R5 / "fig4_fingerprint_EA.csv"),
                 compare_table("fig5a_genes.tsv", R5 / "fig4_fingerprint_5a_v3_genes_provisional.csv"),
                 compare_table("fig5a_distances.tsv", R5 / "fig4_fingerprint_5a_v3_distances_provisional.csv"),
                 compare_table("fig5a_summary.tsv", R5 / "fig4_fingerprint_5a_v3_summary_provisional.csv",
                               as_text=True),
                 extract_integrity()):
        bad += b
        notes += n
    if images:
        b, n = check_images("fig5a", (624, 141), R5 / f"{BASE}.png")
        bad += b
        notes += n
    return bad, notes
