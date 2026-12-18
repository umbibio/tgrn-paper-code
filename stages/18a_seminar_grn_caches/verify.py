"""Stage 18a: compare outputs/18a_seminar_grn_caches/ with the stored seminar caches.

Each file is compared with data/reference/seminar/<same name>: CSV tables cell by cell, JSON
values key by key, NPZ arrays element by element. Strings, booleans and integers must be
identical. Floats must agree to a relative difference of 1e-9. The script also reports the files
whose content is identical to the reference.

Run: uv run python stages/18a_seminar_grn_caches/verify.py
"""
from __future__ import annotations

import sys
from pathlib import Path

from tgrn_paper.compare import compare_csv, compare_json, compare_npz, same_text

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "outputs" / "18a_seminar_grn_caches"
REF = ROOT / "data" / "reference" / "seminar"
RTOL = 1e-9
FILES = [
    "grn_oat_sweep.csv", "grn_rep_tf_per_window.csv", "grn_rep_factor_window.csv", "grn_tf_de_gated.csv.gz",
    "grn_tf_cnr_q0.075.csv.gz", "grn_tf_peaks_q0.075.csv.gz", "grn_trim_MYB3_q0.075.csv",
    "grn_s3_grid5.csv", "grn_s4_nb_rep.csv",
    "grn_s6_cons50_factor_window.csv", "grn_s6_members.csv", "grn_s6_summary.json", "grn_s6_support_curve.csv",
    "grn_s6_support_hist.csv", "grn_s6_tf_window.npz", "grn_s6_weight_sample.csv.gz",
]


def verify() -> tuple[list[str], list[str]]:
    """Return (differences, notes). The verification passes when there are no differences."""
    bad, same, differ = [], [], []
    for f in FILES:
        got, ref = OUT / f, REF / f
        if f.endswith(".json"):
            bad += compare_json(f, got, ref, RTOL)
        elif f.endswith(".npz"):
            bad += compare_npz(f, got, ref, RTOL)
        else:
            bad += compare_csv(f, got, ref, RTOL)
        if not f.endswith(".npz"):
            (same if same_text(got, ref) else differ).append(f)
    notes = [f"same content as the reference: {', '.join(same)}",
             f"numbers within tolerance, text differs: {', '.join(differ) or 'none'}"]
    return bad, notes


def main() -> int:
    bad, notes = verify()
    for line in notes + bad:
        print(line)
    if bad:
        print(f"FAIL: {len(bad)} difference(s)")
        return 1
    print(f"PASS: the {len(FILES)} source data files match the stored source data")
    return 0


if __name__ == "__main__":
    sys.exit(main())
