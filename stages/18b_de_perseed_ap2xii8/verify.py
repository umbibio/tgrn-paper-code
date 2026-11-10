"""Stage 18b: compare outputs/18b_de_perseed_ap2xii8/ with the stored seminar caches.

Each file is compared cell by cell with data/reference/seminar/<same name>. Strings and integers
must be identical. Floats must agree to a relative difference of 1e-9.

AP2XII-8.stage5_rerun_check.json is a different case. Its max_abs_diff_* fields are differences at
rounding level between the pooled result and the delivered table. They must be below 1e-10, and they
must agree with the reference to an absolute difference of 1e-15. elapsed_s is not compared.

The script also reports the files whose content is identical to the reference.

Run: uv run python stages/18b_de_perseed_ap2xii8/verify.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

from tgrn_paper.compare import compare_csv, compare_json, compare_values, same_text

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "outputs" / "18b_de_perseed_ap2xii8"
REF = ROOT / "data" / "reference" / "seminar"
PRE = "AP2XII-8.stage5_"
RTOL = 1e-9
DIFF_MAX, DIFF_ATOL = 1e-10, 1e-15


def check_rerun(got: dict, ref: dict) -> list[str]:
    name = f"{PRE}rerun_check.json"
    if list(got) != list(ref):
        return [f"{name}: keys {list(got)}, reference {list(ref)}"]
    bad = []
    for k, r in ref.items():
        g = got[k]
        if k == "elapsed_s":
            continue
        if k.startswith("max_abs_diff_") and isinstance(r, float):
            if not (abs(g) < DIFF_MAX and abs(g - r) <= DIFF_ATOL):
                bad.append(f"{name}.{k}: {g!r}, reference {r!r}")
        else:
            bad += compare_values(f"{name}.{k}", g, r, RTOL)
    return bad


def verify() -> tuple[list[str], list[str]]:
    """Return (differences, notes). The verification passes when there are no differences."""
    bad, notes = [], []
    for f in ("cells.csv.gz", "perseed.csv.gz"):
        bad += compare_csv(PRE + f, OUT / (PRE + f), REF / (PRE + f), RTOL)
    for f in ("partitions.json", "fitdiag.json"):
        bad += compare_json(PRE + f, OUT / (PRE + f), REF / (PRE + f), RTOL)
    bad += check_rerun(json.loads((OUT / f"{PRE}rerun_check.json").read_text()),
                       json.loads((REF / f"{PRE}rerun_check.json").read_text()))
    for f in ("cells.csv.gz", "perseed.csv.gz", "partitions.json", "fitdiag.json"):
        same = same_text(OUT / (PRE + f), REF / (PRE + f))
        notes.append(f"{PRE + f}: {'same content as' if same else 'content differs from'} the reference")
    return bad, notes


def main() -> int:
    bad, notes = verify()
    for line in notes + bad:
        print(line)
    if bad:
        print(f"FAIL: {len(bad)} difference(s)")
        return 1
    print("PASS: cells, per-seed fits, partitions, fit diagnostics and rerun check match the references")
    return 0


if __name__ == "__main__":
    sys.exit(main())
