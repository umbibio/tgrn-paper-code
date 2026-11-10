"""Stage 11: compare outputs/11_pareto_front/ with the published references.

  front_rea.txt            same run IDs in the same order as data/fronts/front_rea.txt
  rea_pareto_front.xlsx    cell by cell against data/reference/rea_pareto_front.xlsx
  rea_pareto_front.tsv     cell by cell against the Data sheet of the reference workbook
  fig3c_pareto_points.csv  cell by cell against data/reference/fig3_scores.csv

Numbers must agree to a relative difference of 1e-12. Strings must be identical. The Info
sheet is compared separately. The script also reports which files are identical byte for byte.

Run: uv run python stages/11_pareto_front/verify.py
"""
from __future__ import annotations

import csv
import filecmp
import math
import sys
from pathlib import Path

import openpyxl

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "outputs" / "11_pareto_front"
REF_FRONT = ROOT / "data/fronts/front_rea.txt"
REF_XLSX = ROOT / "data/reference/rea_pareto_front.xlsx"
REF_FIG3C = ROOT / "data/reference/fig3_scores.csv"
RTOL = 1e-12
N_FRONT = 61


def same_cell(a, b) -> bool:
    if isinstance(a, str) or isinstance(b, str) or a is None or b is None:
        return a == b
    return math.isclose(float(a), float(b), rel_tol=RTOL, abs_tol=0.0)


def compare_rows(name: str, got: list, ref: list) -> list[str]:
    """Rows are lists of cells. The first row is the header."""
    bad = []
    if len(got) != len(ref):
        bad.append(f"{name}: {len(got)} rows, reference {len(ref)}")
    for i, (g, r) in enumerate(zip(got, ref)):
        if len(g) != len(r):
            bad.append(f"{name} row {i + 1}: {len(g)} cells, reference {len(r)}")
            continue
        bad += [f"{name} row {i + 1} col {j + 1}: {x!r}, reference {y!r}"
                for j, (x, y) in enumerate(zip(g, r)) if not same_cell(x, y)]
    return bad


def sheet_rows(path: Path, sheet: str) -> list[list]:
    wb = openpyxl.load_workbook(path, read_only=True)
    try:
        return [list(r) for r in wb[sheet].iter_rows(values_only=True)]
    finally:
        wb.close()


def number(s: str):
    """A CSV or TSV field as a number where it is one."""
    try:
        return int(s)
    except ValueError:
        try:
            return float(s)
        except ValueError:
            return s


def read_table(path: Path, delimiter: str) -> list[list]:
    with open(path, newline="") as f:
        lines = (ln for ln in f if not ln.startswith("#"))
        return [[number(v) for v in row] for row in csv.reader(lines, delimiter=delimiter)]


def verify() -> tuple[list[str], list[str]]:
    """Return (differences, notes). The verification passes when there are no differences."""
    bad, notes = [], []

    got = (OUT / "front_rea.txt").read_text().split()
    ref = REF_FRONT.read_text().split()
    if got != ref or len(ref) != N_FRONT:
        bad.append(f"front_rea.txt: {len(got)} run IDs, reference {len(ref)}; "
                   f"only here {len(set(got) - set(ref))}, only in the reference {len(set(ref) - set(got))}")

    wb = openpyxl.load_workbook(OUT / "rea_pareto_front.xlsx", read_only=True)
    sheets = wb.sheetnames
    wb.close()
    if sheets != ["Info", "Data"]:
        bad.append(f"rea_pareto_front.xlsx: sheets {sheets}, reference ['Info', 'Data']")
    ref_data = sheet_rows(REF_XLSX, "Data")
    bad += compare_rows("rea_pareto_front.xlsx Data", sheet_rows(OUT / "rea_pareto_front.xlsx", "Data"), ref_data)
    bad += compare_rows("rea_pareto_front.tsv", read_table(OUT / "rea_pareto_front.tsv", "\t"), ref_data)
    info = compare_rows("rea_pareto_front.xlsx Info", sheet_rows(OUT / "rea_pareto_front.xlsx", "Info"),
                        sheet_rows(REF_XLSX, "Info"))
    notes.append("Info sheet: identical text" if not info else f"Info sheet: {len(info)} differences")
    notes += info

    bad += compare_rows("fig3c_pareto_points.csv", read_table(OUT / "fig3c_pareto_points.csv", ","),
                        read_table(REF_FIG3C, ","))

    for out, ref in (("front_rea.txt", REF_FRONT), ("rea_pareto_front.xlsx", REF_XLSX),
                     ("fig3c_pareto_points.csv", REF_FIG3C)):
        same = filecmp.cmp(OUT / out, ref, shallow=False)
        notes.append(f"{out}: {'identical bytes' if same else 'bytes differ'} to {ref.relative_to(ROOT)}")
    return bad, notes


def main() -> int:
    bad, notes = verify()
    for line in notes + bad:
        print(line)
    if bad:
        print(f"FAIL: {len(bad)} difference(s)")
        return 1
    print("PASS: front list, rea_pareto_front (xlsx and tsv) and Fig 3C data match the references")
    return 0


if __name__ == "__main__":
    sys.exit(main())
