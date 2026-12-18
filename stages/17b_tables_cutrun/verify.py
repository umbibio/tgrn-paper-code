"""Stage 17b: compare outputs/17b_tables_cutrun/ with the published workbooks and TSV files.

For each table, <key>.xlsx is compared with data/reference/<key>.xlsx: the same sheets in the same
order, and in every sheet (Info included) the same cells, cell by cell. Values must be identical,
with the same type (text or number), and each cell must have the same number format. <key>.tsv is
compared cell by cell with the Data sheet of the reference workbook, and byte for byte with
data/reference/<key>.tsv. The script also reports which workbooks are identical byte for byte. With
--bytes, a workbook that is not identical byte for byte is also a failure.

Run: uv run python stages/17b_tables_cutrun/verify.py [--key KEY ...] [--bytes]
"""
from __future__ import annotations

import argparse
import csv
import filecmp
import itertools
import sys
from pathlib import Path

import openpyxl

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "outputs" / "17b_tables_cutrun"
REF = ROOT / "data" / "reference"
MAX_SHOWN = 10
KEYS = ["cutrun_samples", "cutrun_not_selected", "cutrun_selection_check"]


def kind(v) -> str:
    if v is None:
        return "empty"
    return "text" if isinstance(v, str) else "number"


def same_cell(a, b) -> bool:
    """a and b are (value, number format) pairs, or values."""
    va, vb = (a[0], b[0]) if isinstance(a, tuple) else (a, b)
    return kind(va) == kind(vb) and va == vb and (not isinstance(a, tuple) or a[1] == b[1])


def compare_rows(name: str, got, ref) -> list[str]:
    """Rows are iterables of cells. Streams both sides and lists the differences."""
    bad, n_bad, n = [], 0, 0
    for i, (g, r) in enumerate(itertools.zip_longest(got, ref)):
        n = i + 1
        if g is None or r is None:
            bad.append(f"{name}: row {n} is only in the {'reference' if g is None else 'output'}")
            n_bad += 1
            break
        g, r = list(g), list(r)
        if len(g) != len(r):
            diffs = [f"{len(g)} cells, reference {len(r)}"]
        else:
            diffs = [f"col {j + 1}: {x!r}, reference {y!r}" for j, (x, y) in enumerate(zip(g, r))
                     if not same_cell(x, y)]
        n_bad += len(diffs)
        bad += [f"{name} row {n} {d}" for d in diffs][:max(0, MAX_SHOWN - len(bad))]
    if n_bad > len(bad):
        bad.append(f"{name}: {n_bad} differences in total ({n} rows compared)")
    return bad


def sheet_cells(wb, sheet: str):
    """(value, number format) of each cell. A number format applies only to a cell with a value."""
    for row in wb[sheet].iter_rows():
        yield [(c.value, c.number_format if c.value is not None else None) for c in row]


def sheet_values(wb, sheet: str):
    return wb[sheet].iter_rows(values_only=True)


def number(s: str):
    if s == "":
        return None
    try:
        return int(s)
    except ValueError:
        try:
            return float(s)
        except ValueError:
            return s


def tsv_rows(path: Path):
    with open(path, newline="", encoding="utf-8") as f:
        lines = (ln for ln in f if not ln.startswith("#"))
        for row in csv.reader(lines, delimiter="\t"):
            yield [number(v) for v in row]


def verify_key(key: str, strict_bytes: bool) -> tuple[list[str], list[str]]:
    bad, notes = [], []
    got_path, ref_path = OUT / f"{key}.xlsx", REF / f"{key}.xlsx"
    got = openpyxl.load_workbook(got_path, read_only=True)
    ref = openpyxl.load_workbook(ref_path, read_only=True)
    try:
        if got.sheetnames != ref.sheetnames:
            bad.append(f"{key}.xlsx: sheets {got.sheetnames}, reference {ref.sheetnames}")
        for sheet in ref.sheetnames:
            if sheet in got.sheetnames:
                bad += compare_rows(f"{key}.xlsx {sheet}", sheet_cells(got, sheet), sheet_cells(ref, sheet))
        tsv = OUT / f"{key}.tsv"
        if not tsv.is_file():
            bad.append(f"{tsv.name}: missing")
        else:
            bad += compare_rows(tsv.name, tsv_rows(tsv), sheet_values(ref, "Data"))
            if not filecmp.cmp(tsv, REF / tsv.name, shallow=False):
                bad.append(f"{tsv.name}: bytes differ from {(REF / tsv.name).relative_to(ROOT)}")
            else:
                notes.append(f"{tsv.name}: identical bytes to {(REF / tsv.name).relative_to(ROOT)}")
    finally:
        got.close()
        ref.close()
    same = filecmp.cmp(got_path, ref_path, shallow=False)
    line = f"{key}.xlsx: {'identical bytes' if same else 'bytes differ'} to {ref_path.relative_to(ROOT)}"
    (bad if strict_bytes and not same else notes).append(line)
    return bad, notes


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--key", action="append", choices=KEYS, help="verify only this table (repeatable)")
    ap.add_argument("--bytes", action="store_true", help="also fail when a workbook is not identical byte for byte")
    args = ap.parse_args()
    keys = args.key or KEYS
    bad = []
    for key in keys:
        b, notes = verify_key(key, args.bytes)
        bad += b
        print(f"{key}: {'match' if not b else f'{len(b)} difference line(s)'}")
        for line in notes + b:
            print(f"  {line}")
    if bad:
        print(f"FAIL: {len(bad)} difference line(s)")
        return 1
    print(f"PASS: {', '.join(keys)} match the published workbooks in every sheet and value, "
          "and the TSV files byte for byte")
    return 0


if __name__ == "__main__":
    sys.exit(main())
