"""Stage 17a: compare outputs/17a_tables_bundled/ with the published workbooks.

For each table, <key>.xlsx is compared with data/reference/<key>.xlsx: the same sheets in the same
order, and in every sheet (Info included) the same cells, cell by cell. Each TSV is compared cell by
cell with its sheet of the reference workbook. Numbers must agree to a relative difference of 1e-12.
Strings must be identical. The script also reports which workbooks are identical byte for byte.

Run: uv run python stages/17a_tables_bundled/verify.py [--key KEY ...]
"""
from __future__ import annotations

import argparse
import csv
import filecmp
import itertools
import math
import sys
from pathlib import Path

import openpyxl

from tgrn_paper.supp_table import Sheet, tsv_names

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "outputs" / "17a_tables_bundled"
REF = ROOT / "data" / "reference"
RTOL = 1e-12
MAX_SHOWN = 10
KEYS = ["de_windows", "pooled_de_files", "de_summary", "consensus_edges", "binding_response"]


def same_cell(a, b) -> bool:
    if isinstance(a, str) or isinstance(b, str) or a is None or b is None:
        return a == b
    return math.isclose(float(a), float(b), rel_tol=RTOL, abs_tol=0.0)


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


def sheet_rows(wb, sheet: str):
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
    with open(path, newline="") as f:
        lines = (ln for ln in f if not ln.startswith("#"))
        for row in csv.reader(lines, delimiter="\t"):
            yield [number(v) for v in row]


def verify_key(key: str) -> tuple[list[str], list[str]]:
    bad, notes = [], []
    got_path, ref_path = OUT / f"{key}.xlsx", REF / f"{key}.xlsx"
    got = openpyxl.load_workbook(got_path, read_only=True)
    ref = openpyxl.load_workbook(ref_path, read_only=True)
    try:
        if got.sheetnames != ref.sheetnames:
            bad.append(f"{key}.xlsx: sheets {got.sheetnames}, reference {ref.sheetnames}")
        for sheet in ref.sheetnames:
            if sheet in got.sheetnames:
                bad += compare_rows(f"{key}.xlsx {sheet}", sheet_rows(got, sheet), sheet_rows(ref, sheet))
        data_sheets = [Sheet(s, None, []) for s in ref.sheetnames if s != "Info"]
        for sheet, name in zip(data_sheets, tsv_names(key, data_sheets)):
            if not (OUT / name).is_file():
                bad.append(f"{name}: missing")
                continue
            bad += compare_rows(name, tsv_rows(OUT / name), sheet_rows(ref, sheet.name))
    finally:
        got.close()
        ref.close()
    same = filecmp.cmp(got_path, ref_path, shallow=False)
    notes.append(f"{key}.xlsx: {'identical bytes' if same else 'bytes differ'} to {ref_path.relative_to(ROOT)}")
    return bad, notes


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--key", action="append", choices=KEYS, help="verify only this table (repeatable)")
    keys = ap.parse_args().key or KEYS
    bad = []
    for key in keys:
        b, notes = verify_key(key)
        bad += b
        print(f"{key}: {'match' if not b else f'{len(b)} difference line(s)'}")
        for line in notes + b:
            print(f"  {line}")
    if bad:
        print(f"FAIL: {len(bad)} difference line(s)")
        return 1
    print(f"PASS: {', '.join(keys)} match the published workbooks in every sheet and cell")
    return 0


if __name__ == "__main__":
    sys.exit(main())
