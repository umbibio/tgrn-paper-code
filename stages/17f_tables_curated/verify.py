"""Stage 17f: compare outputs/17f_tables_curated/ with the published workbooks.

For each table, <key>.xlsx is compared with data/reference/<key>.xlsx: the same sheets in the same
order, and in every sheet (Info included, when there is one) the same cells, cell by cell. Values must
be identical, with the same type (text or number), and each cell must have the same number format.
Each TSV file is compared cell by cell with its sheet of the reference workbook: a text cell must have
the same text in the TSV file (a version such as 2.10 stays text), a number cell the same number. When
data/reference/ also has a TSV file of the same name, the TSV file must be identical to it byte for
byte (the core part of the data has no reference TSV files for this stage). The script also reports
which workbooks are identical byte for byte. With --bytes, a workbook that is not identical byte for
byte is also a failure.

The script reads each workbook and each TSV file once, as a stream: a data sheet of the output, the
same sheet of the reference and the TSV file are compared in one pass.

Run: uv run python stages/17f_tables_curated/verify.py [--key KEY ...] [--bytes]
"""
from __future__ import annotations

import argparse
import csv
import filecmp
import sys
from pathlib import Path

import openpyxl

from tgrn_paper.supp_table import Sheet, tsv_names

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "outputs" / "17f_tables_curated"
REF = ROOT / "data" / "reference"
MAX_SHOWN = 10
KEYS = ["software_versions", "pf_stage_markers", "sequencing_accessions"]
END = object()


def kind(v) -> str:
    if v is None:
        return "empty"
    return "text" if isinstance(v, str) else "number"


class Text(str):
    """A cell of a TSV file, as text. It is read as a number only when the reference cell is a number."""


def same_cell(a, b) -> bool:
    """a and b are (value, number format) pairs, or values. A Text value is a cell of a TSV file."""
    if isinstance(a, Text):
        return (b is None and a == "") or (isinstance(b, str) and a == b) or \
            (b is not None and not isinstance(b, str) and number(a) == b and kind(number(a)) == "number")
    va, vb = (a[0], b[0]) if isinstance(a, tuple) else (a, b)
    return kind(va) == kind(vb) and va == vb and (not isinstance(a, tuple) or a[1] == b[1])


class Diffs:
    """The differences of one comparison: the first MAX_SHOWN lines and the total."""

    def __init__(self, name: str):
        self.name, self.shown, self.total, self.done = name, [], 0, False

    def add(self, line: str) -> None:
        self.total += 1
        if len(self.shown) < MAX_SHOWN:
            self.shown.append(f"{self.name} {line}")

    def row(self, n: int, got, ref) -> None:
        """Compare row n of the output (got) with row n of the reference."""
        if self.done or (got is END and ref is END):
            return
        if got is END or ref is END:
            self.add(f"row {n} is only in the {'reference' if got is END else 'output'}")
            self.done = True
            return
        if len(got) != len(ref):
            self.add(f"row {n}: {len(got)} cells, reference {len(ref)}")
            return
        for j, (x, y) in enumerate(zip(got, ref)):
            if not same_cell(x, y):
                self.add(f"row {n} col {j + 1}: {x!r}, reference {y!r}")

    def lines(self, n_rows: int) -> list[str]:
        if self.total > len(self.shown):
            return self.shown + [f"{self.name}: {self.total} differences in total ({n_rows} rows compared)"]
        return self.shown


def sheet_cells(wb, sheet: str):
    """(value, number format) of each cell. A number format applies only to a cell with a value."""
    for row in wb[sheet].iter_rows():
        yield [(c.value, c.number_format if c.value is not None else None) for c in row]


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
            yield [Text(v) for v in row]


def compare_sheet(key: str, sheet: str, got, ref, tsv: Path | None) -> list[str]:
    """One pass over the sheet of the output, the sheet of the reference and (for a data sheet) the TSV
    file. The output cells are compared with value and number format, the TSV cells with value."""
    d_xlsx = Diffs(f"{key}.xlsx {sheet}")
    d_tsv = Diffs(tsv.name) if tsv else None
    it_got, it_ref = sheet_cells(got, sheet), sheet_cells(ref, sheet)
    it_tsv = tsv_rows(tsv) if tsv else None
    n = 0
    while True:
        g, r = next(it_got, END), next(it_ref, END)
        t = next(it_tsv, END) if it_tsv else None
        if g is END and r is END and t in (END, None):
            break
        n += 1
        d_xlsx.row(n, g, r)
        if d_tsv:
            d_tsv.row(n, t, r if r is END else [v for v, _ in r])
        if d_xlsx.done and (d_tsv is None or d_tsv.done):
            break
    return d_xlsx.lines(n) + (d_tsv.lines(n) if d_tsv else [])


def verify_key(key: str, strict_bytes: bool) -> tuple[list[str], list[str]]:
    bad, notes = [], []
    got_path, ref_path = OUT / f"{key}.xlsx", REF / f"{key}.xlsx"
    got = openpyxl.load_workbook(got_path, read_only=True)
    ref = openpyxl.load_workbook(ref_path, read_only=True)
    try:
        if got.sheetnames != ref.sheetnames:
            bad.append(f"{key}.xlsx: sheets {got.sheetnames}, reference {ref.sheetnames}")
        data = [s for s in ref.sheetnames if s != "Info"]
        tsv = dict(zip(data, tsv_names(key, [Sheet(s, None, []) for s in data])))
        for sheet in ref.sheetnames:
            if sheet not in got.sheetnames:
                continue
            path = OUT / tsv[sheet] if sheet in tsv else None
            if path is not None and not path.is_file():
                bad.append(f"{path.name}: missing")
                path = None
            bad += compare_sheet(key, sheet, got, ref, path)
            if path is not None and (REF / path.name).is_file():
                ref_tsv = (REF / path.name).relative_to(ROOT)
                if filecmp.cmp(path, REF / path.name, shallow=False):
                    notes.append(f"{path.name}: identical bytes to {ref_tsv}")
                else:
                    bad.append(f"{path.name}: bytes differ from {ref_tsv}")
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
    print(f"PASS: {', '.join(keys)} match the published workbooks in every sheet and value")
    return 0


if __name__ == "__main__":
    sys.exit(main())
