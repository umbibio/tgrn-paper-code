"""Helpers of verify.py and of the check modules (checks_*.py)."""
from __future__ import annotations

import filecmp
import math
from pathlib import Path

import numpy as np
import pandas as pd

from common import IMG_SCALE, OUT, REF
from tgrn_paper.figures import plotlyspec
from tgrn_paper.figures.mplpanel import png_size

RTOL = 1e-12


def read_tsv(name: str) -> pd.DataFrame:
    """A TSV file of this stage, read as docs/DATA.md tells the readers (comment="#"). The read must
    give the same table as a read that skips only the leading "#" header lines: a "#" inside a cell,
    such as a hex color, must be in quotes."""
    with open(OUT / name) as fh:
        n = 0
        for line in fh:
            if not line.startswith("#"):
                break
            n += 1
    df = pd.read_csv(OUT / name, sep="\t", comment="#")
    raw = pd.read_csv(OUT / name, sep="\t", skiprows=n)
    if not df.equals(raw):
        raise AssertionError(f"{name}: the read with comment='#' differs from the read of all lines (an unquoted '#')")
    return df


def check_spec(base: str, ref: Path, rtol: float = RTOL, atol: float = 0.0, ignore: tuple[str, ...] = ()
               ) -> tuple[list[str], list[str]]:
    """Compare OUT/<base>.json with the figure JSON of the original build. Returns (failures, notes)."""
    got = OUT / f"{base}.json"
    if not got.is_file():
        return [f"{got.name}: missing"], []
    bad, st = plotlyspec.diff(plotlyspec.load(got), plotlyspec.load(ref), rtol=rtol, atol=atol, ignore=ignore)
    note = (f"{base}.json: {st['numbers']:,} numbers, {st['not_identical']:,} not identical "
            f"(max abs {st['max_abs']:.2g}, max rel {st['max_rel']:.2g}); reference {ref.relative_to(REF.parent.parent)}")
    if ignore:
        note += f"; not compared: {', '.join(ignore)}"
    return [f"{base}.json: {b}" for b in bad], [note]


def same(a, b, rtol=RTOL, atol=0.0) -> bool:
    if isinstance(a, str) or isinstance(b, str):
        return str(a) == str(b)
    if pd.isna(a) or pd.isna(b):
        return bool(pd.isna(a) and pd.isna(b))
    if isinstance(a, (bool, np.bool_)) or isinstance(b, (bool, np.bool_)):
        return bool(a) == bool(b)
    return math.isclose(float(a), float(b), rel_tol=rtol, abs_tol=atol)


def compare_frames(name: str, got: pd.DataFrame, ref: pd.DataFrame, cols: list[str] | None = None,
                   rtol=RTOL, atol=0.0, limit: int = 10) -> list[str]:
    """Cell by cell, row by row. cols: the columns (default: all columns of ref, which got must have)."""
    cols = list(ref.columns) if cols is None else cols
    miss = [c for c in cols if c not in got.columns]
    if miss:
        return [f"{name}: columns missing {miss}"]
    if len(got) != len(ref):
        return [f"{name}: {len(got)} rows, reference {len(ref)}"]
    bad = []
    for c in cols:
        for i, (a, b) in enumerate(zip(got[c].tolist(), ref[c].tolist())):
            if not same(a, b, rtol, atol):
                bad.append(f"{name}: row {i}, {c}: {a!r}, reference {b!r}")
                if len(bad) >= limit:
                    return bad
    return bad


def check_images(base: str, size_px: tuple[float, float] | None, ref_png: Path | None = None,
                 scale: float = IMG_SCALE) -> tuple[list[str], list[str]]:
    """The PDF and PNG of a panel exist; the PNG has the panel size (layout px x scale) when size_px
    is given; byte identity with ref_png is reported (not a failure)."""
    bad, notes = [], []
    pdf, png = OUT / f"{base}.pdf", OUT / f"{base}.png"
    if not pdf.is_file() or pdf.read_bytes()[:5] != b"%PDF-":
        bad.append(f"{pdf.name}: missing or not a PDF")
    if not png.is_file():
        bad.append(f"{png.name}: missing")
        return bad, notes
    sz = png_size(png)
    if sz is None:
        bad.append(f"{png.name}: not a PNG")
    elif size_px is not None:
        want = (round(size_px[0] * scale), round(size_px[1] * scale))
        if abs(sz[0] - want[0]) > 1 or abs(sz[1] - want[1]) > 1:
            bad.append(f"{png.name}: {sz[0]} x {sz[1]} px, expected {want[0]} x {want[1]}")
    if ref_png is not None and ref_png.is_file():
        same_bytes = filecmp.cmp(png, ref_png, shallow=False)
        notes.append(f"{png.name}: {'identical bytes' if same_bytes else 'bytes differ'} to {ref_png.name}")
    return bad, notes
