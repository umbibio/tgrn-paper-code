"""Helpers of checks_fig3f.py and checks_supp_clustering.py: table comparisons with the largest
differences, and the integrity of the fingerprint extract."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from common import OUT, REF
from verify_common import compare_frames

EXTRACT = REF.parents[1] / "communities" / "fingerprint_extract"


def read_tsv(name: str, **kw) -> pd.DataFrame:
    """OUT/name, read as docs/DATA.md tells the readers (comment="#"). The read must give the same
    table as a read that skips only the leading "#" lines: a "#" inside a cell, such as a hex color,
    must be in quotes."""
    with open(OUT / name) as fh:
        n = 0
        for line in fh:
            if not line.startswith("#"):
                break
            n += 1
    df = pd.read_csv(OUT / name, sep="\t", comment="#", **kw)
    raw = pd.read_csv(OUT / name, sep="\t", skiprows=n, **kw)
    if not df.equals(raw):
        raise AssertionError(f"{name}: the read with comment='#' differs from the read of all lines (an unquoted '#')")
    return df


def max_abs(got: pd.DataFrame, ref: pd.DataFrame, cols) -> float:
    m = 0.0
    for c in cols:
        if ref[c].dtype.kind == "f" and got[c].dtype.kind in "fi":
            d = np.abs(got[c].to_numpy(float) - ref[c].to_numpy(float))
            d = d[~np.isnan(d)]
            if d.size:
                m = max(m, float(d.max()))
    return m


def compare_table(tsv: str, ref: Path, rtol: float = 0.0, atol: float = 0.0, as_text: bool = False,
                  cols=None, ref_frame: pd.DataFrame | None = None) -> tuple[list[str], list[str]]:
    """OUT/tsv against the table of the original build. rtol = atol = 0: exact. as_text: compare the
    cells as text (tables of mixed values, such as key-value summaries)."""
    if not (OUT / tsv).is_file():
        return [f"{tsv}: missing"], []
    if as_text:
        got = read_tsv(tsv, dtype=str, keep_default_na=False)
        r = pd.read_csv(ref, dtype=str, keep_default_na=False) if ref_frame is None else ref_frame
    else:
        got = read_tsv(tsv)
        r = pd.read_csv(ref) if ref_frame is None else ref_frame
    cols = list(r.columns) if cols is None else cols
    bad = compare_frames(tsv, got, r, cols=cols, rtol=rtol, atol=atol)
    tol = "exact" if rtol == 0 and atol == 0 else f"rtol {rtol:g}, atol {atol:g}"
    extra = "" if as_text else f", max abs difference {max_abs(got, r, cols):.3g}"
    return bad, [f"{tsv}: {len(got):,} rows x {len(cols)} columns vs {ref.name} ({tol}{extra})"]


def extract_integrity() -> tuple[list[str], list[str]]:
    """The files of data/communities/fingerprint_extract have the size and SHA-256 of manifest.json."""
    man = json.loads((EXTRACT / "manifest.json").read_text())
    bad = []
    for name, info in man["files"].items():
        p = EXTRACT / name
        if not p.is_file():
            bad.append(f"fingerprint_extract/{name}: missing")
            continue
        b = p.read_bytes()
        if len(b) != info["bytes"] or hashlib.sha256(b).hexdigest() != info["sha256"]:
            bad.append(f"fingerprint_extract/{name}: size or SHA-256 differs from manifest.json")
    return bad, [f"fingerprint_extract: {len(man['files'])} files match manifest.json (size and SHA-256)"]
