"""Compare stage outputs with reference files.

Rules: strings, booleans and integers must be identical. Floats must agree to the relative
tolerance rtol (NaN equals NaN, and an infinity equals the same infinity). Each function returns a
list of differences. An empty list means that the files agree.
"""
from __future__ import annotations

import gzip
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

MAX_SHOWN = 5


def _floats_close(a: np.ndarray, b: np.ndarray, rtol: float) -> np.ndarray:
    a, b = np.asarray(a, float), np.asarray(b, float)
    same = (a == b) | (np.isnan(a) & np.isnan(b))
    with np.errstate(invalid="ignore"):
        close = np.abs(a - b) <= rtol * np.maximum(np.abs(a), np.abs(b))
    return same | (close & np.isfinite(a) & np.isfinite(b))


def compare_frames(name: str, got: pd.DataFrame, ref: pd.DataFrame, rtol: float) -> list[str]:
    """Same columns, same index, same rows in the same order, cell by cell."""
    if list(got.columns) != list(ref.columns):
        return [f"{name}: columns {list(got.columns)}, reference {list(ref.columns)}"]
    if len(got) != len(ref):
        return [f"{name}: {len(got)} rows, reference {len(ref)}"]
    bad = []
    if not got.index.equals(ref.index):
        bad.append(f"{name}: the row index differs from the reference")
    for c in got.columns:
        g, r = got[c], ref[c]
        if pd.api.types.is_float_dtype(g) or pd.api.types.is_float_dtype(r):
            ok = _floats_close(g.to_numpy(float), r.to_numpy(float), rtol)
        elif pd.api.types.is_numeric_dtype(g) and pd.api.types.is_numeric_dtype(r) \
                and not pd.api.types.is_bool_dtype(g) and not pd.api.types.is_bool_dtype(r):
            ok = g.to_numpy() == r.to_numpy()
        else:
            gn, rn = g.isna().to_numpy(), r.isna().to_numpy()
            ok = (gn & rn) | (~gn & ~rn & (g.astype(object).astype(str).to_numpy() == r.astype(object).astype(str).to_numpy()))
        if not ok.all():
            rows = np.flatnonzero(~ok)
            shown = ", ".join(f"row {i + 1}: {g.iloc[i]!r} vs {r.iloc[i]!r}" for i in rows[:MAX_SHOWN])
            bad.append(f"{name} column {c}: {len(rows)} difference(s), {shown}")
    return bad


def compare_csv(name: str, got: Path, ref: Path, rtol: float, **read_kw) -> list[str]:
    return compare_frames(name, pd.read_csv(got, **read_kw), pd.read_csv(ref, **read_kw), rtol)


def compare_values(name: str, got, ref, rtol: float) -> list[str]:
    """Nested JSON values: dicts (same keys in the same order), lists, strings, numbers."""
    if isinstance(ref, dict):
        if not isinstance(got, dict) or list(got) != list(ref):
            return [f"{name}: keys {list(got) if isinstance(got, dict) else type(got)}, reference {list(ref)}"]
        return [d for k in ref for d in compare_values(f"{name}.{k}", got[k], ref[k], rtol)]
    if isinstance(ref, list):
        if not isinstance(got, list) or len(got) != len(ref):
            return [f"{name}: list length differs from the reference"]
        return [d for i, (g, r) in enumerate(zip(got, ref)) for d in compare_values(f"{name}[{i}]", g, r, rtol)]
    if isinstance(ref, float) or isinstance(got, float):
        if not (isinstance(got, (int, float)) and not isinstance(got, bool)):
            return [f"{name}: {got!r}, reference {ref!r}"]
        same = got == ref or (math.isnan(got) and math.isnan(ref))
        return [] if same or math.isclose(got, ref, rel_tol=rtol, abs_tol=0.0) else [f"{name}: {got!r}, reference {ref!r}"]
    return [] if (got == ref and type(got) is type(ref)) else [f"{name}: {got!r}, reference {ref!r}"]


def compare_json(name: str, got: Path, ref: Path, rtol: float) -> list[str]:
    return compare_values(name, json.loads(got.read_text()), json.loads(ref.read_text()), rtol)


def compare_npz(name: str, got: Path, ref: Path, rtol: float) -> list[str]:
    g, r = np.load(got, allow_pickle=False), np.load(ref, allow_pickle=False)
    if sorted(g.files) != sorted(r.files):
        return [f"{name}: arrays {sorted(g.files)}, reference {sorted(r.files)}"]
    bad = []
    for k in r.files:
        a, b = g[k], r[k]
        if a.shape != b.shape or a.dtype.kind != b.dtype.kind:
            bad.append(f"{name}[{k}]: {a.dtype}{a.shape}, reference {b.dtype}{b.shape}")
        elif b.dtype.kind == "f":
            n = int((~_floats_close(a.ravel(), b.ravel(), rtol)).sum())
            if n:
                bad.append(f"{name}[{k}]: {n} value(s) differ")
        elif not np.array_equal(a, b):
            bad.append(f"{name}[{k}]: values differ")
    return bad


def same_text(got: Path, ref: Path) -> bool:
    """True if the files have the same content. A .gz file is compared after decompression."""
    def opener(p: Path):
        return gzip.open(p, "rb") if p.suffix == ".gz" else open(p, "rb")
    with opener(got) as a, opener(ref) as b:
        while True:
            x, y = a.read(1 << 20), b.read(1 << 20)
            if x != y:
                return False
            if not x:
                return True
