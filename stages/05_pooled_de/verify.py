"""Stage 05: compare the pooled DE tables in outputs/05_pooled_de/ with the delivered tables.

For each factor and each table (time, bulk), the table is compared with
data/de/pooled20/<same name>. The "#" preamble is not compared, except that the script reports
the preamble lines that differ. Each table gets one of three results:

  identical         the CSV text after the preamble is the same
  within tolerance  same columns, same rows in the same order, strings and integers identical,
                    floats within a relative difference of 1e-9 (the largest one is reported)
  different         anything else. The script gives the cause

A frequent cause is rounding at a value near zero. Qbar is a mean of 20 values, and when the mean
is near zero, a difference in the last bit of one value gives a large relative difference. The
script calls a float "near-zero rounding" when |a - b| <= 1e-9 * max(|a|, |b|, s), with s the
median absolute value of the column in the reference.

The script also applies the DEG rule of the paper to each table and compares the DEG sets:
p_adj < 0.05, |Qbar| > 1 and max(pct_expr_cnd, pct_expr_ref) > 0.05 (NaN counts as 0).

Writes outputs/05_pooled_de/verify_summary.tsv. Passes when all DEG sets are identical and each
table is identical, within tolerance, or different only by near-zero rounding.

Run: uv run python stages/05_pooled_de/verify.py [--factor NAME ...] [--quick]
The default is the factors that have outputs.
"""
from __future__ import annotations

import argparse
import gzip
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from tgrn_paper.compare import _floats_close, compare_frames

STAGE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("stage05_run", STAGE / "run.py")
run = importlib.util.module_from_spec(spec)
spec.loader.exec_module(run)

ROOT = run.ROOT
OUT = run.OUT
REF = ROOT / "data" / "de" / "pooled20"
RTOL = 1e-9
KEYS = ["contrast", "gene_ids"]
FDR_MAX, LFC_MIN, PCT_MIN = 0.05, 1.0, 0.05


def split(path: Path) -> tuple[list[str], str]:
    """The preamble lines and the CSV text of a table."""
    with gzip.open(path, "rt", newline="") as f:
        text = f.read()
    lines, pos = [], 0
    while text.startswith("#", pos):
        end = text.index("\n", pos) + 1
        lines.append(text[pos:end].rstrip("\n"))
        pos = end
    return lines, text[pos:]


def deg_mask(d: pd.DataFrame) -> pd.Series:
    pct = np.maximum(d["pct_expr_cnd"].fillna(0.0), d["pct_expr_ref"].fillna(0.0))
    return (d["p_adj"] < FDR_MAX) & (d["Qbar"].abs() > LFC_MIN) & (pct > PCT_MIN)


def max_rel_diff(got: pd.DataFrame, ref: pd.DataFrame) -> tuple[float, str, float]:
    """The largest relative difference of the float columns and its column, and the largest
    difference scaled by max(|a|, |b|, median absolute value of the column)."""
    worst, col, scaled = 0.0, "", 0.0
    for c in ref.columns:
        if not (pd.api.types.is_float_dtype(got[c]) and pd.api.types.is_float_dtype(ref[c])):
            continue
        a, b = got[c].to_numpy(float), ref[c].to_numpy(float)
        ok = np.isfinite(a) & np.isfinite(b) & (a != b)
        if ok.any():
            d, m = np.abs(a[ok] - b[ok]), np.maximum(np.abs(a[ok]), np.abs(b[ok]))
            fin = np.isfinite(b) & (b != 0)
            s = float(np.median(np.abs(b[fin]))) if fin.any() else 0.0
            scaled = max(scaled, float((d / np.maximum(m, s)).max()))
            if (d / m).max() > worst:
                worst, col = float((d / m).max()), c
    return worst, col, scaled


def float_cause(got: pd.DataFrame, ref: pd.DataFrame) -> tuple[bool, str]:
    """Explain the float cells beyond the tolerance. True if all of them are near-zero rounding."""
    parts, all_near_zero = [], True
    for c in ref.columns:
        if not (pd.api.types.is_float_dtype(got[c]) and pd.api.types.is_float_dtype(ref[c])):
            continue
        a, b = got[c].to_numpy(float), ref[c].to_numpy(float)
        bad = ~_floats_close(a, b, RTOL)
        if not bad.any():
            continue
        fin = np.isfinite(b) & (b != 0)
        s = float(np.median(np.abs(b[fin]))) if fin.any() else 0.0
        d = np.abs(a[bad] - b[bad])
        near = d <= RTOL * np.maximum.reduce([np.abs(a[bad]), np.abs(b[bad]), np.full(d.shape, s)])
        near &= np.isfinite(d)
        all_near_zero &= bool(near.all())
        i = int(np.nanargmax(d)) if np.isfinite(d).any() else 0
        parts.append(f"{c}: {int(bad.sum())} value(s), largest |diff| {d[i]:.2g} at {b[bad][i]:.3g} "
                     f"(column median |value| {s:.2g})")
    return all_near_zero, " | ".join(parts)


def cause(got: pd.DataFrame, ref: pd.DataFrame, bad: list[str]) -> tuple[str, str]:
    """The kind and a short text of the cause of a difference."""
    if list(got.columns) != list(ref.columns):
        return "columns", f"columns differ: {sorted(set(got.columns) ^ set(ref.columns))}"
    g, r = set(map(tuple, got[KEYS].to_numpy())), set(map(tuple, ref[KEYS].to_numpy()))
    if g != r:
        return "rows", f"gene sets differ: {len(g - r)} rows only in the rerun, {len(r - g)} only in the reference"
    if len(got) != len(ref) or not (got[KEYS].to_numpy() == ref[KEYS].to_numpy()).all():
        return "rows", "row order differs"
    other = [b for b in bad if not any(f" column {c}:" in b for c in ref.columns
                                       if pd.api.types.is_float_dtype(ref[c]))]
    near_zero, text = float_cause(got, ref)
    if other:
        return "values", " | ".join(other)
    return ("near-zero rounding" if near_zero else "values"), text


def check_table(sample: str, kind: str) -> dict:
    name = run.table_name(sample, kind)
    got_pre, got_text = split(OUT / name)
    ref_pre, ref_text = split(REF / name)
    pre = [f"{i + 1}" for i, (a, b) in enumerate(zip(got_pre, ref_pre)) if a != b]
    if len(got_pre) != len(ref_pre):
        pre.append("count")
    got = pd.read_csv(OUT / name, comment="#")
    ref = pd.read_csv(REF / name, comment="#")
    row = {"factor": sample.split("_RH")[0], "kind": kind, "rows": len(got), "rows_ref": len(ref),
           "preamble_lines_differ": ",".join(pre) or "none"}
    if got_text == ref_text:
        row.update(result="identical", max_rel_diff=0.0, max_rel_column="", max_scaled_diff=0.0,
                   cause_kind="", cause="")
    else:
        bad = compare_frames(name, got, ref, RTOL)
        same_shape = list(got.columns) == list(ref.columns) and len(got) == len(ref)
        worst, col, scaled = max_rel_diff(got, ref) if same_shape else (float("nan"), "", float("nan"))
        kind, text = cause(got, ref, bad) if bad else ("", "")
        row.update(result="different" if bad else "within tolerance", max_rel_diff=worst,
                   max_rel_column=col, max_scaled_diff=scaled, cause_kind=kind, cause=text)
    dg = set(map(tuple, got.loc[deg_mask(got), KEYS].to_numpy()))
    dr = set(map(tuple, ref.loc[deg_mask(ref), KEYS].to_numpy()))
    row.update(deg=len(dg), deg_ref=len(dr), deg_only_rerun=len(dg - dr), deg_only_ref=len(dr - dg))
    return row


def verify(samples: list[str]) -> pd.DataFrame:
    return pd.DataFrame([check_table(s, k) for s in samples for k in run.KINDS])


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--factor", action="append", help="sample name or factor, repeatable")
    ap.add_argument("--quick", action="store_true", help=f"verify only {run.QUICK_FACTOR}")
    args = ap.parse_args()
    if args.factor or args.quick:
        samples = run.select(args.factor, args.quick)
    else:
        samples = [s for s in run.SAMPLES if all((OUT / run.table_name(s, k)).is_file() for k in run.KINDS)]
    if not samples:
        print("FAIL: no outputs. Run stages/05_pooled_de/run.py first")
        return 1
    rep = verify(samples)
    rep.to_csv(OUT / "verify_summary.tsv", sep="\t", index=False)
    with pd.option_context("display.width", 200, "display.max_columns", 20, "display.max_colwidth", 60):
        print(rep.drop(columns=["cause", "cause_kind"]).to_string(index=False))
    for r in rep[rep.result == "different"].itertuples():
        print(f"different: {r.factor} {r.kind} ({r.cause_kind}): {r.cause}")
    counts = rep.result.value_counts().to_dict()
    deg_ok = int(((rep.deg_only_rerun == 0) & (rep.deg_only_ref == 0)).sum())
    print(f"{len(rep)} tables: " + ", ".join(f"{counts.get(k, 0)} {k}" for k in
                                             ("identical", "within tolerance", "different")))
    print(f"largest relative difference {rep.max_rel_diff.max():.3g}, "
          f"largest difference scaled by the column median {rep.max_scaled_diff.max():.3g}")
    print(f"DEG sets identical in {deg_ok} of {len(rep)} tables "
          f"({int(rep.deg.sum())} DEGs, reference {int(rep.deg_ref.sum())})")
    real = rep[(rep.result == "different") & (rep.cause_kind != "near-zero rounding")]
    if len(real) or deg_ok != len(rep):
        print("FAIL")
        return 1
    print(f"PASS: {len(samples)} factor(s). All tables are within 1e-9 or differ only by near-zero "
          f"rounding, and all DEG sets are identical")
    return 0


if __name__ == "__main__":
    sys.exit(main())
