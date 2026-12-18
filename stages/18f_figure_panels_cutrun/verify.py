"""Stage 18f: compare the panels in outputs/18f_figure_panels_cutrun/ with the panel data of the original
figure build (data/reference/figures/fig3/).

- The figure JSON of each panel, value by value (traces, shapes, text and layout). Numbers agree to a
  relative difference of 1e-12. Text, flags and the structure are identical.
- fig3a.tsv against the traces of the original figure JSON: the gray line is all_genes_median, the
  blue line is targets_median and the band is targets_q25 to targets_q75, after the clip at 16.
- fig3a_factors.tsv and fig3_cnr_counts.tsv against fig3_cnr_counts.csv of the original build: the
  factor order, the libraries, the files and the counts are identical. The flank levels agree after
  rounding to 4 decimals, as in the original table.
- The fixed numbers of the data: 21 factors, 8,178 genes, 400 bins, 42,387 peaks, 48,615 factor-gene
  pairs.
- Unless --no-images: each PDF and PNG file is there and each PNG has the size of its panel. The
  script reports which PNG files have the same bytes as the original images. A difference in the
  bytes is not a failure: the pixels depend on the version of Chrome and on the fonts.

Run: uv run python stages/18f_figure_panels_cutrun/verify.py [--no-images]
"""
from __future__ import annotations

import argparse
import filecmp
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = ROOT / "outputs" / "18f_figure_panels_cutrun"
REF = ROOT / "data" / "reference" / "figures" / "fig3"
RTOL = 1e-12
IMG_SCALE = 3.2
YMAX = 16.0                 # top of the y axis of Fig 3A; the plot clips the values there
SIZE_PX = {"fig3a": (416, 200), "fig3_cnr_counts": (208, 200)}
REF_BASE = {"fig3a": "fig3_cnr_tss_bg", "fig3_cnr_counts": "fig3_cnr_counts"}


def read_tsv(name: str) -> pd.DataFrame:
    return pd.read_csv(OUT / name, sep="\t", comment="#")


def close(a, b, rtol: float = RTOL) -> bool:
    a, b = np.asarray(a, float), np.asarray(b, float)
    return a.shape == b.shape and bool(np.all(np.abs(a - b) <= rtol * np.abs(b)))


def check_json(base: str, bad: list[str], notes: list[str]) -> dict | None:
    from tgrn_paper.figures import plotlyspec
    got, ref = OUT / f"{base}.json", REF / f"{REF_BASE[base]}.json"
    if not got.is_file():
        bad.append(f"{got.name}: missing")
        return None
    diff, st = plotlyspec.diff(plotlyspec.load(got), plotlyspec.load(ref), rtol=RTOL)
    bad += [f"{got.name}: {d}" for d in diff]
    notes.append(f"{got.name}: {st['numbers']:,} numbers, {st['not_identical']:,} not identical "
                 f"(max rel {st['max_rel']:.2g}); reference {ref.name}")
    return plotlyspec.load(ref)


def check_fig3a(bad: list[str], notes: list[str]) -> None:
    ref = check_json("fig3a", bad, notes)
    if ref is None:
        return
    counts = pd.read_csv(REF / "fig3_cnr_counts.csv")
    order = ref["layout"]["meta"]["order"]
    t = read_tsv("fig3a.tsv")
    fac = read_tsv("fig3a_factors.tsv")
    # the profiles against the traces of the original figure
    if list(fac.factor) != order or list(counts.factor) != order:
        bad.append(f"fig3a_factors.tsv: factor order {list(fac.factor)}, original {order}")
        return
    if len(t) != 400 * len(order) or list(pd.unique(t.factor)) != order:
        bad.append(f"fig3a.tsv: {len(t)} rows, expected {400 * len(order)} in the factor order of the panel")
        return
    data = ref["data"]
    if len(data) != 3 * len(order):
        bad.append(f"original figure: {len(data)} traces, expected {3 * len(order)}")
        return
    n_bad = 0
    for k, f in enumerate(order):
        p = t[t.factor == f]
        x = p.offset_kb.to_numpy()
        bg, band, line = data[3 * k], data[3 * k + 1], data[3 * k + 2]
        clip = {c: np.minimum(p[c].to_numpy(), YMAX) for c in ("targets_median", "targets_q25", "targets_q75")}
        checks = [
            ("gray line x", x, bg["x"]), ("gray line y = all_genes_median", p.all_genes_median, bg["y"]),
            ("blue line x", x, line["x"]), ("blue line y = targets_median", clip["targets_median"], line["y"]),
            ("band x", np.r_[x, x[::-1]], band["x"]),
            ("band y = targets_q75, targets_q25", np.r_[clip["targets_q75"], clip["targets_q25"][::-1]], band["y"]),
        ]
        for what, got, want in checks:
            if not close(got, want):
                bad.append(f"fig3a.tsv: {f}: {what} differs from the original figure")
                n_bad += 1
        if f not in bg.get("hovertemplate", "") or f not in line.get("hovertemplate", ""):
            bad.append(f"original figure: the traces of plot {k + 1} are not those of {f}")
    if not n_bad:
        notes.append(f"fig3a.tsv: the profiles of the {len(order)} factors equal the traces of {REF_BASE['fig3a']}.json "
                     f"(rtol {RTOL:g}, clip at {YMAX:g})")
    # the factor table against the original table and the labels of the figure
    c = counts.set_index("factor").loc[order]
    for col, rcol in (("sample", "sample"), ("matrix_file", "tss_file"), ("n_targets", "n_genes"),
                      ("n_rows_matrix", "n_tss_rows_total"), ("n_genes", "n_tss_rows_kept")):
        if list(fac[col]) != list(c[rcol]):
            bad.append(f"fig3a_factors.tsv: {col} differs from {rcol} of fig3_cnr_counts.csv")
    if [round(v, 4) for v in fac.flank_level] != list(c.tss_flank_level):
        bad.append("fig3a_factors.tsv: flank_level, rounded to 4 decimals, differs from tss_flank_level")
    max_all = [round(float(t[t.factor == f].all_genes_median.max()), 3) for f in order]
    if max_all != list(c.tss_max_enrichment):
        bad.append("fig3a.tsv: the highest all_genes_median, rounded to 3 decimals, differs from tss_max_enrichment")
    top = [float(np.nanmax(t[t.factor == f][["targets_median", "targets_q75"]].to_numpy())) for f in order]
    if not close(fac.targets_top, top) or list(fac.clipped) != [v > YMAX for v in top]:
        bad.append("fig3a_factors.tsv: targets_top or clipped does not agree with fig3a.tsv")
    ref_labels = [a["text"] for a in ref["layout"]["annotations"] if a["text"].startswith("\u2191")]
    got_labels = [s for s in fac.clip_label.fillna("") if s]
    if got_labels != ref_labels:
        bad.append(f"fig3a_factors.tsv: clip labels {got_labels}, original figure {ref_labels}")
    # fixed numbers
    fixed = [("factors", len(order), 21), ("bins per factor", int(t.groupby("factor").size().iloc[0]), 400),
             ("genes per matrix", sorted(set(fac.n_genes)), [8178]),
             ("rows per matrix", sorted(set(fac.n_rows_matrix)), [8778]),
             ("empty bins per matrix", sorted(set(fac.n_nan_bins)), [77]),
             ("bin centers (kb)", [float(t.offset_kb.iloc[0]), float(t.offset_kb.iloc[399])], [-1.995, 1.995])]
    for what, got, want in fixed:
        if got != want:
            bad.append(f"fig3a: {what}: {got!r}, expected {want!r}")
    flank = t.offset_kb.abs() >= 1.5
    m = t[flank].groupby("factor", sort=False).all_genes_median.mean()
    if not close(m.loc[order], np.ones(len(order)), 1e-12):
        bad.append("fig3a.tsv: the flank mean of all_genes_median is not 1")


def check_counts(bad: list[str], notes: list[str]) -> None:
    if check_json("fig3_cnr_counts", bad, notes) is None:
        return
    got = read_tsv("fig3_cnr_counts.tsv")
    ref = pd.read_csv(REF / "fig3_cnr_counts.csv")
    if list(got.columns) != list(ref.columns) or len(got) != len(ref):
        bad.append(f"fig3_cnr_counts.tsv: columns or rows differ from fig3_cnr_counts.csv")
        return
    n = 0
    for col in ref.columns:
        for i, (a, b) in enumerate(zip(got[col], ref[col])):
            same = a == b if isinstance(b, str) else math.isclose(float(a), float(b), rel_tol=0, abs_tol=0)
            if not same:
                bad.append(f"fig3_cnr_counts.tsv: row {i}, {col}: {a!r}, original {b!r}")
                n += 1
    if not n:
        notes.append("fig3_cnr_counts.tsv: identical to fig3_cnr_counts.csv of the original build")
    order = list(got.sort_values(["n_peaks", "n_genes", "factor"], ascending=[False, False, True]).factor)
    for what, g, want in (("peaks", int(got.n_peaks.sum()), 42387), ("factor-gene pairs", int(got.n_genes.sum()), 48615),
                          ("order: most peaks first", list(got.factor), order)):
        if g != want:
            bad.append(f"fig3_cnr_counts: {what}: {g!r}, expected {want!r}")


def png_size(path: Path):
    with open(path, "rb") as fh:
        head = fh.read(24)
    if head[:8] != b"\x89PNG\r\n\x1a\n":
        return None
    return int.from_bytes(head[16:20], "big"), int.from_bytes(head[20:24], "big")


def check_images(base: str, bad: list[str], notes: list[str]) -> None:
    pdf, png = OUT / f"{base}.pdf", OUT / f"{base}.png"
    if not pdf.is_file() or pdf.read_bytes()[:5] != b"%PDF-":
        bad.append(f"{pdf.name}: missing or not a PDF")
    if not png.is_file():
        bad.append(f"{png.name}: missing")
        return
    sz = png_size(png)
    want = tuple(round(v * IMG_SCALE) for v in SIZE_PX[base])
    if sz is None or abs(sz[0] - want[0]) > 1 or abs(sz[1] - want[1]) > 1:
        bad.append(f"{png.name}: size {sz}, expected {want}")
    ref = REF / f"{REF_BASE[base]}.png"
    same = filecmp.cmp(png, ref, shallow=False)
    notes.append(f"{png.name}: {'identical bytes' if same else 'bytes differ'} to {ref.name}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--no-images", action="store_true", help="do not check the PDF and PNG files")
    args = ap.parse_args(argv)
    bad, notes = [], []
    check_fig3a(bad, notes)
    check_counts(bad, notes)
    if not args.no_images:
        for base in SIZE_PX:
            check_images(base, bad, notes)
    for n in notes:
        print(n)
    for b in bad[:40]:
        print(f"FAIL {b}")
    if bad:
        print(f"FAIL: {len(bad)} problem(s)")
        return 1
    print("PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
