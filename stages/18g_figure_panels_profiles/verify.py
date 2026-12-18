"""Stage 18g: compare the panels in outputs/18g_figure_panels_profiles/ with the panel data of the original
figure build (data/reference/figures/fig1/).

- The figure JSON of each panel, value by value (traces, shapes, text, layout and the embedded raster
  images). Numbers agree to a relative difference of 1e-12. Text, the images and the structure are
  identical.
- fig1a.tsv and fig1a_phases.tsv against the phase-score tables of the original build
  (fig1_A_phase_scores.tsv, fig1_A_phase_summary.tsv). The rings drawn again from the alpha column of
  fig1a.tsv give the same image as the original figure, byte for byte. The peak ticks and the phase
  names of the original figure are at the hours and positions of fig1a_phases.tsv.
- fig1b.tsv against the heat map of the original figure (the values, the rows and the time axis), and
  the scaling of value_file. fig1b_phase_bar.tsv against fig1_B_phase_bar.tsv of the original build.
- fig1f_umap_cells.tsv: the points drawn again from the table give the same image as each original
  element, byte for byte. The cells are the cells of the fixed input.
- Unless --no-images: each PDF and PNG file is there and each PNG has the size of its panel. The
  script reports which PNG files have the same bytes as the original images. A difference in the
  bytes is not a failure: the pixels depend on the version of Chrome and on the fonts.

Run: uv run python stages/18g_figure_panels_profiles/verify.py [--no-images]
"""
from __future__ import annotations

import argparse
import filecmp
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
ROOT = HERE.parents[1]
OUT = ROOT / "outputs" / "18g_figure_panels_profiles"
REF = ROOT / "data" / "reference" / "figures" / "fig1"
RTOL = 1e-12
ELEMENTS = [f"fig1f_umap_{k}_{e}" for k in ("wt", "kd") for e in ("own", "stored")]
REF_BASE = {"fig1a": "fig1_A_polar", "fig1b": "fig1_B_mrna",
            **{e: e.replace("fig1f", "fig1_F") for e in ELEMENTS}}
SIZE_PX = {"fig1a": ((186, 178), 3.2), "fig1b": ((193, 362), 3.2),
           **{e: ((104, 112), 600 / 96) for e in ELEMENTS}}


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
                 f"(max rel {st['max_rel']:.2g}), text and images identical; reference {ref.name}")
    return plotlyspec.load(ref)


# ---------------------------------------------------------------- Fig 1A
def check_fig1a(bad: list[str], notes: list[str]) -> None:
    import fig1_af as F
    ref = check_json("fig1a", bad, notes)
    if ref is None:
        return
    t = read_tsv("fig1a.tsv")
    s = read_tsv("fig1a_phases.tsv")
    rs = pd.read_csv(REF / "fig1_A_phase_scores.tsv", sep="\t")
    rp = pd.read_csv(REF / "fig1_A_phase_summary.tsv", sep="\t")
    if list(t.columns) != list(rs.columns) or list(t.phase) != list(rs.phase):
        bad.append("fig1a.tsv: columns or rows differ from fig1_A_phase_scores.tsv")
        return
    for c in ("hour", "score", "alpha"):
        if not close(t[c], rs[c]):
            bad.append(f"fig1a.tsv: {c} differs from fig1_A_phase_scores.tsv")
    if list(s.phase) != list(rp.phase):
        bad.append("fig1a_phases.tsv: phases differ from fig1_A_phase_summary.tsv")
        return
    for c in rp.columns[1:]:
        same = close(s[c], rp[c]) if pd.api.types.is_numeric_dtype(rp[c]) else list(s[c]) == list(rp[c])
        if not same:
            bad.append(f"fig1a_phases.tsv: {c} differs from fig1_A_phase_summary.tsv")
    # the rings drawn again from the table equal the image of the original figure
    hours = np.sort(t.hour.unique())
    A = np.column_stack([t[t.phase == p].sort_values("hour").alpha.to_numpy() for p in F.PHASES])
    radii = F._band_radii()
    if not close(s.radius_inner_px, [r[0] for r in radii]) or not close(s.radius_outer_px, [r[1] for r in radii]):
        bad.append("fig1a_phases.tsv: ring radii differ from the panel")
    png, _ = F._rings_png(hours, A, radii)
    imgs = ref["layout"].get("images", [])
    if len(imgs) != 1 or imgs[0]["source"] != F._data_uri(png):
        bad.append("fig1a.tsv: the rings drawn from alpha differ from the image of the original figure")
    else:
        notes.append("fig1a.tsv: the rings drawn again from alpha equal the image of the original figure, byte for byte")
    if not close(t.alpha, np.clip(t.score / s.shared_max.iloc[0], 0, 1), 1e-15):
        bad.append("fig1a.tsv: alpha is not score / shared_max")
    # peak ticks (lines of width 1.1) and phase names of the original figure
    ticks = [sh for sh in ref["layout"]["shapes"] if sh["type"] == "line" and sh["line"]["width"] == 1.1]
    if len(ticks) != 5:
        bad.append(f"original figure: {len(ticks)} peak ticks, expected 5")
        return
    for i, r in enumerate(s.itertuples()):
        xa, ya = F._polar_xy(r.peak_hour, radii[i][0])
        xb, yb = F._polar_xy(r.peak_hour, radii[i][1])
        sh = ticks[i]
        rgb = sh["line"]["color"].removeprefix("rgb(").removesuffix(")").split(",")
        if not close([sh["x0"], sh["y0"], sh["x1"], sh["y1"]], [xa, ya, xb, yb]) or \
                "#%02x%02x%02x" % tuple(int(v) for v in rgb) != r.tick_color_hex:
            bad.append(f"fig1a_phases.tsv: the peak tick of {r.phase} differs from the original figure")
    ann = {a["text"]: (a["x"], a["y"]) for a in ref["layout"]["annotations"]}
    for r in s.itertuples():
        if r.phase not in ann or not close(ann[r.phase], [r.label_x, r.label_y]):
            bad.append(f"fig1a_phases.tsv: the name of {r.phase} is not at its place in the original figure")
    if s.label_max_fill.max() > F.LABEL_MAX_FILL:
        bad.append("fig1a_phases.tsv: a phase name sits on a fill above 0.2")
    fixed = [("grid points", len(hours), 361), ("RH cells", int(s.n_rh_cells.iloc[0]), 6910),
             ("first and last hour", [float(hours[0]), float(hours[-1])], [0.0, 6.0])]
    for what, got, want in fixed:
        if got != want:
            bad.append(f"fig1a: {what}: {got!r}, expected {want!r}")


# ---------------------------------------------------------------- Fig 1B
def check_fig1b(bad: list[str], notes: list[str]) -> None:
    ref = check_json("fig1b", bad, notes)
    if ref is None:
        return
    t = read_tsv("fig1b.tsv")
    rows = pd.read_csv(HERE / "decisions" / "fig1_rows.tsv", sep="\t")
    order = list(pd.unique(t.factor))
    if order != list(rows.factor) or len(t) != 21 * 257:
        bad.append("fig1b.tsv: factors or rows differ from decisions/fig1_rows.tsv (21 factors x 257 times)")
        return
    hm = ref["data"][0]
    z = np.array(hm["z"], float)
    got = t.expression_scaled.to_numpy().reshape(21, 257)
    if not close(got, z):
        bad.append("fig1b.tsv: expression_scaled differs from the heat map of the original figure")
    else:
        notes.append("fig1b.tsv: expression_scaled equals the heat map of the original figure (21 x 257 values)")
    times = t.time_h.to_numpy().reshape(21, 257)
    x0_px, x1_px = 40, 193 - 2
    dx = (x1_px - x0_px) * (times[0, 1] - times[0, 0]) / 6.0
    if not (times == times[0]).all() or not close([dx, x0_px + dx / 2], [hm["dx"], hm["x0"]]):
        bad.append("fig1b.tsv: time_h does not give the time axis of the original figure")
    v = t.value_file.to_numpy().reshape(21, 257)
    scaled = (v - v.min(axis=1, keepdims=True)) / (v.max(axis=1, keepdims=True) - v.min(axis=1, keepdims=True))
    if not close(scaled, got):
        bad.append("fig1b.tsv: expression_scaled is not value_file scaled per gene from 0 to 1")
    labels = [a["text"] for a in ref["layout"]["annotations"] if a["text"].startswith("<b>")]
    if labels != [f"<b>{x}</b>" for x in t.drop_duplicates("factor").label]:
        bad.append(f"fig1b.tsv: labels differ from the factor names of the original figure: {labels}")
    bar = read_tsv("fig1b_phase_bar.tsv")
    rb = pd.read_csv(REF / "fig1_B_phase_bar.tsv", sep="\t")
    if list(bar.phase) != list(rb.phase) or not close(bar.start_hour, rb.start_hour) or \
            not close(bar.end_hour, rb.end_hour) or list(bar.color_hex) != list(rb.color_hex):
        bad.append("fig1b_phase_bar.tsv: differs from fig1_B_phase_bar.tsv")
    peak = pd.Series(times[0][got.argmax(axis=1)], index=order)
    notes.append("fig1b: peak time of the rows " + ", ".join(f"{f} {h:.2f}" for f, h in peak.items()))


# ---------------------------------------------------------------- Fig 1F
def check_fig1f(bad: list[str], notes: list[str]) -> None:
    import fig1_af as F
    refs = {e: check_json(e, bad, notes) for e in ELEMENTS}
    cells = read_tsv("fig1f_umap_cells.tsv")
    info = read_tsv("fig1f_umap_elements.tsv").set_index("element")
    for e in ELEMENTS:
        if refs[e] is None:
            continue
        c = cells[cells.element == e]
        key = e.split("_")[2]
        u = F.own_embeddings(key)
        if sorted(c.cell) != sorted(u.index) or list(c.draw_order) != list(range(1, len(u) + 1)):
            bad.append(f"fig1f_umap_cells.tsv: the cells of {e} differ from the fixed input")
            continue
        if not (u.loc[c.cell, "cc_phase"].to_numpy() == c.cc_phase.to_numpy()).all():
            bad.append(f"fig1f_umap_cells.tsv: cc_phase of {e} differs from the fixed input")
        r = info.loc[e]
        png = F._points_png(c.x_px.to_numpy(), c.y_px.to_numpy(), [F.PHASE_COL[p] for p in c.cc_phase],
                            float(r.marker_px), float(r.opacity))
        imgs = refs[e]["layout"].get("images", [])
        if len(imgs) != 1 or imgs[0]["source"] != F._data_uri(png):
            bad.append(f"fig1f_umap_cells.tsv: the points of {e} drawn again differ from the image of the original element")
        else:
            notes.append(f"fig1f_umap_cells.tsv: the {len(c):,} points of {e} drawn again equal the image of the "
                         "original element, byte for byte")
        box = min(F.F_W, F.F_H - F.F_TOP) - 2 * F.F_PAD
        x_px = F.F_W / 2 + c.x.to_numpy() * r.px_per_unit
        y_px = F.F_TOP + (F.F_H - F.F_TOP) / 2 - c.y.to_numpy() * r.px_per_unit
        if not close(r.px_per_unit, box / (2 * r.frame_half)) or not close(x_px, c.x_px, 1e-9) \
                or not close(y_px, c.y_px, 1e-9):
            bad.append(f"fig1f_umap_cells.tsv: x_px, y_px of {e} do not follow from x, y and the scale")
    for kind in ("own", "stored"):
        h = info[info.embedding == kind].frame_half
        if h.nunique() != 1:
            bad.append(f"fig1f_umap_elements.tsv: the two samples of {kind} have different scales")
    for key, n in (("wt", 6985), ("kd", 3049)):
        got = sorted(set(info[info.index.str.contains(f"_{key}_")].n_cells))
        if got != [n]:
            bad.append(f"fig1f: cells of {key}: {got}, expected {n}")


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
    (w, h), scale = SIZE_PX[base]
    want = (round(w * scale), round(h * scale))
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
    check_fig1a(bad, notes)
    check_fig1b(bad, notes)
    check_fig1f(bad, notes)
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
