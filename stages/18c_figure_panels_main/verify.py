"""Stage 18c: compare the panel data in outputs/18c_figure_panels_main/ with the published panel data.

Panel data (the main check):
  fig1g.tsv            the bulk rows of data/reference/figures/fig1_counts.csv. Counts identical,
                       percentages to a relative difference of 1e-12. Row order of decisions/fig1_rows.tsv.
  fig1h.tsv            the counts of fig1g.tsv, the points shown, and the point and label positions
                       of the published figure (data/reference/figures/fig1_H_bulk.json) to 1e-9 px.
  fig2a.tsv            data/reference/figures/fig2_polar_deviation_stats.csv. Counts identical,
                       other numbers to a relative difference of 1e-12. Same factor order.
  fig2a_cells.tsv      the stored per-cell arrays (data/scrna/phase_scores/panelC_nodupsPureCCA_v3.npz):
  fig2a_rh_band.tsv    and the RH band, to |a - b| <= 1e-12 + 1e-12 |b|.
  fig2a_rings.tsv      DE counts identical to data/reference/figures/panelC_de_nodupsPureCCA_p0.05_l1_e0.05.npz.
                       The accumulation ring to 1e-12 (1/h), from the published Fig 2B curves.
  fig2b.tsv            data/reference/figures/fig2_cc_accumulation_panel_curves.csv. Text, grid and
                       masks identical. diff and band to an absolute difference of 1e-12 (1/h).
  fig2b_rows.tsv       data/reference/figures/fig2_cc_accumulation_panel_peaks.csv, all values
                       identical. Row order as in the published figure (meta.row_order).
  fig2b_phase_bar.tsv  the phase bar of the published figure (meta.phase_bounds), identical.
  fig3c.tsv            data/reference/fig3_scores.csv to a relative difference of 1e-12, 61 front
                       members of 630, and the representative setting at 0.708, 0.816, 0.267.
  fig3d.tsv            data/reference/figures/fig3_links_per_window.csv, identical. Totals as in the
                       stored consensus summary (data/reference/seminar/grn_s6_summary.json).
Images (secondary): each PDF and PNG exists and has the right type, and each PNG has the pixel size
of the panel at scale 3.2. The script also reports which PNG files have the same bytes as the
published panel images. A difference there is not a failure. With --no-images the images are not
checked (use it after run.py --no-images).

Run: uv run python stages/18c_figure_panels_main/verify.py [--no-images]
"""
from __future__ import annotations

import argparse
import filecmp
import json
import math
import struct
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = ROOT / "outputs" / "18c_figure_panels_main"
REF = ROOT / "data" / "reference" / "figures"
RTOL = 1e-12
PX_TOL = 1e-9          # px, positions of points and labels in Fig 1H
DENS_ATOL = 1e-12      # 1/h, diff and band of Fig 2B
SCALE = 3.2
# panel size in layout px (w, h) and the published image of each panel
PANELS = {
    "fig1g": ((150, 362), "fig1_G_bulk.png"),
    "fig1h": ((198, 178), "fig1_H_bulk.png"),
    "fig2a": ((624, 745), "fig2_polar_deviation.png"),
    "fig2b": ((374, 248), "fig2_cc_accumulation_panel.png"),
    "fig3c": ((417, 160), "fig3_pareto_row.png"),
    "fig3d": ((417, 92), "fig3_links_per_window.png"),
}


def read(name: str) -> pd.DataFrame:
    return pd.read_csv(OUT / name, sep="\t", comment="#")


def same(a, b, rtol=RTOL, atol=0.0) -> bool:
    if isinstance(a, str) or isinstance(b, str):
        return a == b
    if pd.isna(a) or pd.isna(b):
        return bool(pd.isna(a) and pd.isna(b))
    if isinstance(a, (bool, np.bool_)) or isinstance(b, (bool, np.bool_)):
        return bool(a) == bool(b)
    return math.isclose(float(a), float(b), rel_tol=rtol, abs_tol=atol)


def compare(name: str, got: pd.DataFrame, ref: pd.DataFrame, cols: list[str], rtol=RTOL, atol=0.0,
            limit: int = 10) -> list[str]:
    """Cell by cell, row by row, on the given columns."""
    if len(got) != len(ref):
        return [f"{name}: {len(got)} rows, reference {len(ref)}"]
    bad = []
    for c in cols:
        if c not in got.columns or c not in ref.columns:
            bad.append(f"{name}: column {c} missing")
            continue
        for i, (a, b) in enumerate(zip(got[c], ref[c])):
            if not same(a, b, rtol, atol):
                bad.append(f"{name} row {i + 1} {c}: {a!r}, reference {b!r}")
                if len(bad) >= limit:
                    return bad + [f"{name}: more differences not shown"]
    return bad


# ---------------------------------------------------------------- Fig 1
def check_fig1() -> list[str]:
    bad = []
    g = read("fig1g.tsv")
    rows = pd.read_csv(HERE / "decisions" / "fig1_rows.tsv", sep="\t")
    if list(g.factor) != list(rows.factor):
        bad.append("fig1g.tsv: row order differs from decisions/fig1_rows.tsv")
    ref = pd.read_csv(REF / "fig1_counts.csv")
    ref = ref[ref.variant == "bulk"].set_index("factor").reindex(g.factor).reset_index()
    bad += compare("fig1g.tsv", g, ref, ["factor", "n_bound", "rep_dir", "rep_ind", "act_dir", "act_ind",
                                         "direct", "de", "pct_act_direct", "pct_act_de"])

    h = read("fig1h.tsv")
    bad += compare("fig1h.tsv (counts)", h, g, ["factor", "n_bound", "direct", "pct_act_direct"])
    want = (h.n_bound >= 25) & (h.direct > 0)
    if list(h.shown == "yes") != list(want):
        bad.append("fig1h.tsv: the points shown are not the factors with >= 25 CUT&RUN targets and direct targets")
    fig = json.loads((REF / "fig1_H_bulk.json").read_text())
    labels = {a["text"]: (a["x"], a["y"]) for a in fig["layout"]["annotations"]}
    markers = sorted((t["x"][0], t["y"][0], t["marker"]["size"]) for t in fig["data"]
                     if t.get("hoverinfo") == "text")
    s = h[h.shown == "yes"]
    if len(markers) != len(s):
        bad.append(f"fig1h.tsv: {len(s)} points, published {len(markers)}")
    else:
        got = np.array(sorted(zip(s.marker_x, s.marker_y, s.marker_size)))
        dev = float(np.abs(got - np.array(markers)).max())
        if dev > PX_TOL:
            bad.append(f"fig1h.tsv: points differ from the published figure by up to {dev:g} px")
    for lab, x, y in zip(s.label, s.label_x, s.label_y):
        if lab not in labels:
            bad.append(f"fig1h.tsv: label {lab!r} not in the published figure")
        elif max(abs(x - labels[lab][0]), abs(y - labels[lab][1])) > PX_TOL:
            bad.append(f"fig1h.tsv: label {lab!r} at ({x:.3f}, {y:.3f}), published "
                       f"({labels[lab][0]:.3f}, {labels[lab][1]:.3f})")
    return bad


# ---------------------------------------------------------------- Fig 2A
STORED = ROOT / "data" / "scrna" / "phase_scores" / "panelC_nodupsPureCCA_v3.npz"
ACC_SECTORS = 128


def close(name: str, got, ref, rtol=1e-12, atol=1e-12) -> list[str]:
    got, ref = np.asarray(got, float), np.asarray(ref, float)
    if got.shape != ref.shape:
        return [f"{name}: {got.shape} values, reference {ref.shape}"]
    if not np.allclose(got, ref, rtol=rtol, atol=atol, equal_nan=True):
        i = int(np.argmax(np.abs(got - ref)))
        return [f"{name}: value {i + 1} is {got[i]!r}, reference {ref[i]!r}"]
    return []


def check_fig2a() -> tuple[list[str], list[str]]:
    bad, notes = [], []
    st = read("fig2a.tsv")
    ref = pd.read_csv(REF / "fig2_polar_deviation_stats.csv")
    if list(st.raw_name) != list(ref.raw_name):
        bad.append("fig2a.tsv: factor order differs from the published panel")
    ints = [c for c in ref.columns if c.startswith(("n_cells", "de_"))]
    bad += compare("fig2a.tsv", st, ref, ["factor", "raw_name"] + ints, rtol=0.0)
    bad += compare("fig2a.tsv", st, ref, [c for c in ref.columns if c not in ints + ["factor", "raw_name"]])

    z = np.load(STORED, allow_pickle=False)
    cells = read("fig2a_cells.tsv")
    dev = 0.0
    for f in [str(x) for x in z["factors"]]:
        c = cells[cells.raw_name == f]
        for col, key in (("time_h", "time"), ("x_shift", "x_shift"), ("density", "density")):
            b = close(f"fig2a_cells.tsv {f} {col}", c[col], z[f"panel/{f}/{key}"])
            bad += b
            if not b:
                dev = max(dev, float(np.max(np.abs(c[col].to_numpy() - z[f"panel/{f}/{key}"]))))
    notes.append(f"fig2a_cells.tsv: largest difference to the stored arrays {dev:.2g}")
    band = read("fig2a_rh_band.tsv")
    for col, key in (("time_h", "band_t"), ("band_lo", "band_lo"), ("band_hi", "band_hi")):
        bad += close(f"fig2a_rh_band.tsv {col}", band[col], z[key])

    rings = read("fig2a_rings.tsv")
    zd = np.load(REF / "panelC_de_nodupsPureCCA_p0.05_l1_e0.05.npz", allow_pickle=False)
    curves = pd.read_csv(REF / "fig2_cc_accumulation_panel_curves.csv")
    for f in sorted({k.split("/")[1] for k in zd.files}):
        r = rings[(rings.raw_name == f) & (rings.ring == "DE")]
        for k in ("center", "up", "dn", "up_padj_only", "dn_padj_only"):
            col = "center_h" if k == "center" else f"de_{k}"
            if not np.array_equal(r[col].to_numpy(float), zd[f"de/{f}/de_{k}"].astype(float)):
                bad.append(f"fig2a_rings.tsv {f} {col}: differs from the published DE counts")
        g = curves[curves.raw_name == f].sort_values("time_h")
        shown = np.where(g.accumulation | g.depletion, g["diff"], 0.0)[:-1]
        a = rings[(rings.raw_name == f) & (rings.ring == "accumulation")]
        bad += close(f"fig2a_rings.tsv {f} acc_value", a.acc_value, shown.reshape(ACC_SECTORS, -1).mean(axis=1),
                     rtol=0.0, atol=DENS_ATOL)
    return bad, notes


# ---------------------------------------------------------------- Fig 2B
def check_fig2b() -> tuple[list[str], list[str]]:
    bad, notes = [], []
    c = read("fig2b.tsv")
    rc = pd.read_csv(REF / "fig2_cc_accumulation_panel_curves.csv")
    if list(c.columns) != list(rc.columns):
        bad.append(f"fig2b.tsv: columns {list(c.columns)}, reference {list(rc.columns)}")
    bad += compare("fig2b.tsv", c, rc, ["version", "ci_percent", "z", "factor", "raw_name", "time_h",
                                        "accumulation", "depletion"], rtol=0.0)
    bad += compare("fig2b.tsv", c, rc, ["diff", "band"], rtol=0.0, atol=DENS_ATOL)
    if len(c) == len(rc):
        dev = max(float(np.abs(c[k].to_numpy() - rc[k].to_numpy()).max()) for k in ("diff", "band"))
        notes.append(f"fig2b.tsv: largest difference of diff and band {dev:.2g} (1/h)")

    r = read("fig2b_rows.tsv")
    rp = pd.read_csv(REF / "fig2_cc_accumulation_panel_peaks.csv")
    rp = rp.set_index("raw_name").reindex(r.raw_name).reset_index()
    bad += compare("fig2b_rows.tsv", r, rp, list(rp.columns), rtol=0.0)
    meta = json.loads((REF / "fig2_cc_accumulation_panel.json").read_text())["layout"]["meta"]
    if list(r.raw_name) != meta["row_order"] or list(r.row) != list(range(1, len(r) + 1)):
        bad.append("fig2b_rows.tsv: row order differs from the published panel")
    b = read("fig2b_phase_bar.tsv")
    if b.values.tolist() != meta["phase_bounds"]:
        bad.append(f"fig2b_phase_bar.tsv: {b.values.tolist()}, published {meta['phase_bounds']}")
    return bad, notes


# ---------------------------------------------------------------- Fig 3
def check_fig3() -> list[str]:
    bad = []
    t = read("fig3c.tsv")
    ref = pd.read_csv(ROOT / "data" / "reference" / "fig3_scores.csv")
    bad += compare("fig3c.tsv", t, ref, list(ref.columns))
    rep = t[t.representative]
    if len(t) != 630 or int(t.on_front.sum()) != 61:
        bad.append(f"fig3c.tsv: {len(t)} networks and {int(t.on_front.sum())} front members, expected 630 and 61")
    objs = [round(float(rep[o].iloc[0]), 3) for o in ("cl_reach", "nb_stability", "mlr_rnative_pooled")] \
        if len(rep) == 1 else None
    if objs != [0.708, 0.816, 0.267] or not bool(rep.on_front.all()):
        bad.append(f"fig3c.tsv: representative setting {objs}, expected a front member at [0.708, 0.816, 0.267]")

    d = read("fig3d.tsv")
    rd = pd.read_csv(REF / "fig3_links_per_window.csv")
    bad += compare("fig3d.tsv", d, rd, list(rd.columns), rtol=0.0)
    s50 = json.loads((ROOT / "data/reference/seminar/grn_s6_summary.json").read_text())["thresholds"]["50"]
    if int(d.n_edges.sum()) != s50["edges"] or s50["edges"] != 308_098 or s50["kmin"] != 31:
        bad.append(f"fig3d.tsv: {int(d.n_edges.sum())} edges, consensus summary {s50['edges']} (k_min {s50['kmin']})")
    if (d.n_pos + d.n_neg != d.n_edges).any() or len(d) != 24:
        bad.append("fig3d.tsv: n_pos + n_neg differs from n_edges, or not 24 windows")
    return bad


# ---------------------------------------------------------------- images
def png_size(path: Path) -> tuple[int, int] | None:
    with open(path, "rb") as fh:
        head = fh.read(24)
    if head[:8] != b"\x89PNG\r\n\x1a\n":
        return None
    return struct.unpack(">II", head[16:24])


def check_images() -> tuple[list[str], list[str]]:
    bad, notes = [], []
    for name, ((w, h), published) in PANELS.items():
        pdf, png = OUT / f"{name}.pdf", OUT / f"{name}.png"
        if not pdf.is_file() or pdf.read_bytes()[:5] != b"%PDF-":
            bad.append(f"{pdf.name}: missing or not a PDF")
        if not png.is_file():
            bad.append(f"{png.name}: missing")
            continue
        size = png_size(png)
        want = (int(w * SCALE), int(h * SCALE))
        if size is None or any(abs(a - b) > 1 for a, b in zip(size, want)):
            bad.append(f"{png.name}: size {size}, expected {want} (panel {w} x {h} px at scale {SCALE})")
        ref = REF / published
        if ref.is_file():
            same_bytes = filecmp.cmp(png, ref, shallow=False)
            notes.append(f"{png.name}: {'identical bytes' if same_bytes else 'bytes differ'} to the published "
                         f"image {ref.relative_to(ROOT)}")
    return bad, notes


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--no-images", action="store_true", help="do not check the PDF and PNG files")
    args = ap.parse_args(argv)
    bad, notes = [], []
    bad += check_fig1()
    b, n = check_fig2a()
    bad += b
    notes += n
    b, n = check_fig2b()
    bad += b
    notes += n
    bad += check_fig3()
    if not args.no_images:
        b, n = check_images()
        bad += b
        notes += n
    for line in notes + bad:
        print(line)
    if bad:
        print(f"FAIL: {len(bad)} difference(s)")
        return 1
    print("PASS: the data of Fig 1G, 1H, 2A, 2B, 3C and 3D match the published panel data"
          + ("" if args.no_images else ", and the images are there"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
