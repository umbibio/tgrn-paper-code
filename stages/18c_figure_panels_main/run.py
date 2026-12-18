"""Stage 18c: the first data panels of the main figures, with their plotted data.

Panels (outputs/18c_figure_panels_main/):

  fig1g  Fig 1G  DE genes per factor, direct and indirect targets (bulk test)
  fig1h  Fig 1H  direction of the direct targets against their number
  fig2a  Fig 2A  transcriptomic deviation from RH along the cell cycle (polar grid)
  fig2b  Fig 2B  cell-cycle accumulation of the knockdowns against RH
  fig3c  Fig 3C  the 630 grid networks in the three objective planes
  fig3d  Fig 3D  edges per window of the consensus network

Each panel gives <panel>.pdf, <panel>.png (scale 3.2, 307 dpi) and <panel>.tsv (the plotted values,
with "#" lines that describe the columns). Fig 2A and 2B have more TSV files:
fig2a_cells.tsv, fig2a_rings.tsv, fig2a_rh_band.tsv, fig2b_rows.tsv and fig2b_phase_bar.tsv.
Fig 2A needs the tables of Fig 2B. When only fig2a is asked for, it reads them from outputs/.

Reads data/ and outputs/11_pareto_front/fig3c_pareto_points.csv (run stage 11 first).
The image export uses plotly 5.24.1 and kaleido 1.4.0, which need Chrome. If kaleido does not find
Chrome, run: uv run kaleido_get_chrome

Run: uv run python stages/18c_figure_panels_main/run.py [--panel NAME ...] [--no-images]
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

ROOT = HERE.parents[1]
OUT = ROOT / "outputs" / "18c_figure_panels_main"
PANELS = ["fig1g", "fig1h", "fig2a", "fig2b", "fig3c", "fig3d"]


def write_tsv(df: pd.DataFrame, path: Path, header: list[str]) -> None:
    """The table as TSV, after "#" lines with the header text."""
    with open(path, "w", newline="") as fh:
        for line in header:
            fh.write(f"# {line}\n")
        df.to_csv(fh, sep="\t", index=False, lineterminator="\n")


def export(fig, base: str, images: bool) -> None:
    if images:
        from tgrn_paper.figures.pxcanvas import export as _export
        _export(fig, OUT, base)


# ---------------------------------------------------------------- Fig 1
def fig1(names: set[str], images: bool) -> None:
    import fig1_gh as F
    cnt = F.counts()
    if "fig1g" in names:
        fig, axis = F.panel_g(cnt)
        export(fig, "fig1g", images)
        t = cnt.copy()
        t.insert(1, "label", [F.label(f) for f in t.factor])
        t.insert(2, "family", [F.FAMILY[f] for f in t.factor])
        t.insert(0, "row", range(1, len(t) + 1))
        write_tsv(t, OUT / "fig1g.tsv", [
            "Fig 1G. DE genes per factor in the pooled bulk test (KD against WT), split by direction and CUT&RUN binding.",
            "DE gene: p_adj < 0.05, |Qbar| > 1, detection fraction > 0.05. Direct: DE and bound by the factor (CUT&RUN, q = 0.075). Indirect: DE and not bound.",
            "row: row of the panel (top to bottom). label: name in the panel (a dagger marks n_bound < 25). family: color group of the name.",
            "n_bound: CUT&RUN target genes of the factor. rep_dir, rep_ind: repressed (up in KD) direct and indirect DE genes. act_dir, act_ind: activated (down in KD) direct and indirect DE genes.",
            "direct: rep_dir + act_dir. de: all DE genes. pct_act_direct: percent activated among the direct targets. pct_act_de: percent activated among all DE genes.",
            f"Axis: step {axis['step']:g} genes, {axis['lmax']:g} repressed to the left, {axis['rmax']:g} activated to the right.",
        ])
        print(f"fig1g: 21 factors, {int(cnt.de.sum()):,} DE genes, {int(cnt.direct.sum()):,} direct")
    if "fig1h" in names:
        fig, pts = F.panel_h(cnt)
        export(fig, "fig1h", images)
        write_tsv(pts, OUT / "fig1h.tsv", [
            "Fig 1H. Direction of the direct targets of each factor (x) against their number (y, log scale).",
            "pct_act_direct: percent activated (down in KD) among the direct targets. 0 is all repressed, 100 is all activated. direct: number of direct targets. n_bound: CUT&RUN target genes.",
            "shown: yes if the factor has a point. reason: why a factor has no point (fewer than 25 CUT&RUN targets, or no direct targets).",
            "marker_x, marker_y, marker_size: center and diameter of the point in layout px (1 px = 1/96 in, y down). label_x, label_y: left edge and center of the label. leader: yes if a line joins the label to the point.",
            "The label layout is the best of 300 tries with seeded shuffles (random.Random(1)), so it is the same at each run.",
        ])
        print(f"fig1h: {int((pts.shown == 'yes').sum())} points, "
              f"{int((pts.shown == 'no').sum())} factors not shown")


# ---------------------------------------------------------------- Fig 2B
def fig2b(images: bool) -> tuple[pd.DataFrame, pd.DataFrame]:
    import fig2b_cc_accumulation as B
    fig, curves, rows, bar, row_px = B.build()
    export(fig, "fig2b", images)
    write_tsv(curves, OUT / "fig2b.tsv", [
        "Fig 2B. Cell-time density of each knockdown minus that of RH, on the closed 0 to 6 h grid of 513 points (the last point repeats the first).",
        "diff: KD minus RH density (1/h). band: s_KD + s_RH at z standard errors (85%, n = 2000). accumulation: diff - band > 0 (green). depletion: diff + band < 0 (purple).",
        "factor: factor name. raw_name: the name in the data files.",
    ])
    write_tsv(rows, OUT / "fig2b_rows.tsv", [
        "Fig 2B. One row per factor, in the order of the panel (row 1 at the top): the factors with a peak (earliest peak first), then the factors with no peak (empty rows).",
        "n_cells, n_cells_control: cells of the KD and of RH. has_peak, peak_time: the maximum of diff is in an accumulation run (green tick). has_trough, trough_time: the minimum is in a depletion run (purple tick).",
        "argmax_time, argmin_time: time of the maximum and the minimum of diff. accumulation_h, depletion_h: hours of the cycle in accumulation and in depletion.",
    ])
    write_tsv(bar, OUT / "fig2b_phase_bar.tsv", [
        "Fig 2B. The phase bar under the rows: the most frequent RH cc_phase in each 0.1 h time bin, with consecutive bins of the same phase merged.",
    ])
    print(f"fig2b: {int(rows.has_peak.sum())} of {len(rows)} factors with a peak, {row_px:.2f} px per row")
    return curves, rows


# ---------------------------------------------------------------- Fig 2A
def fig2a(curves: pd.DataFrame, rows: pd.DataFrame, images: bool) -> None:
    import numpy as np

    import fig2a_polar_deviation as A
    from tgrn_paper.figures.pxcanvas import IMG_SCALE
    fig, vec, stats, data = A.build(curves, rows, hybrid=images)
    if images:
        fig.write_image(str(OUT / "fig2a.png"), scale=IMG_SCALE)    # all vector
        vec.write_image(str(OUT / "fig2a.pdf"))                     # hybrid
    write_tsv(stats, OUT / "fig2a.tsv", [
        "Fig 2A. One row per factor, in the order of the polar plots (the row order of Fig 2B, read left to right and top to bottom).",
        "X_shift: the distance in the shared scVI embedding between a cell and the smoothed RH trajectory at the time of the cell. n_cells: KD cells (singlets, time error < 0.25).",
        "median_x_shift, q99_x_shift: median and 99th percentile of X_shift. frac_clipped: fraction of cells with X_shift > 5 (drawn at the rim).",
        "kde_h_r: radial bandwidth of the point KDE. kde_density_max: highest point density.",
        "de_up_total, de_dn_total: DE genes up and down in KD, summed over the 24 windows (middle and inner ring). de_up_window_max, de_dn_window_max: the highest count of one window.",
        "de_up_total_padj_only, de_dn_total_padj_only: the same sums with the p_adj < 0.05 cut only (not drawn).",
    ])
    cells = pd.concat([pd.DataFrame(dict(factor=A.display_name(f), raw_name=f, time_h=p["time"],
                                         x_shift=p["x_shift"], density=p["density"]))
                       for f, p in data["panels"].items()], ignore_index=True)
    write_tsv(cells, OUT / "fig2a_cells.tsv", [
        "Fig 2A. The cells drawn in each polar plot: angle time_h (0 to 6 h, 0 h at the top, clockwise), radius x_shift and color density (the point KDE).",
        "A factor with more than 4,000 cells shows a random sample of 4,000 (numpy seed 0). The summaries of fig2a.tsv use all cells.",
    ])
    rings = []
    for f, p in data["panels"].items():
        de = pd.DataFrame(dict(ring="DE", center_h=p["de_center"], de_up=p["de_up"], de_dn=p["de_dn"],
                               de_up_padj_only=p["de_up_padj_only"], de_dn_padj_only=p["de_dn_padj_only"]))
        acc = pd.DataFrame(dict(ring="accumulation", center_h=p["acc_center"], acc_value=p["acc_value"]))
        r = pd.concat([de, acc], ignore_index=True)
        r.insert(0, "raw_name", f)
        r.insert(0, "factor", A.display_name(f))
        rings.append(r)
    rings = pd.concat(rings, ignore_index=True)
    for c in ("de_up", "de_dn", "de_up_padj_only", "de_dn_padj_only"):
        rings[c] = rings[c].astype("Int64")
    write_tsv(rings, OUT / "fig2a_rings.tsv", [
        "Fig 2A. The rings of each polar plot. ring DE: the 24 one-hour windows (center_h), with the DE genes down in KD (de_dn, inner ring) and up in KD (de_up, middle ring).",
        "DE gene: p_adj < 0.05, |Qbar| > 1, detection fraction > 0.05. de_up_padj_only, de_dn_padj_only: with the p_adj cut only (not drawn).",
        "ring accumulation: the outer ring, 128 sectors (center_h). acc_value: mean KD minus RH density (1/h) of the sector where Fig 2B marks accumulation or depletion, 0 elsewhere.",
    ])
    band = pd.DataFrame(dict(time_h=data["band_t"], band_lo=data["band_lo"], band_hi=data["band_hi"]))
    write_tsv(band, OUT / "fig2a_rh_band.tsv", [
        "Fig 2A. The gray band of each polar plot: X_shift of the RH cells against their own trajectory, periodic 1 h rolling mean minus and plus 1 sd.",
        f"RH cells: {data['ref_n']:,}. Median X_shift of RH: {data['ref_median']:.6f}.",
    ])
    print(f"fig2a: 21 polar plots, {len(cells):,} cells drawn, max clipped fraction "
          f"{100 * float(np.max(stats.frac_clipped)):.2f}%")


# ---------------------------------------------------------------- Fig 3
def fig3(names: set[str], images: bool) -> None:
    import fig3_cd as C
    if "fig3c" in names:
        t = C.load_points()
        export(C.pareto_row_figure(t), "fig3c", images)
        write_tsv(t, OUT / "fig3c.tsv", [
            "Fig 3C. The 630 networks of the parameter grid in the three objective planes: reach (cl_reach) against one-step stability (nb_stability), reach against GO recall (mlr_rnative_pooled), and one-step stability against GO recall.",
            "q, lfc, pct, trim: the thresholds q, L, P and c of the network. on_front: member of the Pareto front (orange). representative: the representative setting (black ring).",
        ])
        print(f"fig3c: {len(t)} networks, {int(t.on_front.sum())} on the front")
    if "fig3d" in names:
        tab, totals = C.links_table()
        n_members, k_min = C.cross_check(tab, totals)
        export(C.figure(tab, totals, n_members, k_min), "fig3d", images)
        write_tsv(tab, OUT / "fig3d.tsv", [
            "Fig 3D. Edges of the consensus network in each time window. The bar color is the cell-cycle phase of the window.",
            f"The consensus network keeps an edge when at least {k_min} of the {n_members} front networks carry it.",
            "time_h: start of the window (h). n_edges: edges. n_pos, n_neg: edges with a positive (activation) and a negative (repression) weight. n_factors, n_genes: factors and target genes with at least one edge.",
        ])
        print(f"fig3d: {len(tab)} windows, {totals['n_edges']:,} edges, "
              f"{tab.n_edges.min():,} to {tab.n_edges.max():,} per window")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", action="append", choices=PANELS, help="make only this panel (repeat for more)")
    ap.add_argument("--no-images", action="store_true", help="write the TSV files only, no PDF or PNG")
    args = ap.parse_args(argv)
    names = set(args.panel or PANELS)
    images = not args.no_images
    OUT.mkdir(parents=True, exist_ok=True)

    import plotly

    from tgrn_paper.figures.fonts import measure_font
    print(f"plotly {plotly.__version__}; text measured with {measure_font()}")
    t0 = time.time()
    if names & {"fig1g", "fig1h"}:
        fig1(names, images)
    if names & {"fig2a", "fig2b"}:
        if "fig2b" in names:
            curves, rows = fig2b(images)
        else:
            curves = pd.read_csv(OUT / "fig2b.tsv", sep="\t", comment="#")
            rows = pd.read_csv(OUT / "fig2b_rows.tsv", sep="\t", comment="#")
        if "fig2a" in names:
            fig2a(curves, rows, images)
    if names & {"fig3c", "fig3d"}:
        fig3(names, images)
    print(f"wrote {OUT.relative_to(ROOT)}/ in {time.time() - t0:.0f} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
