"""Stage 18g: the cell-cycle profile panels of Fig 1, with their plotted data.

Panels (outputs/18g_figure_panels_profiles/):

  fig1a                Fig 1A  wild-type (RH) cell-cycle phase scores along the 0 to 6 h clock, one ring
                               per phase
  fig1b                Fig 1B  mRNA profiles of the 21 knockdown factors along the cell cycle, scaled
                               per gene from 0 to 1
  fig1f_umap_<s>_<e>   Fig 1F  UMAP elements: the cells of RH (s = wt) and of the AP2XII-8 knockdown
                               (s = kd), colored by phase, in two embeddings: e = stored (the UMAP stored
                               in the filtered object) and e = own (a UMAP of the stored PCA). The elements
                               are for the workflow drawing of Fig 1F

Each panel gives <panel>.json (the full plotly figure), <panel>.pdf, <panel>.png (not with --no-images)
and TSV files with the plotted values. The TSV files start with "#" lines that describe the columns.
The PNG files of Fig 1A and 1B have a scale of 3.2 (307 dpi). The PNG files of Fig 1F have 600 dpi.

Reads data/ only. The image export uses plotly 5.24.1 and kaleido 1.4.0, which need Chrome. If
kaleido does not find Chrome, run: uv run kaleido_get_chrome

Run: uv run python stages/18g_figure_panels_profiles/run.py [--panel NAME ...] [--no-images]
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

ROOT = HERE.parents[1]
OUT = ROOT / "outputs" / "18g_figure_panels_profiles"
PANELS = ["fig1a", "fig1b", "fig1f"]
IMG_SCALE = 3.2

# Fixed numbers of the data
N_GRID = 361                # Fig 1A: 0 to 6 h in steps of 1/60 h (the 6 h point repeats 0 h)
N_RH_CELLS = 6910           # Fig 1A: RH cells of the stored phase scores
N_FACTORS = 21
N_TIMES = 257               # Fig 1B: 0 to 6 h in steps of 6/256 h
N_CELLS = {"wt": 6985, "kd": 3049}      # Fig 1F: cells with a phase call


def write_tsv(df: pd.DataFrame, name: str, header: list[str], quote_text: bool = False) -> None:
    """The table as OUT/name, after "#" lines with the header text. quote_text: put the text fields in
    quotes (for the colors: pandas and R read an unquoted "#" as the start of a comment)."""
    with open(OUT / name, "w", newline="") as fh:
        for line in header:
            fh.write(f"# {line}\n")
        df.to_csv(fh, sep="\t", index=False, lineterminator="\n",
                  quoting=csv.QUOTE_NONNUMERIC if quote_text else csv.QUOTE_MINIMAL)


def export(fig, base: str, images: bool, scale: float = IMG_SCALE) -> None:
    """<base>.json (the figure as the original build wrote it), and <base>.png and <base>.pdf."""
    with open(OUT / f"{base}.json", "w") as fh:
        json.dump(fig.to_plotly_json(), fh, default=lambda o: o.tolist() if hasattr(o, "tolist") else o)
    if images:
        from tgrn_paper.figures.pxcanvas import export as _export
        _export(fig, OUT, base, scale=scale)


# ---------------------------------------------------------------- Fig 1A
def fig1a(images: bool) -> None:
    import fig1_af as F
    fig, long, summ = F.panel_a()
    assert len(long) == N_GRID * len(F.PHASES) and int(summ.n_rh_cells.iloc[0]) == N_RH_CELLS
    assert float(summ.peak_alpha.max()) == 1.0 and (long.alpha.between(0, 1)).all()
    export(fig, "fig1a", images)
    write_tsv(long, "fig1a.tsv", [
        "Fig 1A. The wild-type (RH) cell-cycle phase scores as the rings show them: one row per phase and time point.",
        f"hour: the time on the clock, 0 to 6 h in steps of 1/60 h ({N_GRID} points; the 6 h point repeats 0 h). 0 h is at the top, the time runs clockwise.",
        "phase: the ring (G1a inside to C outside). score: the sc-type phase score of the RH cells, standardized (z), fitted along the time with a periodic spline and clipped at 0.",
        "alpha: score / shared_max (0 to 1), the shading of the ring from white (0) to the phase color (1). shared_max is one maximum over all five phases (fig1a_phases.tsv).",
    ])
    write_tsv(summ, "fig1a_phases.tsv", [
        "Fig 1A. One row per phase (ring), from the inside out.",
        "radius_inner_px, radius_outer_px: the ring in layout px (1 px = 1/96 in) from the center of the clock.",
        "peak_hour: the time of the highest alpha, where the dark tick is drawn. color_hex: the ring color. tick_color_hex: the tick color (the phase color x 0.4). The text fields are in quotes, so that the readers do not take the "#" of a color for a comment.",
        "peak_score, peak_alpha: the highest score and alpha of the phase. shared_max: the highest score of all phases, which sets alpha = 1. n_rh_cells: the RH cells of the fit.",
        "label_x, label_y: the center of the phase name in layout px. label_hour: its time on the clock. label_max_fill: the highest alpha under the name (at most 0.2).",
    ], quote_text=True)
    print(f"fig1a: {N_GRID} points x {len(F.PHASES)} phases, {N_RH_CELLS:,} RH cells, peaks "
          + ", ".join(f"{r.phase} {r.peak_hour:.2f} h" for r in summ.itertuples()))


# ---------------------------------------------------------------- Fig 1B
def fig1b(images: bool) -> None:
    import fig1b_mrna as B
    m, raw = B.expression()
    assert m.shape == (N_FACTORS, N_TIMES) and np.allclose(m.min(axis=1), 0) and np.allclose(m.max(axis=1), 1)
    assert float(m.columns[0]) == 0.0 and float(m.columns[-1]) == 6.0
    fig = B.panel_b(m)
    export(fig, "fig1b", images)
    fac = pd.read_csv(B.FACTORS_CSV).set_index("factor")["gene_id"]
    rows = []
    for i, f in enumerate(B.ORDER):
        rows.append(pd.DataFrame(dict(
            row=i + 1, factor=f, label=B.label(f), family=B.FAMILY[f], gene_id=fac[f],
            time_h=m.columns.to_numpy(float), value_file=raw.iloc[i].to_numpy(float),
            expression_scaled=m.iloc[i].to_numpy(float))))
    t = pd.concat(rows, ignore_index=True)
    write_tsv(t, "fig1b.tsv", [
        "Fig 1B. The mRNA profiles of the 21 knockdown factors in the wild type (RH) along the cell cycle: one row per factor and time point.",
        "row: the row of the panel (top to bottom). label: the name in the panel. family: the color of the name (AP2, EpiF, Myb, other).",
        f"time_h: the time of the profile, 0 to 6 h in {N_TIMES} points. value_file: the value of the profile file (data/profiles/rnaexpr_scaled_v2_factors.csv.gz).",
        "expression_scaled: the plotted value, value_file scaled per gene from 0 (minimum, red) to 1 (maximum, blue). Each cell of the heat map is one time point.",
    ])
    bar = pd.DataFrame([(p, a, b, B.PHASE_COL[p]) for p, a, b in B.PHASES5],
                       columns=["phase", "start_hour", "end_hour", "color_hex"])
    write_tsv(bar, "fig1b_phase_bar.tsv", [
        "Fig 1B. The phase bar above the heat map: the fixed RH phase boundaries (h) of the figures.",
        "color_hex: the color of the phase. The text fields are in quotes, so that the readers do not take the \"#\" of a color for a comment.",
    ], quote_text=True)
    peak = m.idxmax(axis=1)
    print(f"fig1b: {N_FACTORS} factors x {N_TIMES} times, peak time {peak.min():.2f} to {peak.max():.2f} h")


# ---------------------------------------------------------------- Fig 1F
def fig1f(images: bool) -> None:
    import fig1_af as F
    els = F.panels_f()
    cells, info = [], []
    for (key, kind), (fig, c, half) in els.items():
        assert len(c) == N_CELLS[key], (key, kind, len(c))
        base = f"fig1f_umap_{key}_{kind}"
        export(fig, base, images, scale=F.F_PNG_SCALE)
        c.insert(0, "embedding", kind)
        c.insert(0, "sample", F.SAMPLES[key])
        c.insert(0, "element", base)
        cells.append(c)
        size, alpha = F.POINT[key]
        box = min(F.F_W, F.F_H - F.F_TOP) - 2 * F.F_PAD
        info.append(dict(element=base, sample=F.SAMPLES[key], condition=" ".join(F.CAPTION[key]),
                         embedding=kind, n_cells=len(c), frame_half=half, px_per_unit=box / (2 * half),
                         marker_px=size, opacity=alpha))
    write_tsv(pd.concat(cells, ignore_index=True), "fig1f_umap_cells.tsv", [
        "Fig 1F, UMAP elements. One row per element and cell, in the order of the drawing (a random order, numpy seed 0).",
        "element: the file name of the element. sample: the library (RH_221220.WT, or the AP2XII-8 knockdown). embedding: stored (the UMAP stored in the filtered object) or own (a UMAP of the stored PCA of the library, scanpy, 30 PCs, 15 neighbors, min_dist 0.5, seed 0).",
        "cell: the cell barcode. cc_phase: the phase of the cell (the color).",
        "x, y: the coordinates after the rotation or reflection to the orientation of the earlier Fig 1 (the axes of a UMAP have no meaning), centered on the mean of the cells.",
        "x_px, y_px: the center of the point in layout px (1 px = 1/96 in, y down).",
    ])
    write_tsv(pd.DataFrame(info), "fig1f_umap_elements.tsv", [
        "Fig 1F, UMAP elements. One row per element.",
        "condition: the caption of the element. n_cells: the cells (all cells of the library with a phase call).",
        "frame_half: half the width of the square data box, in units of x and y. The two samples of one embedding share it. px_per_unit: the scale (layout px per unit).",
        "marker_px: the diameter of a point in layout px. opacity: the opacity of a point.",
    ])
    print(f"fig1f: {len(els)} elements, " + ", ".join(f"{r['element']} {r['n_cells']:,} cells" for r in info))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", action="append", choices=PANELS, help="make only this panel (repeat for more)")
    ap.add_argument("--no-images", action="store_true", help="write the JSON and TSV files only, no PDF or PNG")
    args = ap.parse_args(argv)
    names = set(args.panel or PANELS)
    images = not args.no_images
    OUT.mkdir(parents=True, exist_ok=True)

    import plotly

    from tgrn_paper.figures.fonts import measure_font
    print(f"plotly {plotly.__version__}; text measured with {measure_font()}")
    t0 = time.time()
    if "fig1a" in names:
        fig1a(images)
    if "fig1b" in names:
        fig1b(images)
    if "fig1f" in names:
        fig1f(images)
    print(f"wrote {OUT.relative_to(ROOT)}/ in {time.time() - t0:.0f} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
