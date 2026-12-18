"""Stage 18f: the CUT&RUN signal panels, with their plotted data.

Panels (outputs/18f_figure_panels_cutrun/):

  fig3a            Fig 3A  CUT&RUN signal around the TSS (TSS -2 kb to +2 kb) of the 21 factors: the
                           median and the interquartile range over the target genes of each factor,
                           and the median over all 8,178 genes, divided by the flank level
  fig3_cnr_counts          CUT&RUN peaks and target genes per factor (q < 0.075). Panel B of an
                           earlier layout of Fig 3 (the artwork of 2026-10-20). Not placed in the
                           manuscript version 8

Each panel gives <panel>.json (the full plotly figure: traces, shapes, text and layout), <panel>.pdf
and <panel>.png (scale 3.2, 307 dpi; not with --no-images) and TSV files with the plotted values.
The TSV files start with "#" lines that describe the columns.

Reads data/cnr/ (TSS matrices, peak files, peak-gene table, TSS windows, peak-calling QC) and
data/common/factors.csv. The image export uses plotly 5.24.1 and kaleido 1.4.0, which need Chrome.
If kaleido does not find Chrome, run: uv run kaleido_get_chrome

Run: uv run python stages/18f_figure_panels_cutrun/run.py [--panel NAME ...] [--no-images]
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

ROOT = HERE.parents[1]
OUT = ROOT / "outputs" / "18f_figure_panels_cutrun"
PANELS = ["fig3a", "fig3_cnr_counts"]
IMG_SCALE = 3.2

# Fixed numbers of the data (the captions of the paper and the docstring of the original script).
N_FACTORS = 21
N_ROWS_MATRIX = 8778        # gene rows of each TSS matrix
N_GENES = 8178              # chromosome genes (KE* scaffold rows dropped)
N_PEAKS = 42387             # q0.075 peaks of the 21 factors (chromosomes)
N_PAIRS = 48615             # factor-gene pairs of the peak-gene table
N_TARGET_GENES = 6888       # distinct target genes


def write_tsv(df: pd.DataFrame, name: str, header: list[str]) -> None:
    """The table as OUT/name, after "#" lines with the header text."""
    with open(OUT / name, "w", newline="") as fh:
        for line in header:
            fh.write(f"# {line}\n")
        df.to_csv(fh, sep="\t", index=False, lineterminator="\n")


def export(fig, base: str, images: bool) -> None:
    """<base>.json (the figure as the original build wrote it), and <base>.png and <base>.pdf."""
    with open(OUT / f"{base}.json", "w") as fh:
        json.dump(fig.to_plotly_json(), fh, default=lambda o: o.tolist() if hasattr(o, "tolist") else o)
    if images:
        fig.write_image(str(OUT / f"{base}.png"), scale=IMG_SCALE)
        fig.write_image(str(OUT / f"{base}.pdf"))


def check_data(C, tss, genes, tab) -> None:
    """The fixed numbers of the data."""
    assert len(tab) == N_FACTORS and len(genes) == N_GENES
    assert set(tab.n_tss_rows_total) == {N_ROWS_MATRIX} and set(tab.n_tss_rows_kept) == {N_GENES}
    assert set(genes) == set(C.tss_windows().gene_id), "matrix genes differ from the TSS windows"
    assert int(tab.n_peaks.sum()) == N_PEAKS, int(tab.n_peaks.sum())
    assert (tab.n_peaks == tab.n_peaks_incl_scaffolds).all(), "a peak file has KE* scaffold peaks"
    net = pd.read_csv(C.NET_CSV, usecols=["factor_name", "gene_id"])
    assert len(net) == N_PAIRS == int(tab.n_genes.sum()) and net.gene_id.nunique() == N_TARGET_GENES
    assert {d["n_targets"] for d in tss.values()} == set(tab.n_genes)
    nan = {(d["n_nan_kept"], d["n_nan_genes"]) for d in tss.values()}
    assert nan == {(77, 2)}, f"NaN bins, genes: {nan}"


def fig3a(C, x, tss, order, images: bool) -> None:
    fig = C.tss_figure(x, tss, order)
    export(fig, "fig3a", images)
    ymax = C.A_YRANGE_BG[1]
    rows, facs = [], []
    for k, f in enumerate(order):
        d = tss[f]
        top = float(max(np.nanmax(d["t_q75"]), np.nanmax(d["t_med"])))
        facs.append(dict(
            plot=k + 1, plot_row=k // C.A_COLS + 1, plot_col=k % C.A_COLS + 1, factor=f, sample=d["sample"],
            matrix_file=d["file"], n_rows_matrix=d["n_total"], n_genes=d["n_kept"], n_nan_bins=d["n_nan_kept"],
            n_targets=d["n_targets"], flank_level=d["flank"], targets_top=top,
            clipped=top > ymax, clip_label=f"\u2191 {top:.0f}" if top > ymax else ""))
        rows.append(pd.DataFrame(dict(
            factor=f, bin=np.arange(1, len(x) + 1), offset_kb=x, all_genes_median=d["med"],
            targets_median=d["t_med"], targets_q25=d["t_q25"], targets_q75=d["t_q75"])))
    write_tsv(pd.concat(rows, ignore_index=True), "fig3a.tsv", [
        "Fig 3A. CUT&RUN signal around the transcription start site (TSS) of each factor, in 400 bins of 10 bp from 2 kb upstream to 2 kb downstream.",
        "Rows: the 21 factors in the order of the plots (fig3a_factors.tsv), and the bins in the order of the distance.",
        "offset_kb: the center of the bin, in kb from the TSS, on the strand of the gene (negative = upstream).",
        f"Values: signal / flank. The flank level of a factor (fig3a_factors.tsv) is the mean of all_genes_median over the bins with |offset_kb| >= {C.FLANK_KB}, before the division.",
        f"all_genes_median: the median over all {N_GENES:,} chromosome genes (gray line). targets_median, targets_q25, targets_q75: the median (blue line) and the quartiles (blue band) over the target genes of the factor (peak q < 0.075 in TSS +/- 1 kb).",
        "The statistics leave out the empty bins (past the end of a chromosome). The values are before the clip of the plot: the plot shows them up to 16.",
    ])
    write_tsv(pd.DataFrame(facs), "fig3a_factors.tsv", [
        "Fig 3A. One row per factor, in the order of the plots: 3 rows of 7, by the number of peaks (most first).",
        "plot, plot_row, plot_col: the position of the plot. sample: the CUT&RUN library. matrix_file: its TSS matrix in data/cnr/mtx_nodups/.",
        f"n_rows_matrix: the gene rows of the matrix. n_genes: the rows on the chromosomes (the KE* scaffold rows are dropped). n_nan_bins: the empty bins of these rows.",
        "n_targets: the target genes of the factor. flank_level: the number that divides all values of the factor (in the units of the matrix).",
        "targets_top: the highest value of targets_median and targets_q75. clipped: targets_top is above 16, the top of the y axis. clip_label: the label of the plot.",
    ])
    print(f"fig3a: {len(order)} factors, {N_GENES:,} genes, {sum(r['clipped'] for r in facs)} plots clipped "
          f"({', '.join(r['factor'] + ' ' + r['clip_label'] for r in facs if r['clipped'])})")


def fig3_cnr_counts(C, tab, order, images: bool) -> None:
    fig, row_px = C.counts_figure(tab, order)
    export(fig, "fig3_cnr_counts", images)
    write_tsv(tab, "fig3_cnr_counts.tsv", [
        "CUT&RUN peaks and target genes per factor (q < 0.075), in the order of the panel and of the plots of Fig 3A (most peaks first). The columns of fig3_cnr_counts.csv of the original build.",
        "sample: the CUT&RUN library. tss_file, peaks_file, assignment_file: the TSS matrix, the peak file and the peak-gene table (data/cnr/).",
        "n_peaks: the peaks on the chromosomes (left bars). n_peaks_incl_scaffolds: all rows of the peak file. n_genes: the target genes, genes with a peak in TSS +/- 1 kb (right bars).",
        "n_tss_rows_total, n_tss_rows_kept: the gene rows of the TSS matrix, and the rows on the chromosomes.",
        "tss_flank_level: the flank level of Fig 3A (4 decimals). tss_max_enrichment: the highest value of the all-gene median of Fig 3A, in signal / flank (3 decimals).",
        f"The bars are on a log scale. {row_px:.2f} px per row.",
    ])
    print(f"fig3_cnr_counts: {len(tab)} factors, {int(tab.n_peaks.sum()):,} peaks, "
          f"{int(tab.n_genes.sum()):,} factor-gene pairs")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", action="append", choices=PANELS, help="make only this panel (repeat for more)")
    ap.add_argument("--no-images", action="store_true", help="write the JSON and TSV files only, no PDF or PNG")
    args = ap.parse_args(argv)
    names = set(args.panel or PANELS)
    images = not args.no_images
    OUT.mkdir(parents=True, exist_ok=True)

    import plotly

    import cnr_panels as C
    from tgrn_paper.figures.fonts import measure_font
    print(f"plotly {plotly.__version__}; font {measure_font()}")
    t0 = time.time()
    x, tss, genes, tab, order = C.build()
    check_data(C, tss, genes, tab)
    print(f"read {len(tss)} TSS matrices and peak files in {time.time() - t0:.0f} s")
    if "fig3a" in names:
        fig3a(C, x, tss, order, images)
    if "fig3_cnr_counts" in names:
        fig3_cnr_counts(C, tab, order, images)
    print(f"wrote {OUT.relative_to(ROOT)}/ in {time.time() - t0:.0f} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
