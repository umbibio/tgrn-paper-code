# CUT&RUN signal panels

Stage folder: `stages/18f_figure_panels_cutrun/`

This stage draws the CUT&RUN signal panels again from the data. For each panel it writes the image (PDF and PNG), the full plotly figure (JSON) and the plotted values (TSV). The page layout of the figures (panel letters, placement, captions) is not in this repository.

| Panel | Figure title | Contents |
|---|---|---|
| Fig 3A | Construction of a time-resolved consensus regulatory map | CUT&RUN signal around the transcription start site (TSS) of the 21 factors. For each factor: the median and the interquartile range over its target genes, and the median over all 8,178 genes. The values are divided by the flank level of the factor |
| CUT&RUN peaks and target genes per factor | Not placed in the manuscript version 8 | The peaks and the target genes of the 21 factors at q < 0.075. An earlier layout of Fig 3 had this panel as Fig 3B. No main figure of version 8 shows it, so it keeps its own name (`fig3_cnr_counts`) |

The panel letters follow the manuscript version 8. Fig 3A is the same in earlier versions. Fig 3B of version 8 is a drawn flow diagram of the network construction. It shows no plotted data, so this stage does not make it. Its numbers come from Fig 3C and 3D (stage [18c](../18c_figure_panels_main/README.md)).

## Run

```bash
uv run python stages/18f_figure_panels_cutrun/run.py
uv run python stages/18f_figure_panels_cutrun/verify.py
```

- Time: `run.py` about 10 seconds, `verify.py` about 1 second. Memory: about 0.35 GB at peak, plus Chrome for the images.
- Needs: the core part of the data. No other stage. No R.
- The images need Chrome. The export uses kaleido, which starts a headless Chrome. If kaleido does not find Chrome, run `uv run kaleido_get_chrome` one time.
- To make one panel only, add `--panel NAME`. The names are `fig3a` and `fig3_cnr_counts`.
- To write the JSON and TSV files only, with no images, add `--no-images`. Then run `verify.py --no-images`. Use this when Chrome cannot start. If Chrome does not start in 60 seconds, `run.py` stops with the message "Chrome did not start". To wait longer, set `TGRN_CHROME_TIMEOUT` to a number of seconds.

## Expected

`verify.py` prints `PASS` on its last line. It compares each panel with the panel data of the original figure build (`data/reference/figures/fig3/`):

- The figure JSON, value by value (traces, shapes, text and layout). Numbers agree to a relative difference of 1e-12. In this release all numbers are identical.
- `fig3a.tsv` against the traces of the original figure: the gray line, the blue line and the blue band, after the clip at 16.
- `fig3a_factors.tsv` and `fig3_cnr_counts.tsv` against the table of the original build. The factor order, the libraries, the files and the counts are identical. The flank levels agree after rounding to 4 decimals, as in the original table.
- The fixed numbers of the data: 21 factors, 8,178 genes, 400 bins, 42,387 peaks and 48,615 factor-gene pairs on 6,888 genes.

The script also checks that each PDF and PNG file is there and that each PNG has the size of its panel. It reports which PNG files have the same bytes as the original images. In this release, with Chrome and kaleido 1.4, both PNG files have the same bytes. A difference there is not a failure: the pixels depend on the version of Chrome and on the fonts of the computer.

## Outputs

The stage writes to `outputs/18f_figure_panels_cutrun/`. Each TSV file starts with `#` lines that describe its columns. Read it with `pd.read_csv(path, sep="\t", comment="#")`. Open a JSON file with `plotly.io.read_json(path)`.

| Files | Panel | Contents |
|---|---|---|
| `fig3a.{json,pdf,png}` | Fig 3A | The panel: 21 plots in 3 rows of 7, by the number of peaks (most first) |
| `fig3a.tsv` | Fig 3A | One row per factor and bin (400 bins of 10 bp, TSS -2 kb to +2 kb): the median over all genes, and the median and the quartiles over the target genes, in signal / flank. The values are before the clip of the plot |
| `fig3a_factors.tsv` | Fig 3A | One row per factor, in the order of the plots: library, matrix file, genes, target genes, flank level, highest value and the clip label (for example "↑ 18") |
| `fig3_cnr_counts.{json,pdf,png}` | CUT&RUN peaks and target genes per factor | The panel: two bar columns on a log scale |
| `fig3_cnr_counts.tsv` | CUT&RUN peaks and target genes per factor | One row per factor: peaks, target genes, the files of the factor, the flank level and the highest all-gene value of Fig 3A |

The PNG files have a scale of 3.2 (307 dpi at the print size of the panel).

## Inputs

Paths are in `data/`.

| Path | Contents | Panels |
|---|---|---|
| `cnr/mtx_nodups/<library>.nodups.TSS_mtx.gz` | The TSS matrices of the 21 CUT&RUN libraries of the network (deepTools `computeMatrix reference-point`): 8,778 gene rows, 400 bins of 10 bp from 2 kb upstream to 2 kb downstream of the TSS, from duplicate-free reads | Fig 3A |
| `cnr/peakcalls/2026-08-11_nodups_q0.075_fe1.0/<library>_Vs_IgG_CnR_peaks.narrowPeak` | The MACS2 peaks of the 21 libraries against IgG at q < 0.075 | Fig 3A (order), peaks and target genes |
| `cnr/network_CnR_2026-08-11_nodups_q0.075_fe1.0.csv.gz` | The CUT&RUN peak-gene table at q = 0.075: the target genes of each factor | Fig 3A, peaks and target genes |
| `cnr/TSS_1000bpUp_1000bpDown.bed` | The promoter windows (TSS -1 kb to +1 kb) of the 8,178 chromosome genes | Check of the target genes |
| `cnr/qc/macs2_peaks_2026-08-11_nodups_q0.075_fe1.0_all_peak_calling_qc.csv` | The peak-calling QC at q = 0.075 | Check of the peak counts |
| `common/factors.csv` | Factor names | Both |

Only `verify.py` reads the panel data of the original build in `reference/figures/fig3/` (the files `fig3_cnr_tss_bg.*` and `fig3_cnr_counts.*`).

## Method

1. Read the TSS matrix of each factor. Drop the 600 rows on the KE* scaffolds. This keeps the 8,178 chromosome genes, in the same order in all 21 matrices.
2. The target genes of a factor are the genes of the peak-gene table. The stage derives them again from the peaks and the promoter windows: a gene is a target when a peak overlaps its TSS ± 1 kb window by at least 1 bp. The two sets must be identical.
3. For each bin, take the median and the quartiles over the genes. Empty bins (past the end of a chromosome, 77 bins in 2 genes) are left out.
4. The flank level of a factor is the mean of the all-gene median over the bins with a distance of at least 1.5 kb from the TSS. All values of the factor are divided by it. Thus 1 is the local background, and the 21 plots share one scale (0 to 16). A value above 16 is drawn at 16, and the plot gets a label with the highest value, for example "↑ 18".
5. The plots and the bars are in the order of the number of peaks (most first). A tie goes to the factor with more target genes.

## Notes for readers

- The images use the font Arial. When Arial is not installed, the panels show another font. `run.py` prints the font that it uses.
- The TSS matrices are a start point of this repository. The reads, the alignments and the coverage tracks are not in it. The matrices count each fragment one time (duplicate reads removed), as the peak calls do.
- The panel shows the target genes at q < 0.075 only, the peak-call threshold of the representative network. The thresholds of the parameter grid are in the [data guide](../../docs/DATA.md#network-thresholds).
