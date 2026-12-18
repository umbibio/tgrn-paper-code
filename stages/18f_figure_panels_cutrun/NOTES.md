# Notes on stage 18f (for maintainers)

## Which version is the reference

- The references in `data/reference/figures/fig3/` are the files of the original build in `tgrn-figures/fig3/out/` (2026-10-24 12:02, `build_cnr_panels.py` with no options): `fig3_cnr_tss_bg.{json,png}` (Fig 3A) and `fig3_cnr_counts.{csv,json,png}`. The script was last changed on 2026-10-24 12:01, before these outputs.
- The placed Fig 3A is `fig3_cnr_tss_bg.png` (md5 a107772507c00f74dcd29cc217b5b2b6) in every page variant of `fig3/scripts/build_assembled_pdf.py` (LEFT is fixed) and in the figure exports `figures_2026-11-24`, `figures_2026-12-15` and `figures_2026-12-17` (MANIFEST.csv).
- Since 2026-10-22 the panel reads the duplicate-free matrices (`CnR/network/mtx_nodups/`). Before, it read `CnR/network/mtx/` (duplicates kept). See `planning/fig3a_nodups_2026-10-22/` of the figure workspace.

## Panel letters of the page variants

| Page (build flags, date) | A | B | C | D | E | F |
|---|---|---|---|---|---|---|
| `fig3_assembled_fp3e_v3_provisional` (`--fp3e-pairs --fp3e-v3`, 2026-10-26, in the export of 2026-11-24) | `fig3_cnr_tss_bg` | `fig3_selection_flow` | `fig3_pareto_row` | `fig3_links_per_window` | overview v3 (upper) and the 6-block similarity circles (lower) | none |
| `fig3_assembled_rearr_provisional` (`--rearr`, 2026-12-10) | same | same | same | same | HDAC3-MORC overview (upper) and the former Fig 5A (lower), one letter | none |
| `fig3_assembled_rearr2_provisional` (`--rearr2`, 2026-12-10, in the export of 2026-12-15) | same | same | same | same | the rearr2 overview (step 4 = one similarity circle) and the former Fig 5A, one letter | none |
| `fig3_assembled_rearr3_provisional` (`--rearr3`, 2026-12-17, in the export of 2026-12-17) | same | same | same | same | the rearr2 overview | the former Fig 5A (`fig4_fingerprint_schematic_1page_5a_rearr3_provisional`) |

A to D do not change. The Fig 3E circles leave the page in the rearr variants (standalone figure).

The v8 manuscript (2026-12-17) places the rearr2 page of the export of 2026-12-15. Its caption letters the lower part of E as F. The six-block circles are in Fig 5A of v8. Fig 3A keeps its name here. `fig3_cnr_counts` is on no main page of v8. The v8 text cites the peaks and target genes of each factor in a supplementary figure. The supplementary figures of v8 were not available on 2026-12-18, so the panel keeps its own name and stays an unplaced panel. If a later version places it, rename it by its figure key.

Before v8, the manuscript (msast, `fig:grn_construction`) held the artwork of the export of 2026-10-20 (`fig3/fig3_artwork.png`, sha256 c5ec44ce...): A = TSS profiles (from the `mtx` matrices with duplicates kept, md5 82dafe9a... of the panel, not the current panel), B = `fig3_cnr_counts`, C = `fig3_cnr_de_venn_stars` (CUT&RUN and DE overlap), D = `fig3_schematic`, E = `fig3_pareto_row`, F = `fig3_links_per_window`. Its caption describes these six panels. This stage follows the letters of the v8 page, as stages 18c and 18e do. `fig3_cnr_counts` is the B of that artwork. It is made here because it comes from the same script and the same inputs.

## Results on 2026-12-18

- `fig3a.json` and `fig3_cnr_counts.json`: identical to the references (68,218 and 401 numbers, rtol 1e-12, observed 0, nothing ignored).
- `fig3a.tsv` equals the traces of the reference figure after the clip at 16 (observed 0 difference). `fig3_cnr_counts.tsv` is identical to `fig3_cnr_counts.csv`.
- The matrix values have 6 decimals, so pandas 3.1 and pandas 3.0.5 (original environment, numpy 2.5.3) read the same doubles. No legacy CSV parser is needed.
- PNG files: both byte-identical to the references (plotly 5.24.1, kaleido 1.4.0, Chrome 142, rendered outside the bash sandbox). PDF files: same size, different only in `/CreationDate` and `/ModDate` (16 bytes).
- Negative test: one `targets_median` in `fig3a.tsv` changed by 1e-11 relative, one `n_peaks` in `fig3_cnr_counts.tsv` changed by 1, one y value in `fig3a.json` changed by 1e-11 relative. `verify.py` failed on all three (4 failures).
- Clipped plots: HDAC3 (↑ 18), AP2III-2 (↑ 17), AP2VIIa-6 (↑ 28).
- Time 7 s (`--no-images`) or 9 s with the images, peak memory 0.35 GB. `verify.py` about 1 s.
- The test falls back to `--no-images` in the agent sandbox (the Chrome probe waits 120 s). It passed there in 128 s.

## Inputs added for this stage (core part)

| Path | Files | Size | Role |
|---|---|---|---|
| `cnr/mtx_nodups/<library>.nodups.TSS_mtx.gz` | 21 | 42.0 MB | Start point of Fig 3A |
| `cnr/peakcalls/2026-08-11_nodups_q0.075_fe1.0/<library>_Vs_IgG_CnR_peaks.narrowPeak` | 20 (AP2XII-8 was there) | 3.85 MB | Peak counts, factor order, check of the target genes |
| `reference/figures/fig3/fig3_cnr_tss_bg.{json,png}`, `fig3_cnr_counts.{csv,json,png}` | 5 | 1.22 MB | References. Read only by `verify.py` |

46 files, 47.1 MB. The core manifest has 690 files (1.36 GB) now, bundle id 124e87ef. The bundle was not packed again.

Not bundled:

- `IgG_CnR.nodups.TSS_mtx.gz` (1.5 MB): only the IgG variant reads it (`--with-igg`, not placed).
- `<library>_Vs_IgG_CnR_peaks.promoter_intersections.tsv` (21 files, 6.7 MB): the original asserted that each gene set equals this file. That check is dropped. The kept check derives each gene set again from the narrowPeak file and the TSS windows and compares it with the peak-gene table. The `.tsv` files are an intermediate of the same overlap.
- The `.bed` intersections, the bigwig tracks (`bigwig/from_deeptools`, `bigwig/from_macs2`), the BAM files and the `mtx` matrices with duplicates kept.

No extract script: the panel needs the per-bin median and quartiles over all genes and over each target set, so it needs the full gene x bin matrix. The matrices are the start point as they are (hard links of the source files, 2 MB each). A reduced form would be the plotted data itself.

## Provenance of the TSS matrices

What the source folders show (no rerun):

- Files: `20260819-study-cnr-peak-assignments/assets/input_data/CnR/network/mtx_nodups/` (the same inodes as `tgrn-data/cnr/CnR/network/mtx_nodups/`), dated 2026-10-19 20:33. They arrived with `bigwig/from_deeptools/<library>.nodups.bw` (2026-10-19 19:51) and `bigwig/from_macs2/`.
- Tool: deepTools `computeMatrix reference-point` (the JSON header in line 1 of each file). Header values: reference point TSS, upstream and downstream 2000, body 0, bin size 10, bin average type mean, missing data as zero false, skip zeros false, nan after end false, sort regions keep, scale 1, one region group `genes` of 8,778 rows, one sample label `<library>.nodups`, proc number 4.
- The header equals that of the earlier `mtx/<library>_TSS_mtx.gz` set except the sample label (`planning/fig3a_nodups_2026-10-22/fig3a_matrix_checks.csv`: same rows, same NaN pattern). The `mtx` set matches step 4 of the CUT&RUN pipeline (`tgrn-methods/cut-and-run/assets/_scripts/step4_slurm_deeptools_V2.sh`): `computeMatrix reference-point -S <Run>.bw -R <genome>.genes.gtf --transcriptID gene --transcript_id_designator gene_id -a 2000 -b 2000`, on a `bamCoverage --normalizeUsing CPM` track of `filtered.bam` (duplicates kept). deepTools 3.5.2 in the HPC environment listing of 2026-10-12 (`cut-and-run/cnr_methods_facts.md`), not recorded at run time.
- Not recorded for the `mtx_nodups` set: the command, the date of the run, the score file and its normalization, and the deepTools version. The name suggests the `from_deeptools/<library>.nodups.bw` tracks of the duplicate-free BAM files. This is open in `methods_drafts/GAPS_REGISTER.md` (CR-A07, CR-C04) and in `phase0_answers/2026-10-19/Q8.md` (open item 6).
- The values are in the units of the coverage track. The panel divides them by the flank level of each factor, so the plotted values do not depend on that unit.

## Code

Origin and sha256 in `src/tgrn_paper/NOTICE`: `fig3/scripts/build_cnr_panels.py` and the display names of `fig2/scripts/factor_names.py`. `cnr_panels.py` keeps the calculation and the drawing code of the placed panels unchanged. Its docstring lists the changes: the paths, only the placed variant of panel A (the IgG and all-gene variants are removed), no `promoter_intersections.tsv` check, extra outputs for the TSV files. `run.py` and `verify.py` are written for this repository. The JSON files are written with `json.dump(fig.to_plotly_json())`, as in stage 18e. The original wrote them with `fig.write_json` (same values).

## Left out

- Fig 3B of the current page (`fig3_selection_flow`, `build_selection_panels.py`): a drawn flow diagram. Stage 18c checks most of its numbers with Fig 3C and 3D (630 networks, 61 front members, 308,098 edges in 24 windows, and the factors, genes and minimum support of the consensus run).
- The alternates of the same script: `fig3_cnr_tss` (all genes only) and `fig3_cnr_tss_bg_igg` (IgG at the targets). Not placed.
- Supplementary items that read CUT&RUN signal or peak data:
  - `cnr-tss-heatmap` (`supp/scripts/build_cnr_tss_heatmap.py`, TSS profiles and heatmaps of the 21 libraries): it reads the `mtx` matrices with duplicates kept (46 MB more, not the inputs of Fig 3A). No Supplementary Methods page places it (the CUT&RUN QC page S7 of `planning/supp_full_set_2026-10-23` is a placeholder), and the manuscript has no figure for it.
  - `cnr-peaks-targets-per-factor` (`fig:si6_1`, "Peaks and promoter-assigned target genes per factor"): retired in the manuscript (`methods_fold/retired_removal_plan_2026-10-25.md`). Its numbers equal `fig3_cnr_counts.tsv` (checked on 2026-12-18: factor order, peaks and genes of `peaks_targets_per_factor.csv`).
  - `cnr-de-overlap-heatmaps` and `fig3_cnr_de_venn_stars` (C of the manuscript artwork): overlap of CUT&RUN targets with DE genes, not signal data. On hold in `supplementary.md`.
- The page layout (letters, captions, placement).

## License status

- Code: `build_cnr_panels.py` and `factor_names.py` are figure code of the paper (tgrn-figures). That workspace has no license file. The code is under the license of this repository, as the code of stages 18c to 18e.
- Data: the TSS matrices and the peak files are lab data of the CUT&RUN libraries of the paper (raw reads in SRA PRJNA1573244). The source folders (`20260819-study-cnr-peak-assignments/assets/input_data/CnR/`) have no license file and no use terms. The matrices are not deposited anywhere else. The authors must confirm that the matrices can go into the public bundle, as for the other CUT&RUN files of `data/cnr/`.
