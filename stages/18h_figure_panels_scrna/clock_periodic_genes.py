"""The cosinor fits of five example genes (item cc-clock-periodic-genes): the profiles of panel D of supp_clock.

Code from the figure scripts of the paper: supp/scripts/build_cc_clock_periodic_genes.py (see
src/tgrn_paper/NOTICE). The page layout places the region (0, 0, 180, 58) mm of this figure: the
item panel (a) and its legend. The calculations, the drawing code of (a) and the asserts are
unchanged. The changes:

- Inputs: the rows and columns of the five example genes of the cosinor rerun (_work tables of the
  original build, sclab 0.4.2), fixed inputs in data/supp_figures/supp_clock/ (extract_clock.py).
- build_tables() keeps the cosinor table (with the column names of cosinor_genes.csv.gz), the
  example profiles and the fitted curves. It writes no files. Removed: the peak time in hours (map
  from pseudotime to hours, sclab), the gene names and descriptions, the peak-time histogram, the
  heatmap table and the reproduction check against the seminar caches.
- draw() leaves out the item panels (b) and (c). They are outside the placed region and need the
  cosinor results of all genes and the map from pseudotime to hours. The heatmap of (c) is drawn
  again at the size of the page layout (clock_heatmap.py). The panel letters are drawn only when
  clock_common.LETTERS is True.
- draw() returns the figure. The stage writes the files.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

import clock_common as C

EX = [("TGME49_250340", "CEN2", "Strongly periodic"),
      ("TGME49_270250", "GRA1", "Periodic, peak at the seam"),
      ("TGME49_219750", "Cytochrome c (putative)", "Borderline"),
      ("TGME49_247460", "PCNA1", "Not periodic on pseudotime"),
      ("TGME49_239740", "GRA14", "Not periodic")]
C_FITLINE = C.C_KEEP
C_BINS = C.C_MED
C_FINE = "#a3a19b"
C_PER = C.C_KEEP
C_NON = "#bdbbb6"


def build_tables():
    tab = C.read_csv(C.INPUTS / "cosinor_examples.csv", index_col=0)
    prof = C.read_csv(C.INPUTS / "profile10_examples.csv", index_col=0)
    fine = C.read_csv(C.INPUTS / "fine40_examples.csv", index_col=0)
    out = tab.rename(columns={"cosinor_padj": "fdr", "cosinor_pvalue": "p_value", "cosinor_amplitude": "amplitude",
                              "cosinor_intercept": "mesor", "cosinor_r_squared": "r_squared",
                              "cosinor_peak_time": "peak_pseudotime", "cosinor_phase": "phase_rad"})
    out["periodic_fdr_0p01"] = out["fdr"] < 0.01

    rows, fits = [], []
    tg = np.linspace(0, 1, 401)
    for g, lab, note in EX:
        for b, v in prof.loc[g].items():
            rows.append(dict(gene_id=g, label=lab, kind="tested_bin_10", pseudotime=float(b), log1p_cp10k=v))
        for b, v in fine[g].items():
            rows.append(dict(gene_id=g, label=lab, kind="fine_bin_40", pseudotime=float(b), log1p_cp10k=v))
        r = tab.loc[g]
        fits += [dict(gene_id=g, label=lab, pseudotime=t, fit=r.cosinor_intercept + r.cosinor_amplitude
                      * np.cos(2 * np.pi * (t - r.cosinor_peak_time))) for t in tg]
    ex = pd.DataFrame(rows)
    fits = pd.DataFrame(fits)
    return out, ex, fits


def fdr_txt(q):
    if q < 1e-3:
        m, e = f"{q:.1e}".split("e")
        return rf"{m} $\times$ 10$^{{{int(e)}}}$"
    return f"{q:.3f}"


def draw(out, ex, fits):
    plt = C.mpl_setup()
    from matplotlib.gridspec import GridSpec
    from matplotlib.lines import Line2D

    Wd, H = 180, 150
    fig = plt.figure(figsize=(Wd * C.MM, H * C.MM))

    # ---------------------------------------------------------------- (a)
    ga = GridSpec(1, 5, figure=fig, left=0.06, right=0.99, top=0.93, bottom=0.7, wspace=0.36)
    C.panel_letter(fig, 0.005, 0.995, "A", size=9.5, box=True)
    for j, (g, lab, note) in enumerate(EX):
        ax = fig.add_subplot(ga[0, j])
        r = out.loc[g]
        f = ex[(ex["gene_id"] == g) & (ex["kind"] == "fine_bin_40")]
        t = ex[(ex["gene_id"] == g) & (ex["kind"] == "tested_bin_10")]
        ff = fits[fits["gene_id"] == g]
        fx, fy = f["pseudotime"].to_numpy(), f["log1p_cp10k"].to_numpy()
        ax.plot(np.r_[fx, 1], np.r_[fy, fy[0]], color=C_FINE, lw=0.5, marker="o", ms=1.3, zorder=1)
        ax.plot(ff["pseudotime"], ff["fit"], color=C_FITLINE, lw=1.1, zorder=2)
        ax.scatter(t["pseudotime"], t["log1p_cp10k"], s=10, color=C_BINS, edgecolors="white", linewidths=0.4,
                   zorder=4)
        ax.axvline(r["peak_pseudotime"] % 1, color=C.C_TEXT, lw=0.6, ls=(0, (2, 1.5)), zorder=3)
        yl = np.r_[fy, t["log1p_cp10k"].to_numpy(), ff["fit"].to_numpy()]
        rng = yl.max() - yl.min()
        ax.set_ylim(yl.min() - 0.06 * rng, yl.max() + 0.75 * rng)
        ax.set_xlim(0, 1)
        ax.set_xticks([0, 0.5, 1])
        ax.set_xticklabels(["0", "0.5", "1"])
        ax.set_xlabel("Pseudotime", labelpad=1)
        call = "periodic" if r["periodic"] else "not periodic"
        ax.text(0.97, 0.97, f"$R^2$ = {r['r_squared']:.2f}\nAmplitude = {r['amplitude']:.2f}\n"
                f"FDR = {fdr_txt(r['fdr'])}\n{call}", transform=ax.transAxes, ha="right", va="top", fontsize=5.3,
                linespacing=1.2, color=C.C_KEEP if r["periodic"] else C.C_MUTED, zorder=6,
                bbox=dict(fc="white", ec="none", alpha=0.85, pad=0.8))
        ax.set_title(f"{lab}\n{note}", fontsize=6.0, pad=2.5, loc="left", linespacing=1.15)
        if j == 0:
            ax.set_ylabel("Pooled log(1 + CP10k)", labelpad=1.5)
    fig.legend(handles=[Line2D([], [], marker="o", ls="", ms=3.2, color=C_BINS, label="Ten tested bins"),
                        Line2D([], [], marker="o", ls="-", lw=0.5, ms=1.5, color=C_FINE,
                               label="Finer bins (reference only, not tested)"),
                        Line2D([], [], color=C_FITLINE, lw=1.1, label="Fitted sinusoid"),
                        Line2D([], [], color=C.C_TEXT, lw=0.6, ls=(0, (2, 1.5)), label="Peak")],
               loc="upper center", bbox_to_anchor=(0.53, 0.645), ncol=4, fontsize=5.8, columnspacing=1.8)

    # ---------------------------------------------------------------- (b), (c): not placed
    return fig
