"""The overview of the cell-cycle clock (item cc-clock-overview): the panels A, B and E of supp_clock.

Code from the figure scripts of the paper: supp/scripts/build_cc_clock_overview.py (see
src/tgrn_paper/NOTICE). The page layout places two regions of this figure: (0, 0, 110, 57) mm with
the item panels (a) and the SNR bars of (b), and (83.4, 59.5, 179.6, 118.3) mm with the item panel
(d). The calculations, the drawing code of these parts and the asserts are unchanged. The changes:

- Inputs: the fixed inputs of data/supp_figures/supp_clock/ (extract_clock.py) in place of the _work
  folders and the item tables of the other clock figures, and data/scrna/annotations/ in place of
  the stored annotations.
- build_tables() returns the table of the singlets kept per library (also as the original wrote it,
  with 2 decimals) and writes no files. The fixed numbers of overview_numbers.csv are not written.
- draw() leaves out the parts of the figure that the page layout does not place: the fitted periodic
  curves of (b) (they need PC5 and PC7 of the cells and the initial order) and (c) (the density and
  the map from pseudotime to hours, sclab). They are outside the two regions. The panel letters are
  drawn only when clock_common.LETTERS is True.
- draw() returns the figure. The stage writes the files.
"""
from __future__ import annotations

import io
import json

import numpy as np
import pandas as pd

import clock_common as C
import clock_reference_trajectory as R
import legacy_csv

EXAMPLE = "TTGTTTGTCGCCAGTG-1"


def build_tables():
    cells, misc = R.load_clock()
    cu = R.load_curve()
    marks = R.hour_marks_table(cu)

    rows = []
    for f in sorted(C.ANNOT_DIR.glob(f"*.filtered10.annotations.{C.ANNOT}.csv.gz")):
        s = f.name.split(".filtered10")[0]
        if not ("_RH.KD" in s or s == C.WT):
            continue
        a = C.read_csv(f, usecols=["barcodes", "time", "time_error"])
        rows.append(dict(sample=s, n_singlets=len(a), n_unassigned=int(a["time"].isna().sum()),
                         n_retained=int((a["time_error"] < C.TE_MAX).sum())))
    lib = pd.DataFrame(rows)
    lib["pct_retained"] = 100 * lib["n_retained"] / lib["n_singlets"]
    n_genes = pd.Series(json.loads((C.INPUTS / "transfer_info.json").read_text()))["n_genes_transfer_set"]
    assert len(lib) == 22 and lib["n_retained"].sum() == 198284 and lib["n_singlets"].sum() == 211052
    return cells, cu, marks, misc, lib, int(n_genes)


def retained_table(lib):
    """retained_per_library.csv as the original wrote it (2 decimals) and read again."""
    buf = io.StringIO()
    lib.to_csv(buf, index=False, float_format="%.2f")
    buf.seek(0)
    return legacy_csv.read_csv(buf)


def flow(fig, x0, x1, y, h, labels):
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
    n = len(labels)
    gap = 0.018
    w = (x1 - x0 - gap * (n - 1)) / n
    for i, lab in enumerate(labels):
        x = x0 + i * (w + gap)
        fig.add_artist(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.002,rounding_size=0.006",
                                      transform=fig.transFigure, fc="#eef3fa", ec=C.C_KEEP, lw=0.6))
        fig.text(x + w / 2, y + h / 2, lab, ha="center", va="center", fontsize=5.4, linespacing=1.15)
        if i < n - 1:
            fig.add_artist(FancyArrowPatch((x + w + 0.002, y + h / 2), (x + w + gap - 0.002, y + h / 2),
                                           transform=fig.transFigure, arrowstyle="-|>", mutation_scale=5, lw=0.6,
                                           color=C.C_MUTED, shrinkA=0, shrinkB=0))


def transfer_inputs():
    """The UMAP of the transfer rerun (WT and AP2XII-8) and the 20 WT neighbors of the example cell."""
    u = C.read_csv(C.INPUTS / "umap_transfer.csv.gz")
    nb = C.read_csv(C.INPUTS / "example_cell_neighbors.csv")
    return u, nb


def draw(cells, cu, marks, misc, lib, n_genes):
    plt = C.mpl_setup()
    from matplotlib.lines import Line2D

    W, H = 180, 120
    fig = plt.figure(figsize=(W * C.MM, H * C.MM))

    # ---------------------------------------------------------------- (a) 3D ring
    ax = fig.add_axes([0.0, 0.5, 0.34, 0.47], projection="3d")
    ax.computed_zorder = False
    o = np.argsort(cells["time"].to_numpy())
    sc = ax.scatter(cells["PC1"].to_numpy()[o], cells["PC2"].to_numpy()[o], cells["PC3"].to_numpy()[o],
                    c=cells["time"].to_numpy()[o], cmap=C.CMAP_TIME, vmin=0, vmax=6, s=0.5, linewidths=0,
                    alpha=0.8, rasterized=True, depthshade=False)
    ax.plot(cu["PC1"], cu["PC2"], cu["PC3"], color="white", lw=2.0, zorder=5)
    ax.plot(cu["PC1"], cu["PC2"], cu["PC3"], color=C.C_FIT, lw=0.8, zorder=6)
    for _, r in marks.iterrows():
        x, y, z = r["PC1"], r["PC2"], r["PC3"]
        if r["hour"] == 0:
            ax.scatter([x], [y], [z], s=30, marker="*", c=C.C_THR, edgecolors=C.C_TEXT, linewidths=0.4, zorder=8,
                       depthshade=False)
            ax.text(x, y, z + 3, "0 h", fontsize=5.6, fontweight="bold", zorder=9)
        else:
            ax.scatter([x], [y], [z], s=8, c="white", edgecolors=C.C_TEXT, linewidths=0.5, zorder=8,
                       depthshade=False)
    ax.view_init(elev=22, azim=-62)
    ax.set_xlabel("PC1", labelpad=-12, fontsize=5.8)
    ax.set_ylabel("PC2", labelpad=-12, fontsize=5.8)
    ax.set_zlabel("PC3", labelpad=-13, fontsize=5.8)
    ax.set_xticklabels([])
    ax.set_yticklabels([])
    ax.set_zticklabels([])
    for a in (ax.xaxis, ax.yaxis, ax.zaxis):
        a.pane.set_facecolor((1, 1, 1, 0))
        a.pane.set_edgecolor("#cccccc")
        a._axinfo["grid"]["color"] = (0.9, 0.9, 0.9, 1)
        a._axinfo["grid"]["linewidth"] = 0.3
    ax.tick_params(length=0, pad=-4)
    cax = fig.add_axes([0.355, 0.6, 0.008, 0.24])
    cb = fig.colorbar(sc, cax=cax, ticks=range(7))
    cb.set_label("Time (h)", labelpad=1.5)
    cb.outline.set_visible(False)
    cb.solids.set_rasterized(True)
    fig.text(0.04, 0.965, f"WT cells ({C.fmt_n(len(cells))}) trace a closed loop", fontsize=6.3, ha="left",
             va="top")
    fig.text(0.04, 0.935, "White dots: whole hours", fontsize=5.4, ha="left", va="top", color=C.C_MUTED)
    C.panel_letter(fig, 0.005, 0.995, "A", size=9.5, box=True)

    # ---------------------------------------------------------------- (b) SNR (the fitted curves are not placed)
    snr = np.asarray(misc["snr"])[:20]
    keep = np.asarray(misc["snr_mask"], bool)[:20]
    axb = fig.add_axes([0.445, 0.6, 0.13, 0.32])
    axb.bar(np.arange(1, 21), snr, color=np.where(keep, C.C_KEEP, C.C_DROP), width=0.75, lw=0)
    axb.axhline(C.SNR_MIN, color=C.C_THR, lw=0.6, ls=C.LS_THR)
    axb.text(20.8, C.SNR_MIN + 0.02, "0.75", color=C.C_THR, fontsize=5.4, ha="right", va="bottom")
    axb.set_xticks([1, 10, 20])
    axb.set_xlim(0.2, 20.8)
    axb.set_ylim(0, 1.08)
    axb.set_yticks([0, 0.5, 1])
    axb.set_xlabel("Principal component", labelpad=1)
    axb.set_ylabel("Normalized SNR", labelpad=1)
    fig.text(0.41, 0.965, "Signal-to-noise ratio per component", fontsize=6.3, ha="left", va="top")
    C.panel_letter(fig, 0.39, 0.995, "B", size=9.5, box=True)

    # ---------------------------------------------------------------- (c) not placed

    # ---------------------------------------------------------------- (d) transfer
    u, nb = transfer_inputs()
    axd = fig.add_axes([0.5, 0.17, 0.2, 0.25])
    wt = u[u["library"] == "WT"]
    kd = u[u["library"] != "WT"]
    axd.scatter(wt["umap1"], wt["umap2"], s=0.3, color="#d9d8d4", linewidths=0, rasterized=True)
    axd.scatter(kd["umap1"], kd["umap2"], s=0.3, color="#f3cf9e", linewidths=0, rasterized=True)
    me = kd[kd["barcode"] == EXAMPLE].iloc[0]
    wpos = wt.set_index("barcode").loc[nb["wt_cell"], ["umap1", "umap2"]].to_numpy()
    for (px, py), wgt in zip(wpos, nb["weight"]):
        axd.plot([me["umap1"], px], [me["umap2"], py], color=C.C_MUTED, lw=0.25 + 0.6 * wgt / nb["weight"].max(),
                 zorder=3)
    axd.scatter(wpos[:, 0], wpos[:, 1], s=7, c=nb["wt_time"], cmap=C.CMAP_TIME, vmin=0, vmax=6,
                edgecolors=C.C_TEXT, linewidths=0.25, zorder=4)
    axd.scatter([me["umap1"]], [me["umap2"]], s=55, marker="*", color=C.C_KD, edgecolors=C.C_TEXT, linewidths=0.4,
                zorder=5)
    axd.set_aspect("equal", adjustable="datalim")
    axd.set_xticks([])
    axd.set_yticks([])
    for sp in axd.spines.values():
        sp.set_visible(False)
    axd.legend(handles=[Line2D([], [], marker="o", ls="", ms=2.5, color="#bdbbb6", label="WT"),
                        Line2D([], [], marker="o", ls="", ms=2.5, color="#e8b066", label="KD (AP2XII-8)"),
                        Line2D([], [], marker="*", ls="", ms=5, color=C.C_KD, mec=C.C_TEXT, mew=0.4,
                               label="One KD cell"),
                        Line2D([], [], marker="o", ls="", ms=3, color="#21918c", mec=C.C_TEXT, mew=0.3,
                               label="Its 20 WT neighbors,\ncolored by time")],
               loc="center left", bbox_to_anchor=(1.0, 0.78), fontsize=5.2, handletextpad=0.2, labelspacing=0.3)
    nr, ns = int(lib["n_retained"].sum()), int(lib["n_singlets"].sum())
    fig.text(0.715, 0.275, "Phase: weighted vote\nTime: median-centered\nweighted mean of neighbor times",
             fontsize=5.4, ha="left", va="top", linespacing=1.2)
    fig.text(0.715, 0.19, f"Time error < 0.25 h: retained\n{C.fmt_n(nr)} of {C.fmt_n(ns)} singlets "
             f"({100 * nr / ns:.1f}%)\nacross 22 libraries", fontsize=5.4, ha="left", va="top", linespacing=1.2,
             fontweight="normal")
    fig.text(0.5, 0.475, "KD cells take phase and time from their WT neighbors", fontsize=6.3, ha="left", va="top")
    fig.text(0.5, 0.445, f"Pairwise run per KD library on {C.fmt_n(n_genes)} transfer genes", fontsize=5.4,
             ha="left", va="top", color=C.C_MUTED)
    flow(fig, 0.5, 0.99, 0.02, 0.06, ["Joint CCA space\n(50 components)", "BBKNN graph\n(20 WT neighbors)",
                                       "Weighted vote and\nmedian-centered\nweighted mean", "Time-error filter\n(< 0.25 h)"])
    C.panel_letter(fig, 0.465, 0.5, "D", size=9.5, box=True)
    return fig
