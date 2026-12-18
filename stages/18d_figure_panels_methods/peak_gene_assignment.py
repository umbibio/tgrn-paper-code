"""Peak-gene assignment and normalization: the fold enrichment of the target genes of a CUT&RUN peak file.

Code from the figure scripts of the paper: supp/scripts/build_peak_gene_assignment_normalization.py (see src/tgrn_paper/NOTICE). The
drawing code is unchanged. The statistics are calculated again from the
peak-gene table (data/cnr) and checked against grn_tf_cnr_q0.075.csv.gz and grn_trim_MYB3_q0.075.csv
of stage 18a. grn_tf_peaks_q0.075.csv.gz of stage 18a gives the number of AP2XII-8 peaks. main() is
split into tables() and figure(). write_tables() is now tables().
"""
from __future__ import annotations


import numpy as np
import pandas as pd

import sm67_common as C
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from scipy.stats import median_abs_deviation, norm  # noqa: E402


ID = "peak-gene-assignment-normalization"
W, H = C.FIG_W, 4.75
Q = "0.075"
Z_TRIM = norm.ppf(1 - C.REP_SET["crci"] / 100)          # -1.645
COL_HIST = "#aab3b9"
COL_TRIM = "#1f2328"
COL_S = "#7b3294"
COL_WIN = "#d9d3ea"
COL_PEAK = "#4d5a63"
COL_PEAK_OFF = "#c3c8cc"


def stats(x):
    med = float(np.median(x))
    sd = 1.4826 * float(median_abs_deviation(x))
    return dict(median=med, robust_sd=sd, cap_u=med + 2 * sd, x_trim=med + Z_TRIM * sd)


def load():
    cr = pd.read_csv(C.CNR_TABLE.format(q=Q))
    names = C.gene_names()
    out = {}
    for f in ("AP2XII-8", "MYB3"):
        t = cr[cr.factor_name == f].copy()
        s = stats(t.signal_value)
        t["z"] = (t.signal_value - s["median"]) / s["robust_sd"]
        t["s"] = np.minimum(t.signal_value, s["cap_u"]) / s["cap_u"]
        t["trimmed"] = t.z <= Z_TRIM
        t["gene_name"] = t.gene_id.map(names)
        out[f] = (t, s)
    # cross-checks against the seminar caches
    a = pd.read_csv(f"{C.CACHE}/grn_tf_cnr_q0.075.csv.gz").set_index("gene_id")
    t = out["AP2XII-8"][0].set_index("gene_id")
    assert len(a) == len(t) == 2544
    assert np.allclose(a.loc[t.index, "rZ"], t.z) and np.allclose(a.loc[t.index, "sv_norm"], t.s)
    m = pd.read_csv(f"{C.CACHE}/grn_trim_MYB3_q0.075.csv").set_index("gene_id")
    t = out["MYB3"][0].set_index("gene_id")
    assert len(m) == len(t) == 397 and (m.loc[t.index, "trimmed"].to_numpy() == t.trimmed.to_numpy()).all()
    assert np.allclose(m.loc[t.index, "rZ"], t.z)
    out["MYB3"][0]["edges_removed_by_trim"] = out["MYB3"][0].gene_id.map(m.edges_lost).astype(int)
    out["AP2XII-8"][0]["edges_removed_by_trim"] = 0
    pk = pd.read_csv(f"{C.CACHE}/grn_tf_peaks_q0.075.csv.gz")
    return out, len(pk)


# ------------------------------------------------------------------ a: schematic
def panel_assign(ax):
    ax.set_xlim(0, 10)
    ax.set_ylim(-1.05, 2.35)
    ax.axis("off")
    y0 = 0.0
    ax.plot([0.1, 9.9], [y0, y0], color=C.COL_MUTED, lw=0.8)
    genes = [(1.5, 3.7, +1, "gene A"), (5.55, 4.0, -1, "gene B"), (6.45, 8.7, +1, "gene C")]
    for tss, end, st, lab in genes:
        ax.add_patch(Rectangle((tss - 0.6, y0 - 0.42), 1.2, 0.84, fc=COL_WIN, ec="none", alpha=0.75))
        x0, x1 = sorted((tss, end))
        ax.add_patch(Rectangle((x0, y0 - 0.13), x1 - x0, 0.26, fc="#e9ecee", ec=C.COL_MUTED, lw=0.5))
        ax.plot([tss, tss], [y0 + 0.13, y0 + 0.34], color=C.COL_TEXT, lw=0.7)
        ax.annotate("", xy=(tss + 0.32 * st, y0 + 0.34), xytext=(tss, y0 + 0.34),
                    arrowprops=dict(arrowstyle="-|>", color=C.COL_TEXT, lw=0.7, mutation_scale=5))
        ax.text((x0 + x1) / 2, y0 - 0.22, lab, ha="center", va="top", fontsize=6.2)
    # overlap of the two divergent windows (B and C)
    peaks = [(0.98, 1.28, 0.8, COL_PEAK_OFF), (1.72, 2.08, 1.55, COL_PEAK), (5.25, 6.05, 1.2, COL_PEAK),
             (3.05, 3.35, 1.0, COL_PEAK_OFF)]
    for s, e, h, c in peaks:
        ax.add_patch(Rectangle((s, 0.48), e - s, h * 0.72, fc=c, ec="none"))
    ax.text(1.55, 1.70, "two peaks in the window of A:\nthe stronger one is kept", ha="center", va="bottom",
            fontsize=6, linespacing=1.15)
    ax.text(3.2, 1.30, "gene-body peak outside\nevery window:\nnot assigned", ha="center", va="bottom",
            fontsize=6, color=C.COL_MUTED, linespacing=1.15)
    ax.text(5.65, 1.47, "one peak over two divergent\nwindows: assigned to B and C", ha="center", va="bottom",
            fontsize=6, linespacing=1.15)
    ax.text(8.55, 1.05, "peak height = MACS2\nfold enrichment $x$", ha="center", va="center", fontsize=6,
            color=C.COL_MUTED, linespacing=1.15)
    # legend
    ly = -0.85
    ax.add_patch(Rectangle((0.15, ly - 0.09), 0.32, 0.18, fc=COL_WIN, ec="none", alpha=0.75))
    ax.text(0.55, ly, "TSS ± 1 kb window", va="center", fontsize=6)
    ax.add_patch(Rectangle((2.55, ly - 0.09), 0.32, 0.18, fc=COL_PEAK, ec="none"))
    ax.text(2.95, ly, "assigned peak (sets $x$ of the gene)", va="center", fontsize=6)
    ax.add_patch(Rectangle((5.75, ly - 0.09), 0.32, 0.18, fc=COL_PEAK_OFF, ec="none"))
    ax.text(6.15, ly, "peak not used", va="center", fontsize=6)


# ------------------------------------------------------------------ b, c: histograms
def z_axis(ax, s, label):
    sec = ax.secondary_xaxis("top", functions=(lambda v: (v - s["median"]) / s["robust_sd"],
                                               lambda z: s["median"] + z * s["robust_sd"]))
    sec.set_xlabel(label, labelpad=2)
    sec.tick_params(labelsize=6)
    for sp in ("top",):
        sec.spines[sp].set_linewidth(0.5)
    return sec


def panel_ap2(ax, t, s, n_peaks, xmax=14.0):
    x = t.signal_value.to_numpy()
    bins = np.arange(1.5, xmax + 1e-9, 0.25)
    ax.hist(np.clip(x, None, xmax - 1e-6), bins=bins, color=COL_HIST, ec="white", lw=0.25)
    ax.axvline(s["median"], color=C.COL_TEXT, lw=0.8)
    ax.axvline(s["x_trim"], color=COL_TRIM, lw=0.8, ls=(0, (3, 1.5)))
    ax.axvline(s["cap_u"], color=COL_S, lw=0.8, ls=(0, (1, 1.2)))
    ax.set_xlim(0, xmax)
    yl = ax.get_ylim()[1]
    ax.set_ylim(0, yl * 1.05)
    yl = ax.get_ylim()[1]
    ax.text(s["x_trim"] - 0.12, yl * 0.40, f"trim, $z$ = −1.645 ($x$ = {s['x_trim']:.2f})",
            ha="right", va="bottom", rotation=90, fontsize=5.6)
    ax.text(s["median"] + 0.12, yl * 0.97, f"median\n{s['median']:.2f}", ha="left", va="top", fontsize=5.8,
            linespacing=1.15)
    ax.text(s["cap_u"] + 0.15, yl * 0.55, f"cap $u$ = {s['cap_u']:.2f}\n(median + 2 × 1.4826 MAD)\n"
            f"{int((x >= s['cap_u']).sum())} genes at $s$ = 1", ha="left", va="top", fontsize=5.8, color=COL_S,
            linespacing=1.15)
    ax.set_xlabel("fold enrichment $x$ of the assigned peak")
    ax.set_ylabel("target genes")
    ax2 = ax.twinx()
    xx = np.linspace(0, xmax, 400)
    ax2.plot(xx, np.minimum(xx, s["cap_u"]) / s["cap_u"], color=COL_S, lw=1.0)
    ax2.set_ylim(0, 1.05)
    ax2.set_ylabel("normalized signal $s$", color=COL_S)
    ax2.spines["right"].set_visible(True)
    ax2.spines["right"].set_color(COL_S)
    ax2.tick_params(axis="y", colors=COL_S)
    z_axis(ax, s, "robust $z$ (AP2XII-8 peak file)")
    ax.set_title(f"AP2XII-8, peak-call $q$ = {Q}: {len(t):,} target genes from {n_peaks:,} peaks",
                 pad=17, fontsize=6.8, loc="left")


def panel_myb3(ax, axt, t, s, names, xmax=12.0):
    x = t.signal_value.to_numpy()
    bins = np.arange(1.0, xmax + 1e-9, 0.25)
    ax.hist(np.clip(x[~t.trimmed.to_numpy()], None, xmax - 1e-6), bins=bins, color=COL_HIST, ec="white", lw=0.25)
    ax.hist(x[t.trimmed.to_numpy()], bins=bins, color=COL_TRIM, ec="white", lw=0.25)
    ax.axvline(s["median"], color=C.COL_TEXT, lw=0.8)
    ax.axvline(s["x_trim"], color=COL_TRIM, lw=0.8, ls=(0, (3, 1.5)))
    ax.set_xlim(0, xmax)
    yl0 = ax.get_ylim()[1]
    ax.set_ylim(0, yl0 * 1.3)
    ax.text(s["x_trim"] - 0.12, yl0 * 1.18, f"trim\n$x$ = {s['x_trim']:.2f}", ha="right", va="center",
            fontsize=5.8, linespacing=1.15)
    ax.text(s["median"] + 0.12, yl0 * 1.18, f"median\n{s['median']:.2f}", ha="left", va="center", fontsize=5.8,
            linespacing=1.15)
    ax.set_xlabel("fold enrichment $x$ of the assigned peak")
    ax.set_ylabel("target genes")
    z_axis(ax, s, "robust $z$ (MYB3 peak file)")
    ax.set_title(f"MYB3, peak-call $q$ = {Q}: {len(t):,} target genes, {int(t.trimmed.sum())} trimmed at $c$ = 95",
                 pad=17, fontsize=6.8, loc="left")
    # table of the trimmed genes (right of the histogram)
    axt.axis("off")
    axt.set_xlim(0, 1)
    axt.set_ylim(0, 1)
    tr = t[t.trimmed].copy()
    tr["label"] = [C.gene_label(g, names) for g in tr.gene_id]
    tr = tr.sort_values(["edges_removed_by_trim", "signal_value"], ascending=[False, True])
    axt.text(0.0, 0.98, f"trimmed target genes\n($z$ ≤ −1.645): {len(tr)}", ha="left", va="top", fontsize=5.8,
             fontweight="bold", linespacing=1.15)
    cols = [(0.0, "left", "gene", lambda r: r.label), (0.77, "right", "$x$", lambda r: f"{r.signal_value:.2f}"),
            (1.0, "right", "$z$", lambda r: f"{r.z:.2f}".replace("-", "−"))]
    y0, dy = 0.80, 0.058
    for xc, ha, head, fn in cols:
        axt.text(xc, y0, head, ha=ha, va="bottom", fontsize=5.6, color=C.COL_MUTED)
        for i, r in enumerate(tr.itertuples()):
            axt.text(xc, y0 - 0.015 - i * dy, fn(r), ha=ha, va="top", fontsize=5.6)
    yb = y0 - 0.015 - len(tr) * dy - 0.04
    lost = tr[tr.edges_removed_by_trim > 0]
    axt.text(0.0, yb, f"edges removed by the trim at\nthe representative setting\n($c$ = 95 vs 100): "
             f"{int(tr.edges_removed_by_trim.sum())}, from\n{len(lost)} of the {len(tr)} genes (per gene\nin peak_gene_signal.csv)", ha="left", va="top",
             fontsize=5.6, color=C.COL_MUTED, linespacing=1.2)



def tables(d, n_peaks):
    rows, summ = [], []
    for f, (t, s) in d.items():
        r = t[["gene_id", "gene_name", "signal_value", "z", "s", "trimmed", "edges_removed_by_trim"]].copy()
        r.insert(0, "factor", f)
        r = r.rename(columns={"signal_value": "fold_enrichment_x", "z": "robust_z", "s": "normalized_signal_s"})
        rows.append(r)
        summ.append(dict(factor=f, peak_call_q=float(Q), target_genes=len(t),
                         peaks=n_peaks if f == "AP2XII-8" else np.nan,
                         median_x=s["median"], robust_sd_x=s["robust_sd"], cap_u=s["cap_u"],
                         trim_z=Z_TRIM, trim_x=s["x_trim"], genes_at_cap=int((t.signal_value >= s["cap_u"]).sum()),
                         genes_trimmed=int(t.trimmed.sum()), min_x=float(t.signal_value.min())))
    return dict(peak_gene_signal=pd.concat(rows).sort_values(["factor", "gene_id"]),
                peak_file_summary=pd.DataFrame(summ))



def figure(d, n_peaks):
    C.setup()
    names = C.gene_names()
    fig = plt.figure(figsize=(W, H))
    ax_a = fig.add_axes([0.02, 0.665, 0.96, 0.285])
    panel_assign(ax_a)
    ax_b = fig.add_axes([0.075, 0.08, 0.37, 0.45])
    panel_ap2(ax_b, *d["AP2XII-8"], n_peaks)
    ax_c = fig.add_axes([0.585, 0.08, 0.235, 0.45])
    ax_t = fig.add_axes([0.835, 0.08, 0.16, 0.45])
    panel_myb3(ax_c, ax_t, *d["MYB3"], names)
    C.letter(fig, 0.05, H - 0.04, "A", H, size=9.5, box=True)
    C.letter(fig, 0.05, 0.62 * H, "B", H, size=9.5, box=True)
    C.letter(fig, 3.80, 0.62 * H, "C", H, size=9.5, box=True)
    return fig
