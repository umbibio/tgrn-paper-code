"""Drawing functions of the condensed page of figure supp_scrna_qc (filter flow, feature space, mixture
model, outcome key, doublet scores).

Origin: planning/supp_first_drafts_2026-10-21/scripts/render_rerenders.py of the figure scripts of the
paper (see src/tgrn_paper/NOTICE). The page layout of 2026-10-25 (render_reused.build_scrna_qc, see
scrna_qc_reused.py) called these functions. Changes:
- Each s4_* function gets its tables as arguments, in place of the pd.read_csv() of the item tables
  in supp/. fig_scrna_qc.py gives them the values that the original read from these files.
- Only the functions of this figure are kept: Page, fmt, s4_funnel, s4_feature_space, OUTCOMES_C,
  s4_mixture, s4_doublets and outcome_key, with the constants that they use. setup() is not here
  (the page layout used its own setup, see scrna_qc_reused.py).
The drawing code is unchanged.
"""
from __future__ import annotations

import numpy as np

import scrna_qc_sm1qc_common as Q

MM = 1 / 25.4
FS = 5.5        # base type size (pt) on the condensed page
FS_S = 5.0      # smallest type
C_SING, C_DBL = "#a3a19b", "#eb6834"


class Page:
    """Figure with axes placed in mm from the top-left corner."""

    def __init__(self, plt, w, h):
        self.w, self.h = w, h
        self.fig = plt.figure(figsize=(w * MM, h * MM))

    def ax(self, x, y, w, h, **kw):
        return self.fig.add_axes([x / self.w, 1 - (y + h) / self.h, w / self.w, h / self.h], **kw)

    def text(self, x, y, s, **kw):
        kw.setdefault("va", "top")
        kw.setdefault("ha", "left")
        self.fig.text(x / self.w, 1 - y / self.h, s, **kw)


def fmt(x):
    return f"{int(round(x)):,}"


# ============================================================================================ S4
def s4_funnel(P, y0, df):
    """A: sm1_1, seven steps with the barcodes remaining in WT, AP2IX-5 and AP2X-7."""
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
    steps = [("raw", "Raw barcodes", "All barcodes of the\nraw count matrix"),
             ("gate", "Read gate", "$r_i > n_{\\min}$, $\\bar{m}_i < 1$\n($n_{\\min}$ = 50–3,000)"),
             ("score", "Quality score", "KDE of $(\\bar{c}_i, s_i, \\bar{b}_i/10)$,\n$q_i \\in [0, 1]$"),
             ("gmm", "Mixture model", "Cell component of\n$(\\log_{10} N_i, q_i)$, $N_i > 100$"),
             ("final", "Final cut", "$q_i > 0.9$"),
             ("doublet", "Doublet consensus", "Singlet in Scrublet\nand scDblFinder"),
             ("singlets", "Singlets", "Input of the\ncell-cycle clock")]
    Wf = P.w - 1.2
    ax = P.ax(0, y0, Wf, 27)
    ax.set_xlim(0, Wf)
    ax.set_ylim(27, 0)
    ax.axis("off")
    x0, gap, n = 17.0, 2.2, len(steps)
    bw = (Wf - x0 - gap * (n - 1)) / n
    bh = 10.2
    for i, (key, title, body) in enumerate(steps):
        x = x0 + i * (bw + gap)
        ec = Q.C_KEEP if key == "singlets" else (Q.C_MID if key == "doublet" else "#8a8984")
        fc = "#eef4fc" if key == "singlets" else ("#fdf0ea" if key == "doublet" else "#f4f3f0")
        ax.add_patch(FancyBboxPatch((x, 0.3), bw, bh, boxstyle="round,pad=0,rounding_size=1.2", fc=fc, ec=ec,
                                    lw=0.55))
        ax.text(x + bw / 2, 2.4, title, ha="center", va="center", fontsize=FS, fontweight="bold")
        ax.text(x + bw / 2, 6.6, body, ha="center", va="center", fontsize=FS_S, linespacing=1.25)
        if i < n - 1:
            ax.add_patch(FancyArrowPatch((x + bw + 0.2, 0.3 + bh / 2), (x + bw + gap - 0.2, 0.3 + bh / 2),
                                         arrowstyle="-|>", mutation_scale=4.5, lw=0.55, color="#555", shrinkA=0,
                                         shrinkB=0))
    ax.text(0.2, 13.4, "Barcodes remaining", ha="left", va="center", fontsize=FS, fontweight="bold")
    ax.plot([0.2, Wf], [14.9, 14.9], color="#bdbbb5", lw=0.45)
    prev_of = {"gate": "raw", "gmm": "gate", "final": "gmm", "singlets": "final"}
    for r, lib in enumerate(Q.LABELS):
        y = 17.3 + r * 3.55
        ax.text(0.2, y, lib, ha="left", va="center", fontsize=FS, fontweight="bold")
        d = df[df["library"] == lib].set_index("step")
        for i, (key, _, _) in enumerate(steps):
            xc = x0 + i * (bw + gap) + bw / 2
            if key == "score":
                ax.text(xc, y, "(no removal)", ha="center", va="center", fontsize=FS_S, color=Q.C_MUTED)
                continue
            if key == "doublet":
                rem = int(d.loc["final", "n_remaining"]) - int(d.loc["singlets", "n_remaining"])
                ax.text(xc, y, f"−{fmt(rem)} doublets", ha="center", va="center", fontsize=FS, color=Q.C_MID)
                continue
            nn = int(d.loc[key, "n_remaining"])
            col = Q.C_KEEP if key == "singlets" else Q.C_TEXT
            if key == "raw":
                ax.text(xc, y, fmt(nn), ha="center", va="center", fontsize=FS, color=col)
                continue
            pct = 100 * nn / int(d.loc[prev_of[key], "n_remaining"])
            pct_s = f"{pct:.2f}%" if key == "gate" else f"{pct:.1f}%"
            ax.text(xc, y, f"{fmt(nn)}", ha="right", va="center", fontsize=FS, color=col,
                    fontweight="bold" if key == "singlets" else "normal")
            ax.text(xc + 0.5, y, f"({pct_s})", ha="left", va="center", fontsize=FS_S, color=Q.C_MUTED)
    ax.text(Wf, 13.4, "percentages: share of the previous step (read gate: share of raw barcodes)",
            ha="right", va="center", fontsize=FS_S, color=Q.C_MUTED)
    return 27


def s4_feature_space(P, x0, y0, aw, ah, wt):
    """B: sm1_2 A, both soft-clip scatter plots of the gated WT barcodes, colored by q."""
    wt = wt.sort_values("qc_score")
    specs = [("std_clip_frac", r"SD of soft-clipped fraction $s_i$", (0.05, 0.215), [0.06, 0.1, 0.14, 0.18]),
             ("mean_base_qual", r"Mean base quality $\bar{b}_i$", (35.7, 36.36), [35.8, 36.0, 36.2])]
    sc = None
    xs = [x0, x0 + aw + 9.0]
    for c, (yk, yl, ylim, yt) in enumerate(specs):
        ax = P.ax(xs[c], y0, aw, ah)
        sc = ax.scatter(wt["mean_clip_frac"], wt[yk], c=wt["qc_score"], s=0.25, cmap="viridis", vmin=0, vmax=1,
                        linewidths=0, rasterized=True)
        ax.set_xlim(0, 0.25)
        ax.set_ylim(*ylim)
        ax.set_yticks(yt)
        ax.set_xticks([0, 0.1, 0.2])
        ax.set_xlabel(r"Mean soft-clipped fraction $\bar{c}_i$")
        ax.set_ylabel(yl)
        if c == 0:
            ax.annotate("cells", xy=(0.05, 0.116), xytext=(0.105, 0.08), fontsize=FS_S, ha="left", va="center",
                        arrowprops=dict(arrowstyle="-", lw=0.45, color=Q.C_TEXT))
            ax.annotate("background", xy=(0.14, 0.172), xytext=(0.105, 0.198), fontsize=FS_S, ha="left",
                        va="center", arrowprops=dict(arrowstyle="-", lw=0.45, color=Q.C_TEXT))
        else:
            ax.annotate("cells", xy=(0.055, 36.17), xytext=(0.09, 36.3), fontsize=FS_S, ha="left", va="center",
                        arrowprops=dict(arrowstyle="-", lw=0.45, color=Q.C_TEXT))
            ax.annotate("background", xy=(0.15, 36.08), xytext=(0.13, 35.8), fontsize=FS_S, ha="left",
                        va="center", arrowprops=dict(arrowstyle="-", lw=0.45, color=Q.C_TEXT))
    cax = P.ax(xs[1] + aw + 1.6, y0 + 2, 1.5, ah - 4)
    cb = P.fig.colorbar(sc, cax=cax, ticks=[0, 0.5, 1])
    cb.set_label(r"Quality score $q_i$", labelpad=1)
    cb.outline.set_linewidth(0.35)
    cb.ax.tick_params(width=0.35, length=1.5)
    cb.solids.set_rasterized(True)
    P.text(x0 - 7.0, y0 - 1.0, "WT, 20,272 gated barcodes", fontsize=FS, color=Q.C_MUTED, va="bottom")
    return xs[1] + aw + 1.6 + 1.5


OUTCOMES_C = [("background", Q.C_BG, 1), ("floor", Q.C_FLOOR, 4), ("candidate_below", Q.C_MID, 2),
              ("retained", Q.C_KEEP, 3)]


def s4_mixture(P, x0, y0, aw, ah, gap, bar, comp, summ):
    """C: sm1_3 A, q against log10 UMI with the two mixture components (2 SD) and the cuts."""
    from matplotlib.patches import Ellipse
    for c, lib in enumerate(Q.LABELS):
        ax = P.ax(x0 + c * (aw + gap), y0, aw, ah)
        g = bar[bar["library"] == lib]
        for key, col, z in OUTCOMES_C:
            d = g[g["outcome"] == key]
            if len(d):
                ax.scatter(d["log10_total_umi"], d["qc_score"], s=0.12 if key != "floor" else 0.25, c=col,
                           alpha=0.6 if key == "background" else 0.85, linewidths=0, rasterized=True, zorder=z)
        for _, r in comp[comp["library"] == lib].iterrows():
            ax.add_patch(Ellipse((r["mean_log10_umi"], r["mean_q"]), r["width_major"], r["height_minor"],
                                 angle=r["angle_deg"], fill=False, ec="#111111", lw=0.6, zorder=6,
                                 ls="-" if r["component"] == "cell" else (0, (3, 2))))
            ax.plot(r["mean_log10_umi"], r["mean_q"], marker="+", ms=3, mew=0.55, color="#111111", zorder=7)
        for yv in Q.Q_LINES:
            ax.axhline(yv, color=Q.C_THR, lw=0.45, ls=Q.LS_FINAL if yv == Q.Q_FINAL else Q.LS_AUX, zorder=5)
        ax.axvline(np.log10(Q.N_MIN), color=Q.C_THR, lw=0.45, ls=Q.LS_AUX, zorder=5)
        lo, hi = np.quantile(g["log10_total_umi"], [0.0005, 0.9995])
        ax.set_xlim(min(lo, 1.9) - 0.1, hi + 0.15)
        ax.set_ylim(-0.03, 1.06)
        ax.set_yticks([0, 0.5, 0.9])
        ax.set_xlabel(r"UMI count $\log_{10} N_i$")
        if c == 0:
            ax.set_ylabel(r"Quality score $q_i$")
        else:
            ax.tick_params(labelleft=False)
        s = summ[summ["library"] == lib].iloc[0]
        ax.set_title(lib, fontsize=FS, pad=1.5)
        ax.text(1.0, 1.01, f"{fmt(s['n_retained'])} of {fmt(s['n_candidates'])} ({s['pct_retained_of_candidates']:.1f}%)",
                transform=ax.transAxes, fontsize=FS_S, ha="right", va="bottom", color=Q.C_MUTED)
        if s["n_floor_removed"]:
            fl = g[g["outcome"] == "floor"]
            ax.annotate(f"{fmt(s['n_floor_removed'])} by $N_{{\\min}}$", xy=(fl["log10_total_umi"].median(), 0.8),
                        xytext=(1.62, 0.42), fontsize=FS_S, color=Q.C_FLOOR, ha="center", va="center", zorder=9,
                        bbox=dict(fc="white", ec="none", alpha=0.85, pad=0.4),
                        arrowprops=dict(arrowstyle="-", lw=0.45, color=Q.C_FLOOR))


def s4_doublets(P, x0, y0, w, ah, hist, summ):
    """F: sm1_4 B, Scrublet and scDblFinder scores of the q > 0.9 cells, stacked by call, log count axis."""
    tools = [("scrublet", "Scrublet"), ("scdblfinder", "scDblFinder")]
    gapx = 3.6
    aw = (w - 7.0 - gapx * 5) / 6
    k = 0
    for lib in Q.LABELS:
        s = summ[summ["library"] == lib].iloc[0]
        for tool, tl in tools:
            ax = P.ax(x0 + 7.0 + k * (aw + gapx), y0 + 5.4, aw, ah)
            bottom = None
            for lab, col in (("singlet", C_SING), ("doublet", C_DBL)):
                d = hist[(hist["library"] == lib) & (hist["tool"] == tool) & (hist["label"] == lab)]
                h = d["n_cells"].to_numpy()
                ax.bar(d["bin_left"], h, width=d["bin_right"] - d["bin_left"], bottom=bottom, align="edge",
                       color=col, lw=0)
                bottom = h if bottom is None else bottom + h
            ax.set_yscale("log")
            ax.set_ylim(0.7, bottom.max() * 500)
            ax.set_yticks([1, 100, 10000, 1000000])
            ax.set_yticklabels(["$10^0$", "$10^2$", "$10^4$", "$10^6$"] if k == 0 else [])
            ax.minorticks_off()
            ax.set_xlim(0, 1)
            ax.set_xticks([0, 0.5, 1])
            ax.set_xticklabels(["0", "0.5", "1"])
            nd, t = s[f"n_{tool}_doublets"], s[f"{tool}_threshold"]
            if nd > 0:
                ax.vlines(t, 0.7, bottom.max() * 2, color=Q.C_THR, lw=0.55, ls=Q.LS_FINAL)
                pct = 100 * nd / s["n_cells_q_gt_0p9"]
                txt = f"{fmt(nd)} ({'< 0.1' if pct < 0.1 else f'{pct:.1f}'}%), threshold {t:.2f}"
            else:
                txt = "no doublet called"
            ax.text(1.0, 0.99, txt, transform=ax.transAxes, fontsize=FS_S, ha="right", va="top", color=Q.C_MUTED)
            ax.set_xlabel(f"{tl} score")
            ax.set_title(lib, fontsize=FS_S, pad=0.8)
            if k == 0:
                ax.set_ylabel("Cells")
            k += 1
    from matplotlib.patches import Patch
    P.fig.legend(handles=[Patch(color=C_SING, lw=0, label="called singlet"),
                          Patch(color=C_DBL, lw=0, label="called doublet")],
                 loc="upper left", bbox_to_anchor=((x0 + 15.0) / P.w, 1 - (y0 + 0.1) / P.h), ncol=2, fontsize=FS_S,
                 handlelength=1.1, columnspacing=1.0, borderaxespad=0)
    return 5.4 + ah + 6.0


def outcome_key(P, x, y):
    from matplotlib.lines import Line2D
    hs = [Line2D([], [], marker="s", ls="", ms=3.2, color=Q.C_BG, label="background component (mixture model)"),
          Line2D([], [], marker="s", ls="", ms=3.2, color=Q.C_FLOOR, label="cell component, $\\leq N_{\\min}$ UMIs"),
          Line2D([], [], marker="s", ls="", ms=3.2, color=Q.C_MID, label="candidate cell, $q_i \\leq 0.9$"),
          Line2D([], [], marker="s", ls="", ms=3.2, color=Q.C_KEEP, label="retained, $q_i > 0.9$"),
          Line2D([], [], color="#111", lw=0.6, label="cell / background component, 2 SD"),
          Line2D([], [], color=Q.C_THR, lw=0.6, ls=Q.LS_FINAL, label="$q_i = 0.9$")]
    P.fig.legend(handles=hs, loc="upper left", bbox_to_anchor=(x / P.w, 1 - y / P.h), ncol=6, fontsize=FS_S,
                 handlelength=1.2, columnspacing=0.9, borderaxespad=0, handletextpad=0.3)
