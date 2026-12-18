"""Panels drawn for the page layout of the Supplementary Methods figures, from stored tables.

Code from the figure scripts of the paper: planning/methods_supp_2026-10-25/scripts/render_new.py
(see src/tgrn_paper/NOTICE). Four functions are kept: windowde_deg_counts (time-course DEGs per
factor and window), windowde_de_gate (the DE gate of the edge rule in one window), cutrun_library_qc
(QC of the CUT&RUN libraries) and cutrun_edges_2x2 (DE gate against CUT&RUN gate in one window). The
drawing code is unchanged. Each function now takes its data as arguments (run.py makes them from
the stage outputs and data/) and returns the figure. The original read the tables of other figure
builds and wrote the PDF.
"""
from __future__ import annotations

import numpy as np

from render_common import (ACT, ACT_T, C_GRAY, C_MUTED, FS, FS_S, REP, REP_T, Panel, fmt, mpl,
                           phase_strip)


def windowde_deg_counts(wc, w=174.0, h=64.0):
    """supp_window_de C: time-course DEGs (FDR < 0.05, |Qbar| > 1, detection > 0.05) per factor and window,
    down in the KD (blue) and up (red)."""
    from matplotlib.colors import LinearSegmentedColormap
    plt = mpl()
    order = list(dict.fromkeys(wc["factor"]))           # Fig 1B row order, as stored
    centers = np.sort(wc["window_center_h"].unique())
    P = Panel(plt, w, h)
    vmax = max(wc["n_deg_down"].max(), wc["n_deg_up"].max())
    cms = {"down": LinearSegmentedColormap.from_list("d", ["#ffffff", ACT_T, ACT, "#08306b"]),
           "up": LinearSegmentedColormap.from_list("u", ["#ffffff", REP_T, REP, "#67000d"])}
    aw = 66.0
    xs = [16.0, 16.0 + aw + 6.0]
    ims = []
    for k, (col, lab) in enumerate((("n_deg_down", "down"), ("n_deg_up", "up"))):
        M = wc.pivot(index="factor", columns="window_center_h", values=col).loc[order, centers].to_numpy()
        ax = P.ax(xs[k], 6.0, aw, h - 17.0)
        im = ax.imshow(M, aspect="auto", cmap=cms[lab], vmin=0, vmax=vmax, interpolation="nearest",
                       extent=[-0.125, 5.875, len(order), 0])
        ims.append(im)
        ax.set_yticks(np.arange(len(order)) + 0.5)
        ax.set_yticklabels(order if k == 0 else [], fontsize=5)
        ax.set_xticks([])
        ax.set_xlim(-0.125, 5.875)
        for s in ax.spines.values():
            s.set_visible(False)
        ax.set_title(f"DEGs {lab} in the KD", fontsize=FS, pad=1.5, color=ACT if lab == "down" else REP)
        sa = P.ax(xs[k], h - 10.7, aw, 1.6)
        sa.set_xlim(-0.125, 5.875)
        sa.set_ylim(0, 1)
        phase_strip(sa, 0, 1, labels=True, fs=5)
        sa.set_yticks([])
        sa.set_xticks(range(7))
        sa.tick_params(axis="x", labelsize=5, length=1.5)
        for sp in sa.spines.values():
            sp.set_visible(False)
        P.text(xs[k] + aw / 2, h - 4.0, "Window center (h)", fontsize=FS_S, ha="center")
    for k in range(2):
        cax = P.ax(xs[1] + aw + 3.0 + k * 9.0, 10.0, 1.4, 24.0)
        cb = P.fig.colorbar(ims[k], cax=cax)
        cb.ax.tick_params(labelsize=5, width=0.4, length=1.5)
        cb.outline.set_linewidth(0.4)
        cb.set_label("DEGs " + ("down" if k == 0 else "up"), fontsize=FS_S, labelpad=1)
    P.text(xs[0], 0.4, "Time-course DEGs per factor and window: FDR < 0.05, |$\\bar{Q}$| > 1, detection > 0.05 "
           f"(21 factors × 24 windows; per-window range {wc[['n_deg_up', 'n_deg_down']].sum(axis=1).min():,}–"
           f"{wc[['n_deg_up', 'n_deg_down']].sum(axis=1).max():,})", fontsize=FS_S, color=C_MUTED)
    P.text(xs[1] + aw + 2.0, 38.0, "Rows in the\nFig. 1B order", fontsize=FS_S, color=C_MUTED, linespacing=1.15)
    return P.fig


def windowde_de_gate(g, tab, w=174.0, h=55.0):
    """supp_window_de D: the network DE gate in one window (AP2XII-8, 150-210 min) at the representative setting:
    FDR <= 0.05, |Qbar| >= L (0.25), detection pi >= P (0.05)."""
    plt = mpl()
    g = g[g["window_span"] == "150–210 min"].copy()
    assert len(g) == tab["tested"] and int(g["de_gate"].sum()) == tab["de"], (len(g), g["de_gate"].sum())
    L, Pf, F = tab["effect_size_floor_L"], tab["detection_floor_P"], 0.05
    g["mlogp"] = -np.log10(g["fdr"].clip(lower=1e-30))
    fdr_ok = g["fdr"] <= F
    lfc_ok = g["qbar"].abs() >= L
    pi_ok = g["detection_fraction_pi"] >= Pf
    P = Panel(plt, w, h)
    # (i) volcano with L and the FDR line; failing pi drawn as open circles
    ax = P.ax(10.0, 4.0, 62.0, h - 19.0)
    rest = g[~g["de_gate"]]
    passed = g[g["de_gate"]]
    ax.scatter(rest.loc[pi_ok[rest.index], "qbar"], rest.loc[pi_ok[rest.index], "mlogp"], s=1.2, c=C_GRAY, lw=0,
               rasterized=True)
    nopi = g[~pi_ok]
    ax.scatter(nopi["qbar"], nopi["mlogp"], s=3.0, facecolors="none", edgecolors="#555", lw=0.35, rasterized=True)
    ax.scatter(passed["qbar"], passed["mlogp"], s=1.6, c=np.where(passed["qbar"] < 0, ACT, REP), lw=0,
               rasterized=True)
    ax.axhline(-np.log10(F), color="#111", lw=0.5, ls=(0, (3, 2)))
    for v in (-L, L):
        ax.axvline(v, color="#111", lw=0.5, ls=(0, (1, 1.2)))
    xm = np.ceil(g["qbar"].abs().quantile(0.999))
    ax.set_xlim(-xm, xm)
    ym = np.ceil(g["mlogp"].max() * 1.05)
    ax.set_ylim(0, ym)
    ax.set_xlabel(r"Pooled log$_2$ FC $\bar{Q}$ (KD vs WT)")
    ax.set_ylabel(r"$-\log_{10}$ FDR")
    ax.text(L, ym * 0.995, f" $L$ = {L:g}", fontsize=FS_S, va="top", ha="left")
    ax.text(xm * 0.98, -np.log10(F), "FDR = 0.05", fontsize=FS_S, va="bottom", ha="right")
    ax.text(-xm * 0.97, ym * 0.97, f"down in KD\n{int((passed['qbar'] < 0).sum())}", color=ACT, fontsize=FS_S,
            va="top", linespacing=1.1)
    ax.text(xm * 0.97, ym * 0.97, f"up in KD\n{int((passed['qbar'] > 0).sum())}", color=REP, fontsize=FS_S,
            va="top", ha="right", linespacing=1.1)
    ax.set_title(f"AP2XII-8, window {tab['window_span']}: {fmt(tab['tested'])} genes tested", fontsize=FS, pad=1.5)
    # (ii) detection pi of the genes that pass FDR and L
    bx = P.ax(84.0, 4.0, 40.0, h - 19.0)
    s = g[fdr_ok & lfc_ok]
    bins = np.linspace(0, 1, 51)
    bx.hist(s.loc[s["detection_fraction_pi"] >= Pf, "detection_fraction_pi"], bins=bins, color="#8f8d88", lw=0)
    bx.hist(s.loc[s["detection_fraction_pi"] < Pf, "detection_fraction_pi"], bins=bins, color="white",
            ec="#555", lw=0.4)
    bx.axvline(Pf, color="#111", lw=0.5, ls=(0, (1, 1.2)))
    bx.set_xlim(0, 1)
    bx.set_xlabel(r"Detection $\pi = \max(\pi_{\mathrm{KD}}, \pi_{\mathrm{WT}})$")
    bx.set_ylabel("Genes (FDR and $L$ passed)")
    bx.text(Pf + 0.02, bx.get_ylim()[1] * 0.97, f"$P$ = {Pf:g}: {int((s['detection_fraction_pi'] < Pf).sum())} "
            "genes below", fontsize=FS_S, va="top")
    # (iii) the gate as a funnel of counts
    cx = 132.0
    n0 = len(g)
    n1 = int(fdr_ok.sum())
    n2 = int((fdr_ok & lfc_ok).sum())
    n3 = int((fdr_ok & lfc_ok & pi_ok).sum())
    assert n3 == tab["de"]
    rows = [("tested", n0), ("FDR ≤ 0.05", n1), (f"and |$\\bar{{Q}}$| ≥ $L$ = {L:g}", n2),
            (f"and $\\pi$ ≥ $P$ = {Pf:g}", n3)]
    P.text(cx, 4.5, "DE gate of the edge rule", fontsize=FS, fontweight="bold")
    for i, (lab, n) in enumerate(rows):
        y = 10.5 + i * 7.6
        bwid = 38.0 * n / n0
        P.fig.patches.append(__import__("matplotlib").patches.Rectangle(
            (cx / w, 1 - (y + 3.4) / h), bwid / w, 2.6 / h, transform=P.fig.transFigure, figure=P.fig,
            fc="#8f8d88" if i < 3 else "#4d4d4d", ec="none"))
        P.text(cx, y + 0.2, f"{lab}: {fmt(n)}", fontsize=FS_S, va="bottom")
    P.text(cx, 10.5 + 4 * 7.6 - 0.6, f"{int((passed['qbar'] < 0).sum())} down, {int((passed['qbar'] > 0).sum())} up "
           "(|$t$| ≥ 2 never binds)", fontsize=FS_S, color=C_MUTED)
    P.text(10.0, h - 4.6, "Blue and red, passing the gate (down and up in the KD); gray, failing it; open circles, "
           "below the detection floor $P$; $-\\log_{10}$ FDR capped at 30.", fontsize=FS_S, color=C_MUTED)
    P.text(10.0, h - 1.8, "Floors at the representative setting ($q$ = 0.075, $L$ = 0.25, $P$ = 0.05, $c$ = 95). "
           "This edge-rule gate is not the time-course DEG definition of panel C (FDR < 0.05, |$\\bar{Q}$| > 1, "
           "detection > 0.05).", fontsize=FS_S, color=C_MUTED)
    return P.fig


def cutrun_library_qc(d, net, w=174.0, h=51.0):
    """supp_cutrun_edges A: per CUT&RUN library at peak-call q = 0.075 against IgG: unique fragments, FRiP,
    SNR ratio (target/control density) and called peaks; the library used in the networks marked."""
    plt = mpl()
    order = net.sort_values("Q0075_Called_Peaks", ascending=False).index.tolist()
    xpos = {f: i for i, f in enumerate(order)}
    P = Panel(plt, w, h)
    mets = [("frag", "Unique fragments", True), ("frip", "FRiP", False), ("snr", "SNR ratio\n(target / IgG)", False),
            ("peaks", "Peaks vs IgG", True)]
    rh, gap, y0 = 7.8, 1.2, 5.2
    for k, (col, lab, log) in enumerate(mets):
        ax = P.ax(24.0, y0 + k * (rh + gap), w - 31.0, rh)
        for f in order:
            g = d[d["factor"] == f]
            x = xpos[f]
            for _, r in g.iterrows():
                v = r[col]
                if log and v <= 0:
                    v = 0.8
                if r["kind"] == "chosen":
                    ax.plot(x, v, "o", ms=2.8, mfc="#111", mec="#111", mew=0, zorder=4)
                elif r["cand"]:
                    ax.plot(x + 0.18, v, "o", ms=2.6, mfc="white", mec="#555", mew=0.5, zorder=3)
                else:
                    ax.plot(x + 0.18, v, "x", ms=2.4, mec="#8f8d88", mew=0.6, zorder=2)
        if log:
            ax.set_yscale("log")
            from matplotlib.ticker import FixedLocator, FuncFormatter
            dec = [1e1, 1e3, 1e5, 1e7] if col == "peaks" else [1e5, 1e6, 1e7]
            ax.yaxis.set_major_locator(FixedLocator(dec))
            ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: {1e1: "10", 1e3: "1,000", 1e5: "100k",
                                                                     1e6: "1M", 1e7: "10M"}.get(v, "")))
        if col == "frag":
            ax.axhline(772541, color=C_MUTED, lw=0.4, ls=(0, (2, 1.5)))
            ax.text(len(order) - 0.45, 772541, " IgG", fontsize=FS_S, color=C_MUTED, va="center", ha="left")
        ax.set_xlim(-0.6, len(order) - 0.4)
        lo, hi = ax.get_ylim()
        if log:
            ax.set_ylim(lo / 1.6, hi * 1.6)
        else:
            ax.set_ylim(lo - 0.06 * (hi - lo), hi + 0.06 * (hi - lo))
        ax.set_xticks(range(len(order)))
        ax.set_xticklabels(order if k == len(mets) - 1 else [], rotation=90, fontsize=5)
        ax.tick_params(axis="y", labelsize=5)
        ax.minorticks_off()
        ax.grid(axis="x", color="#eeeeee", lw=0.4)
        ax.set_axisbelow(True)
        P.text(0.5, y0 + k * (rh + gap) + rh / 2, lab, fontsize=FS_S, va="center", linespacing=1.1)
    # key (top strip)
    from matplotlib.lines import Line2D
    hs = [Line2D([], [], marker="o", ls="", ms=2.8, mfc="#111", mec="#111", label="library used in the networks"),
          Line2D([], [], marker="o", ls="", ms=2.6, mfc="white", mec="#555", mew=0.5, label="other candidate library"),
          Line2D([], [], marker="x", ls="", ms=2.4, mec="#8f8d88", mew=0.6,
                 label="not a candidate (CUT&Tag, IgG1 control or extracellular)")]
    P.fig.legend(handles=hs, loc="upper left", bbox_to_anchor=(24.0 / w, 1 - 0.3 / h), fontsize=FS_S, ncol=3,
                 handlelength=0.8, handletextpad=0.3, columnspacing=1.6, borderaxespad=0)
    P.text(w - 1.0, 0.9, "peaks called at q = 0.075 against IgG; factors by peaks", fontsize=FS_S, color=C_MUTED,
           ha="right")
    return P.fig


def cutrun_edges_2x2(c, w=174.0, h=35.0):
    """supp_cutrun_edges E: AP2XII-8, window 150-210 min, DE gate x CUT&RUN gate at the representative setting
    (sm6_3 A redrawn compactly from its stored table example_window_2x2.csv; window wording updated)."""
    from matplotlib.patches import Rectangle
    plt = mpl()
    P = Panel(plt, w, h)
    ax = P.ax(0, 0, w, h)
    ax.set_xlim(0, w)
    ax.set_ylim(h, 0)
    ax.axis("off")
    ax.text(4.5, 0.6, f"AP2XII-8, window {c['window_span']} (center {c['window_center_h']:.2f} h): "
            f"{fmt(c['tested'])} genes tested", fontsize=FS, fontweight="bold", va="top")
    x0, cw, ch, yt = 22.0, 33.0, 12.0, 9.5
    g = 1.0
    yb = yt + ch + g
    ax.text(x0 + cw / 2, yt - 0.6, f"passes DE gate  {fmt(c['de'])}", ha="center", va="bottom", fontsize=FS_S)
    ax.text(x0 + cw * 1.5 + g, yt - 0.6, f"fails DE gate  {fmt(c['not_de'])}", ha="center", va="bottom",
            fontsize=FS_S)
    ax.text(x0 - 1.0, yt + ch / 2, f"bound\n{fmt(c['bound'])}", ha="right", va="center", fontsize=FS_S,
            linespacing=1.15)
    ax.text(x0 - 1.0, yb + ch / 2, f"not bound\n{fmt(c['not_bound'])}", ha="right", va="center", fontsize=FS_S,
            linespacing=1.15)
    ax.add_patch(Rectangle((x0, yt), cw, ch, fc="white", ec="#111", lw=0.9))
    for (xx, yy, fc) in ((x0 + cw + g, yt, "#f1f2f3"), (x0, yb, "#f1f2f3"), (x0 + cw + g, yb, "#f7f8f8")):
        ax.add_patch(Rectangle((xx, yy), cw, ch, fc=fc, ec="none"))
    ax.text(x0 + cw / 2, yt + 2.6, f"{fmt(c['edges'])} edges", ha="center", va="center", fontsize=6.5,
            fontweight="bold")
    fp = c["edges_positive"] / c["edges"]
    bx, bw_, by = x0 + 2.0, cw - 4.0, yt + 5.0
    ax.add_patch(Rectangle((bx, by), bw_ * fp, 2.0, fc=ACT, ec="none"))
    ax.add_patch(Rectangle((bx + bw_ * fp, by), bw_ * (1 - fp), 2.0, fc=REP, ec="none"))
    ax.text(bx, by + 2.6, f"{c['edges_positive']} positive", ha="left", va="top", fontsize=FS_S, color=ACT)
    ax.text(bx + bw_, by + 2.6, f"{c['edges_negative']} negative", ha="right", va="top", fontsize=FS_S, color=REP)
    for xx, yy, n, lab in ((x0 + cw + g, yt, c["bound_no_response"], "bound, no response"),
                           (x0, yb, c["de_only"], "DE only (candidate indirect)"),
                           (x0 + cw + g, yb, c["neither"], "neither")):
        ax.text(xx + cw / 2, yy + 4.2, fmt(n), ha="center", va="center", fontsize=6.5, fontweight="bold")
        ax.text(xx + cw / 2, yy + 8.4, lab, ha="center", va="center", fontsize=FS_S, color=C_MUTED)
    xn = x0 + 2 * cw + g + 6.0
    ax.text(xn, yt, "Edge: bound and passes the DE gate; sign from the\nknockdown response (positive = activation, "
            "down in the\nknockdown; negative = repression, up in the knockdown).\n\n"
            f"Representative setting: $q$ = {c['peak_call_q']}, $L$ = {c['effect_size_floor_L']:g}, "
            f"$P$ = {c['detection_floor_P']:g}, $c$ = {int(c['low_signal_trim_c'])}.\n"
            f"Bound: AP2XII-8 peak (q = {c['peak_call_q']}) in the 2 kb window centered\non the annotated 5′ gene "
            f"boundary, passing the trim\n({fmt(c['bound_genes'])} bound genes, {fmt(c['bound'])} of them tested "
            "here).", fontsize=FS_S, color=C_MUTED, va="top", linespacing=1.3)
    return P.fig
