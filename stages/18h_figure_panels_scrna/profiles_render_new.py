"""The panels A, B and C of supp_profiles, drawn for the page layout from stored tables.

Code from the figure scripts of the paper: profiles_atac_transfer(), profiles_one_gene() and
profiles_heatmaps() of planning/methods_supp_2026-10-25/scripts/render_new.py (see
src/tgrn_paper/NOTICE). The drawing code and the asserts are unchanged. The changes:

- The functions take their tables as arguments and return the figure. The stage writes the files.
  The original read the tables from the figure workspace. The stage reads the same values from
  data/ (fig_profiles.py): the label-table extracts and the profile tables of the worked example
  of data/supp_figures/supp_profiles/, and the scaled profile tables of data/profiles/.
- profiles_atac_transfer(): the windows with a count > 0 per multiome ATAC nucleus come from the
  extract atac_multiome_atac.csv.gz (extract_profiles.py counts them as the original did from X of
  RH_atacFromMulti_240223.WT.annotated.h5ad). It also returns the counts of the boxes. The unused
  imports (Rectangle, h5py) are removed.
- profiles_one_gene(): it also returns the vertical jitter of the per-cell points of row A.
- profiles_heatmaps(): it also returns, for each heatmap, the row labels, the peak column and the
  values in the order of the rows. The count of the promoter windows with an accessibility scaling
  term (A_in_terms, read from scaling_terms_accessibility.csv) is removed. The original only printed
  it. It does not change the drawing.
- Removed: register(), the source lists (the page layout records them) and the other panels of
  render_new.py.
"""
from __future__ import annotations

import numpy as np

from profiles_render_common import C_MUTED, C_THR, FS, FS_S, KD_LINE, PHASE_COL, Panel, fmt, mpl, phase_strip


def profiles_atac_transfer(ref, gex, atm, sca, w=174.0, h=58.0):
    """supp_profiles A: transfer of the WT clock to the scATAC cells through the WT multiome (RNA step, barcode
    copy, promoter gene-activity step) and the time-error filter. Drawn from the stored label tables of the
    recovered chain. The joint CCA/BBKNN embeddings are not stored.

    ref: the reference cells. gex: time_error of the multiome RNA nuclei. atm: n_features of the multiome
    ATAC nuclei (promoter windows with a count > 0). sca: cc_phase, time, time_error of the scATAC cells.
    Returns the figure and the counts of the boxes."""
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
    plt = mpl()
    n_feat = atm["n_features"].to_numpy()
    n_ref_qc = int((n_feat >= 5).sum())
    n_keep = int((sca["time_error"] < 0.25).sum())
    checks = dict(ref=len(ref), gex=len(gex), atac_multi=len(atm), atac_multi_qc=n_ref_qc, scatac=len(sca),
                  scatac_kept=n_keep, gex_kept=int((gex["time_error"] < 0.25).sum()))
    assert checks["scatac"] == 8925 and checks["scatac_kept"] == 3526, checks
    assert checks["atac_multi"] == 11678 and checks["atac_multi_qc"] == 11131, checks
    P = Panel(plt, w, h)
    ax = P.ax(0, 0, 104.0, h)
    ax.set_xlim(0, 104)
    ax.set_ylim(h, 0)
    ax.axis("off")
    boxes = [(1.0, 3.0, "WT scRNA-seq reference", f"earlier WT clock (RH_221220,\n{fmt(len(ref))} cells)"),
             (36.0, 3.0, "WT multiome, RNA", f"{fmt(len(gex))} nuclei"),
             (71.0, 3.0, "WT multiome, ATAC", f"{fmt(len(atm))} nuclei, labels copied\n({fmt(n_ref_qc)} after QC)"),
             (71.0, 31.0, "scATAC-seq", f"{fmt(len(sca))} cells, all labeled"),
             (36.0, 31.0, "Accessibility profiles", f"{fmt(n_keep)} cells with\ntime error < 0.25 h")]
    bw, bh = 31.0, 13.0
    for x, y, t, b in boxes:
        ax.add_patch(FancyBboxPatch((x, y), bw, bh, boxstyle="round,pad=0,rounding_size=1.2", fc="#f4f3f0",
                                    ec="#8a8984", lw=0.5))
        ax.text(x + bw / 2, y + 2.6, t, ha="center", va="center", fontsize=FS, fontweight="bold")
        ax.text(x + bw / 2, y + 8.2, b, ha="center", va="center", fontsize=FS_S, linespacing=1.2)

    def arrow(a, b):
        ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=5, lw=0.55, color="#555", shrinkA=0,
                                     shrinkB=0))
    arrow((32.2, 9.5), (35.8, 9.5))
    arrow((67.2, 9.5), (70.8, 9.5))
    arrow((86.5, 16.2), (86.5, 30.8))
    arrow((70.8, 37.5), (67.2, 37.5))
    ax.text(34.0, 18.0, "step 1, genes: CCA (30 components);\nBBKNN on 20 components,\n25 neighbors per batch",
            ha="left", va="top", fontsize=FS_S, linespacing=1.2, color=C_MUTED)
    ax.text(68.0, 0.8, "same nuclei: barcode map", ha="center", va="top", fontsize=FS_S, color=C_MUTED)
    ax.text(88.0, 18.5, "step 2, promoter\ngene activity\n(2 kb windows):\nCCA (30), BBKNN\n20 comp., 25 nb.",
            ha="left", va="top", fontsize=FS_S, linespacing=1.15, color=C_MUTED)
    ax.text(1.0, 48.0, "Each query cell takes phase by a connectivity-weighted vote and time by a weighted "
            "circular mean of\nits reference neighbors, with a time error. The joint embeddings "
            "are not stored and are not shown.", fontsize=FS_S, color=C_MUTED, va="top", linespacing=1.25)
    # time-error histograms
    bx = P.ax(112.0, 4.0, 26.0, h - 16.0)
    bins = np.logspace(-3, np.log10(2), 50)
    bx.hist(gex["time_error"].clip(1e-3, 2), bins=bins, histtype="step", color="#4d4d4d", lw=0.7,
            density=True, label=f"multiome RNA")
    bx.hist(sca["time_error"].clip(1e-3, 2), bins=bins, histtype="stepfilled", color="#9ecae1", ec=KD_LINE,
            lw=0.6, density=True, alpha=0.8, label=f"scATAC")
    bx.axvline(0.25, color=C_THR, lw=0.6, ls=(0, (3, 2)))
    bx.set_xscale("log")
    bx.set_xlabel("Time error (h)")
    bx.set_ylabel("Density (log bins)")
    bx.set_yticks([])
    bx.text(0.27, bx.get_ylim()[1] * 0.98, "0.25 h", color=C_THR, fontsize=FS_S, va="top")
    bx.legend(loc="upper right", fontsize=FS_S, handlelength=1.0, bbox_to_anchor=(1.04, 0.92), ncol=1,
              borderaxespad=0)
    P.text(112.0, h - 6.0, f"kept: RNA {fmt(checks['gex_kept'])} of {fmt(len(gex))};\nscATAC {fmt(n_keep)} of "
           f"{fmt(len(sca))}", fontsize=FS_S, color=C_MUTED, linespacing=1.2)
    # transferred time of the kept scATAC cells, by transferred phase
    cx = P.ax(147.0, 4.0, 25.5, h - 16.0)
    k = sca[sca["time_error"] < 0.25]
    b2 = np.linspace(0, 6, 25)
    bottom = np.zeros(len(b2) - 1)
    for ph in ["G1a", "G1b", "S", "M", "C"]:
        hh_ = np.histogram(k.loc[k["cc_phase"] == ph, "time"], bins=b2)[0]
        cx.bar(b2[:-1], hh_, width=0.25, bottom=bottom, align="edge", color=PHASE_COL[ph], lw=0)
        bottom += hh_
    cx.set_xlim(0, 6)
    cx.set_xticks([0, 2, 4, 6])
    cx.set_xlabel("Transferred time (h)", labelpad=0.5)
    cx.set_ylabel("Kept scATAC cells")
    for j, ph in enumerate(["G1a", "G1b", "S", "M", "C"]):
        cx.text(0.02 + j * 0.2, 1.015, ph, transform=cx.transAxes, fontsize=FS_S, fontweight="bold",
                color=PHASE_COL[ph], ha="left", va="bottom")
    P.text(147.0, h - 6.0, "colored by transferred phase", fontsize=FS_S, color=C_MUTED)
    return P.fig, checks


def profiles_one_gene(ec, ew, ep, ac, aw_, ap, es, asu, w=174.0, h=69.0):
    """supp_profiles B: AP2XII-9 from cells to its expression (E) and accessibility (A) profiles: normalized
    values, ALRA-imputed values, window means with the spline fitted on three tiled copies of the cycle (central
    copy kept), and the scaled profile F / max(2 sigma, m)."""
    plt = mpl()
    GREEN = "#2a8a6a"
    rows = [
        ("E: mRNA, WT scRNA-seq", ec["time_h"], ec["expr_lognorm"], ec["expr_imputed_level"], ew["time_h"],
         ew["expr_imputed_level"], ep["time_h"], ep["fit_imputed_level"], ew["expr_scaled"], ep["scaled"],
         r"ln(1 + CP10k)"),
        ("A: promoter, scATAC-seq", ac["time_h"], ac["y_level"], ac["yhat_level"], aw_["time_h"], aw_["ybar_level"],
         ap["time_h"], ap["fit_level"], aw_["ybar_scaled"], ap["scaled"], r"ln(1 + CP10k)")]
    P = Panel(plt, w, h)
    xs = [10.0, 50.0, 90.0, 141.0]
    ws = [34.0, 34.0, 45.0, 31.0]
    heads = ["1  Normalized, per cell", "2  ALRA-imputed, per cell", "3  Window means, spline on 3 copies",
             "4  Scaled: $F_g(t)\\,/\\max(2\\sigma_g, m_g)$"]
    rng = np.random.default_rng(0)
    jitters = []
    for r, (lab, tc, y0, y1, tw, yw, tp, yp, ysw, ysp, ylab) in enumerate(rows):
        ytop = 7.5 + r * 29.0
        ah = 20.0
        P.text(0.5, ytop - 1.2, lab, fontsize=FS, fontweight="bold", va="bottom")
        jit = rng.uniform(-0.03, 0.03, len(y0)) if r == 1 else 0
        jitters.append(jit)
        for c in range(4):
            ax = P.ax(xs[c], ytop + 1.0, ws[c], ah)
            if r == 0:
                P.text(xs[c], 0.6, heads[c], fontsize=FS_S + 0.5, fontweight="bold")
            if c in (0, 1):
                yy = y0 if c == 0 else y1
                ax.scatter(tc, np.asarray(yy) + jit, s=0.4, c="#9a9893", lw=0, rasterized=True, alpha=0.6)
                ax.set_xlim(0, 6)
                ax.set_ylim(-0.15, 3.1)
                ax.set_ylabel(ylab if c == 0 else "")
            elif c == 2:
                for k in (-1, 0, 1):
                    al = 1.0 if k == 0 else 0.35
                    ax.plot(tw + 6 * k, yw, "o", ms=1.0, color="#111", alpha=al, mew=0)
                    ax.plot(tp + 6 * k, yp, color=GREEN, lw=0.9, alpha=al)
                ax.axvspan(0, 6, color="#eeeeee", zorder=0, lw=0)
                ax.set_xlim(-6, 12)
                ax.set_xticks([-6, 0, 6, 12])
                ax.set_ylim(-0.15, 2.6)
                ax.text(3.0, 2.5, "central copy kept", fontsize=FS_S, ha="center", va="top", color=C_MUTED)
            else:
                ax.plot(tw, ysw, "o", ms=1.0, color="#111", mew=0)
                ax.plot(tp, ysp, color=GREEN, lw=0.9)
                ax.axhline(1, color="#555", lw=0.4, ls=(0, (1, 1.2)))
                ax.set_xlim(0, 6)
                ax.set_ylim(-0.08, 1.12)
                ax.set_yticks([0, 0.5, 1])
            if c != 2:
                ax.set_xticks([0, 2, 4, 6])
            if r == 1:
                ax.set_xlabel("Time (h)")
        # row notes
        if r == 0:
            note = (f"$\\sigma_g$ = {es['sigma_g']:.2f}, $m_g$ = {es['m_g']:.2f}: divisor $m_g$; peak "
                    f"{es['peak_time_h']:.2f} h")
        else:
            note = (f"{fmt(asu['n_cells'])} cells; $\\sigma_g$ = {asu['sigma_g']:.2f}, $m_g$ = {asu['m_g']:.2f}: "
                    f"divisor $m_g$; minimum {asu['scaled_min']:.2f}")
        P.text(50.0, ytop - 1.2, note, fontsize=FS_S, color=C_MUTED, va="bottom", ha="left")
    P.text(10.0, h - 4.6, "AP2XII-9 (TGME49_251740). Per-cell values gray, window means black, fit green; "
           "values on the ln(1 + CP10k) scale (unit-variance values × $s_g$).\nPromoter window: 2 kb centered on "
           "the annotated 5′ gene boundary. Copies outside 0–6 h drawn light.", fontsize=FS_S, color=C_MUTED,
           linespacing=1.3)
    return P.fig, jitters


def profiles_heatmaps(E, A, te, w=174.0, h=60.0):
    """supp_profiles C: scaled E and A profiles of all fitted genes / promoter windows, ordered by peak time."""
    plt = mpl()
    e_in = E.index.isin(te)
    a_nonflat = (A.max(axis=1) - A.min(axis=1)) > 1e-9
    E2 = E[e_in]
    A2 = A[a_nonflat]
    info = dict(E_rows=len(E), E_fitted=int(e_in.sum()), E_nonflat=int(((E.max(axis=1) - E.min(axis=1)) > 1e-9).sum()),
                A_rows=len(A), A_nonflat=int(a_nonflat.sum()))
    P = Panel(plt, w, h)
    aw, ah = 66.0, h - 15.0
    xs = [12.0, 12.0 + aw + 8.0]
    t = E.columns.astype(float).to_numpy()
    heat = []
    for k, (M, lab, n) in enumerate(((E2, "E: mRNA expression", len(E2)), (A2, "A: promoter accessibility",
                                                                             len(A2)))):
        X = M.to_numpy()[:, :-1]                       # drop 6 h (repeats 0 h)
        order = np.argsort(np.argmax(X, axis=1), kind="stable")
        heat.append((M.index[order], np.argmax(X, axis=1)[order], X[order]))
        ax = P.ax(xs[k], 6.0, aw, ah)
        im = ax.imshow(X[order], aspect="auto", cmap="viridis", vmin=0, vmax=1, interpolation="antialiased", interpolation_stage="rgba",
                       extent=[0, 6, len(X), 0], rasterized=True)
        ax.set_yticks([])
        ax.set_xticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_title(lab, fontsize=FS, pad=1.5)
        ax.set_ylabel(f"{fmt(n)} " + ("genes" if k == 0 else "promoter windows") + ", by peak time", labelpad=2)
        sa = P.ax(xs[k], 6.0 + ah + 0.4, aw, 1.6)
        sa.set_xlim(0, 6)
        sa.set_ylim(0, 1)
        phase_strip(sa, 0, 1, labels=True, fs=5)
        sa.set_yticks([])
        sa.set_xticks(range(7))
        sa.tick_params(axis="x", labelsize=5, length=1.5)
        for sp in sa.spines.values():
            sp.set_visible(False)
        P.text(xs[k] + aw / 2, h - 3.2, "Time (h)", fontsize=FS_S, ha="center")
    cax = P.ax(xs[1] + aw + 2.5, 14.0, 1.4, 26.0)
    cb = P.fig.colorbar(im, cax=cax, ticks=[0, 0.5, 1])
    cb.set_label("Scaled profile", fontsize=FS_S, labelpad=1)
    cb.ax.tick_params(labelsize=5, width=0.4, length=1.5)
    cb.outline.set_linewidth(0.4)
    cb.solids.set_rasterized(True)
    return P.fig, info, heat

