"""Panels of the Supplementary Methods figures supp_annotator (D, E) and supp_regulator_similarity
(A, B, C), drawn from stored tables.

Code from the figure scripts of the paper: planning/methods_supp_2026-10-25/scripts/render_new.py
(see src/tgrn_paper/NOTICE). Five functions are kept: annot_composition, annot_tightness,
regsim_closeness, regsim_null and regsim_example. The drawing code and the checks are unchanged. Each
function now takes its tables as arguments (the panel module reads them from data/) and returns the
figure. The original read the tables itself and wrote the PDF to _build/.
"""
from __future__ import annotations

import numpy as np

from supp_render_common import C_MUTED, C_TEXT, C_THR, FS, FS_S, Panel, fmt, mpl, phase_strip


# ================================================================================================ supp_annotator
def annot_composition(comp, summ, w=78.0, h=56.0):
    """supp_annotator D: composition of one community (rea101, REA geometry) with its unresolved member; no REA
    community has unavailable members."""
    plt = mpl()
    rea = summ[summ["geometry"] == "REA"]
    assert int(rea["n_unavailable"].sum()) == 0
    cid = "ml101"
    s = rea[rea["community_id"] == cid].iloc[0]
    c = comp[(comp["geometry"] == "REA") & (comp["community_id"] == cid)].sort_values("composition_rank")
    n = int(s["n_members_analysis"])
    P = Panel(plt, w, h)
    ax = P.ax(33.0, 5.0, w - 36.0, h - 19.0)
    labels = list(c["set_name"]) + ["unresolved members", "unavailable members"]
    vals = list(c["fractional_gene_equivalents"]) + [s["n_unresolved"], s["n_unavailable"]]
    ns = list(c["namespace"]) + ["", ""]
    colmap = {"cellular_component": "#1b7a5a", "molecular_function": "#6a51a3", "biological_process": "#8c6d31"}
    cols = [colmap.get(x, "#bdbdbd") for x in ns]
    y = np.arange(len(labels))
    ax.barh(y, np.array(vals) / n * 100, color=cols, height=0.7, lw=0)
    ax.set_yticks(y)
    ax.set_yticklabels([l if len(l) <= 30 else l[:28].rstrip() + "…" for l in labels], fontsize=5)
    ax.invert_yaxis()
    ax.set_xlabel("Share of the members (%)")
    for yi, v in zip(y, vals):
        ax.text(v / n * 100 + 0.8, yi, f"{v:.2f}".rstrip("0").rstrip(".") if v else "0", va="center", fontsize=5)
    ax.set_xlim(0, 45)
    ax.set_xticks([0, 10, 20, 30, 40])
    ax.set_title(f"Community rea101: {n} members, {int(s['n_resolved'])} resolved", fontsize=FS, pad=1.5)
    P.text(1.0, h - 6.2, "Value: gene equivalents (each resolved gene counts 1, split over its calls); bars as a "
           "share\nof all members, unresolved included. Colors: GO namespace of the term.", fontsize=FS_S,
           color=C_MUTED, linespacing=1.25)
    for i, (k, v) in enumerate(colmap.items()):
        ax.text(0.97, 0.42 - i * 0.075, k.replace("_", " "), fontsize=5, color=v, transform=ax.transAxes,
                ha="right")
    return P.fig


def annot_tightness(draws, obs, allc, w=94.0, h=56.0):
    """supp_annotator E: tightness of the rhoptry community (rea002) against its 1,000-draw matched null, and the
    observed tightness of all 108 communities against their matched-null means."""
    plt = mpl()
    P = Panel(plt, w, h)
    ax = P.ax(9.0, 8.0, 34.0, h - 18.0)
    ax.hist(draws["tightness"], bins=30, color="#bdbdbd", lw=0)
    ax.axvline(draws["tightness"].mean(), color="#111", lw=0.5, ls=(0, (3, 2)))
    ax.set_xlabel("Tightness $T_C$ of matched sets")
    ax.set_ylabel("Matched random sets")
    ax.set_title("rea002 (rhoptry, ROP65)", fontsize=FS, pad=1.5)
    ax.text(0.98, 0.97, f"null {obs['null_mean']:.3f}\n± {obs['null_sd']:.4f}\n(1,000 draws)\n\n"
            f"$z$ = {obs['null_z']:.1f}\n" r"$p_C$ = 1/1,001",
            transform=ax.transAxes, ha="right", va="top", fontsize=FS_S, linespacing=1.15)
    ax.annotate("", xy=(1.0, 0.30), xytext=(0.80, 0.30), xycoords="axes fraction",
                arrowprops=dict(arrowstyle="-|>", color="#111", lw=0.6, mutation_scale=5))
    ax.text(0.99, 0.33, f"observed\n{obs['raw_tightness']:.3f},\noff scale", transform=ax.transAxes, fontsize=5,
            ha="right", va="bottom", linespacing=1.1)
    bx = P.ax(55.0, 8.0, 36.0, h - 18.0)
    sig = allc["p_plus1"] < 0.05
    bx.errorbar(allc["null_mean"], allc["raw_tightness"], xerr=allc["null_sd"], fmt="none", ecolor="#cccccc",
                elinewidth=0.4, zorder=1)
    bx.scatter(allc.loc[sig, "null_mean"], allc.loc[sig, "raw_tightness"], s=5, c="#4d4d4d", lw=0, zorder=3,
               label=f"$p_C$ < 0.05 ({int(sig.sum())})")
    bx.scatter(allc.loc[~sig, "null_mean"], allc.loc[~sig, "raw_tightness"], s=5, facecolors="white",
               edgecolors="#4d4d4d", lw=0.5, zorder=3, label=f"$p_C$ ≥ 0.05 ({int((~sig).sum())})")
    r2 = allc[allc["community"] == "rea002"].iloc[0]
    bx.scatter([r2["null_mean"]], [r2["raw_tightness"]], s=22, facecolors="none", edgecolors="#111", lw=0.8,
               zorder=4)
    bx.text(r2["null_mean"] + 0.002, r2["raw_tightness"], " rea002", fontsize=5, va="center")
    lim = [0.03, 0.35]
    bx.plot([0.03, 0.09], [0.03, 0.09], color="#555", lw=0.5, ls=(0, (3, 2)))
    bx.set_xlim(0.03, 0.09)
    bx.set_ylim(0.0, 0.41)
    bx.set_yticks([0, 0.1, 0.2, 0.3, 0.4])
    bx.set_xlabel("Matched-null mean (± SD)")
    bx.set_ylabel("Observed tightness $T_C$")
    bx.set_title("All 108 communities", fontsize=FS, pad=1.5)
    bx.legend(loc="upper right", fontsize=5, handletextpad=0.2, borderaxespad=0.0, ncol=2, columnspacing=0.6,
              bbox_to_anchor=(1.03, 1.0))
    P.text(9.0, h - 2.6, "$T_C$ = Σ$_t$ ($W_t$ / $n_C$)²; matched null: same size, scorability, support stratum "
           "and annotation status.", fontsize=FS_S, color=C_MUTED, va="center")
    return P.fig


# ======================================================================================= supp_regulator_similarity
def regsim_closeness(i, prm, w=84.0, h=80.0):
    """supp_regulator_similarity A (method level; the overview with the similarity network is Fig 3E): how closeness
    is computed from the square-root R-layer fingerprints, worked for one pair from its stored dot product and
    squared norms, and the integrated-core rule over all scoreable pairs."""
    plt = mpl()
    assert prm["r_layer_transform"] == "sqrt"
    i = i.copy()
    cos = (i["dot"] / np.sqrt(i["norm_a"] * i["norm_b"])).clip(lower=0)
    clo = 1 - (2 / np.pi) * np.arccos(cos.clip(upper=1))
    chk = (clo - i["closeness_observed"]).abs()[i["scoreable"]].max()
    assert chk < 1e-6, chk
    ex = i[i["pair_id"] == "AAF1__AP2XI-5"].iloc[0]
    cex = ex["dot"] / np.sqrt(ex["norm_a"] * ex["norm_b"])
    P = Panel(plt, w, h)
    txt = ("Fingerprint $f$ of a factor: its R-layer edges to every gene in every window, entered\n"
           "as square roots of the edge weights in signed channels (R-12). For factors $a$, $b$:\n"
           "$\\cos^+ = \\max(0,\\ f_a \\cdot f_b \\,/\\, \\|f_a\\|\\,\\|f_b\\|)$,   closeness $= 1 - (2/\\pi)\\arccos(\\cos^+)$\n"
           f"AAF1 – AP2XI-5, all 24 windows: $f_a \\cdot f_b$ = {ex['dot']:,.0f}; $\\|f_a\\|^2$ = {ex['norm_a']:,.0f}; "
           f"$\\|f_b\\|^2$ = {ex['norm_b']:,.0f}\n"
           f"→ $\\cos^+$ = {cex:.3f}, closeness = {ex['closeness_observed']:.3f}; {fmt(ex['shared_accepted_n'])} shared "
           f"accepted cells, {ex['shared_sign_agreement'] * 100:.0f}% same sign.")
    P.text(4.0, 0.6, txt, fontsize=FS_S, linespacing=1.45, color=C_TEXT)
    sc = i[i["scoreable"]]
    core = sc["core_member"].astype(bool)
    above = (sc["closeness_observed"] > sc["null_max"])
    ax = P.ax(13.0, 21.5, 66.0, 46.0)
    rest = ~core
    ax.scatter(sc.loc[rest & ~(sc["support_residual_excess"] >= 0.02), "excess_closeness"],
               sc.loc[rest & ~(sc["support_residual_excess"] >= 0.02), "closeness_observed"], s=6,
               facecolors="white", edgecolors="#9a9893", lw=0.5, label="support residual < 0.02")
    ax.scatter(sc.loc[rest & (sc["support_residual_excess"] >= 0.02), "excess_closeness"],
               sc.loc[rest & (sc["support_residual_excess"] >= 0.02), "closeness_observed"], s=6, c="#9a9893", lw=0,
               label="residual ≥ 0.02, not core")
    ax.scatter(sc.loc[core, "excess_closeness"], sc.loc[core, "closeness_observed"], s=9, c="#111", lw=0,
               label=f"integrated core ({int(core.sum())})")
    ax.scatter([ex["excess_closeness"]], [ex["closeness_observed"]], s=30, facecolors="none", edgecolors="#111",
               lw=0.8, zorder=5)
    ax.text(ex["excess_closeness"] + 0.012, ex["closeness_observed"] - 0.022, "AAF1 – AP2XI-5", fontsize=5,
            va="top")
    ax.axvline(0.15, color=C_THR, lw=0.5, ls=(0, (1, 1.2)))
    ax.axhline(0.20, color=C_THR, lw=0.5, ls=(0, (1, 1.2)))
    ax.text(0.152, 0.005, "excess 0.15", color=C_THR, fontsize=5, va="bottom")
    ax.text(-0.005, 0.205, "closeness 0.20", color=C_THR, fontsize=5, va="bottom")
    ax.set_xlim(-0.01, max(0.42, float(sc["excess_closeness"].max()) * 1.05))
    ax.set_ylim(0, max(0.6, float(sc["closeness_observed"].max()) * 1.05))
    ax.set_xlabel("Excess over the null mean (integrated)")
    ax.set_ylabel("Integrated closeness")
    ax.legend(loc="upper left", fontsize=5, handletextpad=0.2, borderaxespad=0.1, labelspacing=0.3)
    P.text(1.0, h - 7.0, f"{fmt(len(sc))} of 210 pairs scoreable (≥ 100 shared accepted cells). Core: closeness above "
           f"all 1,000\nnull replicates ({int(above.sum())} pairs), ≥ 0.20, excess ≥ 0.15, support residual ≥ 0.02.",
           fontsize=FS_S, color=C_MUTED, linespacing=1.25)
    return P.fig


def regsim_null(f, w=86.0, h=80.0):
    """supp_regulator_similarity B: per-window calls. Every scoreable pair x window: observed closeness against the
    q99 of its Curveball null; active calls (>= q99, closeness >= 0.30, excess >= 0.10, support residual >= 0.02)."""
    plt = mpl()
    s = f[f["scoreable"]]
    act = s["active"].astype(bool)
    P = Panel(plt, w, h)
    ax = P.ax(11.0, 4.0, 72.0, 56.0)
    ax.scatter(s.loc[~act, "null_q99"], s.loc[~act, "closeness_observed"], s=1.2, c="#bdbdbd", lw=0,
               rasterized=True, label=f"not active ({fmt((~act).sum())})")
    ax.scatter(s.loc[act, "null_q99"], s.loc[act, "closeness_observed"], s=1.6, c="#111", lw=0, rasterized=True,
               label=f"active ({fmt(act.sum())})")
    lim = [0, max(0.62, float(s["closeness_observed"].max()) * 1.03)]
    ax.plot(lim, lim, color="#555", lw=0.5, ls=(0, (3, 2)))
    ax.axhline(0.30, color=C_THR, lw=0.5, ls=(0, (1, 1.2)))
    ax.text(lim[1] * 0.99, 0.305, "closeness 0.30", color=C_THR, fontsize=5, ha="right", va="bottom")
    ax.set_xlim(0, lim[1] * 0.6)
    ax.text(0.99, 0.03, "dashed: observed = null q99", color="#555", fontsize=5, ha="right", va="bottom",
            transform=ax.transAxes)
    ax.set_ylim(lim)
    ax.set_xlabel("Null q99 of the pair in the window")
    ax.set_ylabel("Observed closeness in the window")
    ax.legend(loc="upper left", fontsize=5, markerscale=2.5, handletextpad=0.2)
    ax.set_title(f"{fmt(len(s))} scoreable pair × window frames", fontsize=FS, pad=1.5)
    P.text(1.0, h - 13.5, "Null: per window, the accepted-edge mask is randomized (Curveball, exact row and "
           "column\nmargins; 1,000 draws) and the edge weights reassigned. Active: closeness ≥ null q99,\n"
           "≥ 0.30, excess over the null mean ≥ 0.10 and support-trend residual ≥ 0.02. A screen,\n"
           "not a probability of physical interaction.", fontsize=FS_S, color=C_MUTED, linespacing=1.25)
    return P.fig


def regsim_example(f, i, w=174.0, h=44.0):
    """supp_regulator_similarity C: AAF1-AP2XI-5 over the 24 windows (60 min, started every 15 min): observed
    closeness, null mean +- SD and q99, active windows."""
    plt = mpl()
    pair = "AAF1__AP2XI-5"
    e = f[f["pair_id"] == pair].sort_values("time")
    ii = i[i["pair_id"] == pair].iloc[0]
    P = Panel(plt, w, h)
    ax = P.ax(14.0, 4.0, 118.0, h - 15.0)
    t = e["time"].to_numpy()
    for tt, a in zip(t, e["active"].astype(bool)):
        if a:
            ax.axvspan(tt - 0.125, tt + 0.125, color="#e6e6e6", lw=0, zorder=0)
    ax.fill_between(t, e["null_mean"] - e["null_sd"], e["null_mean"] + e["null_sd"], color="#bdbdbd", lw=0,
                    label="null mean ± SD")
    ax.plot(t, e["null_q99"], color="#555", lw=0.6, ls=(0, (3, 2)), label="null q99")
    ax.axhline(0.30, color=C_THR, lw=0.5, ls=(0, (1, 1.2)), label="closeness 0.30")
    ax.plot(t, e["closeness_observed"], "-", color="#111", lw=0.8)
    act = e["active"].astype(bool).to_numpy()
    ax.plot(t[act], e["closeness_observed"].to_numpy()[act], "o", ms=2.6, color="#111", label="active window")
    ax.plot(t[~act], e["closeness_observed"].to_numpy()[~act], "o", ms=2.6, mfc="white", mec="#111", mew=0.6,
            label="not active")
    ax.set_xlim(-0.2, 6.0)
    ax.set_ylim(0, 0.5)
    ax.set_xticks([])
    ax.set_ylabel("Closeness")
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=5, handlelength=1.4)
    sa = P.ax(14.0, h - 10.6, 118.0, 1.6)
    sa.set_xlim(-0.2, 6.0)
    sa.set_ylim(0, 1)
    phase_strip(sa, 0, 1, labels=True, fs=5)
    sa.set_yticks([])
    sa.set_xticks(range(7))
    sa.tick_params(axis="x", labelsize=5, length=1.5)
    for sp in sa.spines.values():
        sp.set_visible(False)
    P.text(14.0 + 59.0, h - 4.2, "Window center (h): 24 windows of 60 min, started every 15 min",
           fontsize=FS_S, ha="center")
    ax.set_title(f"AAF1 – AP2XI-5: active in {int(ii['active_windows'])} of {int(ii['scoreable_windows'])} "
                 f"windows ({ii['temporal_state']}); integrated closeness {ii['closeness_observed']:.2f}, "
                 f"core pair", fontsize=FS, pad=1.5)
    return P.fig
