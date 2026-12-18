"""Consensus support and threshold: the support of the candidate edges, and the edges and genes kept.

Code from the figure scripts of the paper: supp/scripts/build_consensus_support_threshold.py (see src/tgrn_paper/NOTICE). The
drawing code is unchanged. The inputs are the grn_s6_* files of stage 18a. main() is split
into tables() and figure().
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd

import sm67_common as C
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter  # noqa: E402


ID = "consensus-support-threshold"
W, H = C.FIG_W, 4.6
N = C.N_FRONT
THR = [(33, 21), (50, 31), (67, 41)]
REP_TAG = "lfc0.25_pct0.05_t2__q0.075_crci095"
# Pareto styling (user decision 2026-10-18): kept = front orange (C.COL_KEPT), representative = black ring.
COL_MEMBER_IN = "#5d676b"        # fraction of consensus edges the member contains (dark gray)
COL_KEPT_FRAC = C.COL_KEPT       # fraction of the member's edges kept in the consensus (kept orange)


def load():
    S = json.load(open(f"{C.CACHE}/grn_s6_summary.json"))
    hist = pd.read_csv(f"{C.CACHE}/grn_s6_support_hist.csv")
    curve = pd.read_csv(f"{C.CACHE}/grn_s6_support_curve.csv")
    m = pd.read_csv(f"{C.CACHE}/grn_s6_members.csv")
    ws = pd.read_csv(f"{C.CACHE}/grn_s6_weight_sample.csv.gz")
    assert len(m) == N and hist.edges.sum() == S["union_edges"] == 442326
    for pct, k in THR:
        row = curve[curve.k == k].iloc[0]
        assert row.edges == S["thresholds"][str(pct)]["edges"] and row.genes == S["thresholds"][str(pct)]["genes"]
        assert hist[hist.support >= k].edges.sum() == row.edges
    m["representative"] = m.run_id.str.contains(REP_TAG, regex=False)
    assert m.representative.sum() == 1
    return S, hist, curve, m, ws


def panel_hist(ax, hist, S):
    h = hist[hist.support > 0]
    cols = [C.COL_KEPT if s >= 31 else C.COL_KEPT_OFF for s in h.support]
    ax.bar(h.support, h.edges, width=0.85, color=cols, lw=0)
    ax.set_yscale("log")
    ax.set_xlim(0, 62.5)
    ax.set_ylim(1, 2e7)
    for (pct, k), ls in zip(THR, [(0, (1, 1.3)), "-", (0, (1, 1.3))]):
        ax.axvline(k - 0.5, color=C.COL_TEXT, ls=ls, lw=0.8 if pct == 50 else 0.7)
        ax.text(k - 0.9, 6e5, f"{pct}%", ha="right", va="center", fontsize=5.8,
                fontweight="bold" if pct == 50 else "normal")
    ax.set_xlabel(f"support (of {N})")
    ax.set_ylabel("candidate edges")
    ax.annotate(f"{S['edges_in_all']:,} edges\nin all {N}", (61, S["edges_in_all"]), xytext=(51, 1.6e5),
                fontsize=5.6, ha="center", arrowprops=dict(arrowstyle="-", color=C.COL_MUTED, lw=0.5))
    ax.text(0.02, 0.995, f"{S['union_edges']:,} candidate edges; kept at 50%: {S['thresholds']['50']['edges']:,}",
            transform=ax.transAxes, fontsize=5.6, va="top", zorder=6,
            bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none"))


def panel_curve(ax, curve, col, ylab, S):
    ax.plot(curve.k, curve[col], color=C.COL_KEPT, lw=1.0)
    for pct, k in THR:
        row = curve[curve.k == k].iloc[0]
        v = int(row[col])
        ax.scatter([k], [v], s=14 if pct == 50 else 9, color=C.COL_TEXT, zorder=4, lw=0)
        txt = f"{pct}%: {v:,}" + (f"\n{int(row.factors)} factors" if col == "genes" else "")
        ax.annotate(txt, (k, v), xytext=(4, 3), textcoords="offset points", fontsize=5.6, va="bottom",
                    fontweight="bold" if pct == 50 else "normal", linespacing=1.1)
    ax.set_xlabel(f"minimum support (of {N})")
    ax.set_ylabel(ylab)
    ax.set_xlim(0, 63)
    if col == "edges":
        ax.set_ylim(150_000, 470_000)
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v / 1000:.0f}k"))
    else:
        ax.set_ylim(curve.genes.min() - 150, 5_550)
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}"))


def panel_members(ax, m, E):
    f_cons = m.in_cons50 / E
    f_mem = m.in_cons50 / m.edges
    x = m.edges / 1000
    ax.scatter(x, f_cons, s=6, color=COL_MEMBER_IN, lw=0, zorder=3, label="consensus edges in the member")
    ax.scatter(x, f_mem, s=6, color=COL_KEPT_FRAC, marker="s", lw=0, zorder=3,
               label="member edges in the consensus")
    r = m[m.representative].iloc[0]
    for y in (r.in_cons50 / E, r.in_cons50 / r.edges):
        C.ring(ax, r.edges / 1000, y, s=40)
    ax.axvline(E / 1000, color=C.COL_TEXT, ls=(0, (3, 2)), lw=0.7)
    ax.text(E / 1000 + 4, 1.035, "consensus size", fontsize=5.6, va="bottom")
    ax.set_xlabel("edges in the front member (thousands)")
    ax.set_ylabel("fraction")
    ax.set_ylim(0.6, 1.08)
    ax.legend(loc="lower left", fontsize=5.4, handletextpad=0.2, markerscale=1.4, frameon=True, facecolor="white",
              edgecolor="none", framealpha=1)


def panel_weights(ax, ws, S):
    ax.scatter(ws.rep, ws.cons, s=1.2, color=C.COL_KEPT, alpha=0.35, lw=0, rasterized=True)
    lim = float(np.nanmax(np.abs(ws[["rep", "cons"]].to_numpy()))) * 1.05
    ax.plot([-lim, lim], [-lim, lim], color=C.COL_MUTED, ls=(0, (1, 1.3)), lw=0.7)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("weight in the representative member")
    ax.set_ylabel("consensus weight")
    ax.text(0.03, 0.97, f"{len(ws):,} shared edges (random sample)\n$r$ = {S['rep']['weight_corr']:.4f} "
            f"(all {S['rep']['in_cons']:,} shared edges)", transform=ax.transAxes, va="top", fontsize=5.6,
            linespacing=1.2)


def panel_spread(ax, ws, S):
    rel = (ws.wmax - ws.wmin) / np.maximum(ws.wmax.abs(), ws.wmin.abs()) * 100
    ax.hist(rel, bins=np.linspace(0, 40, 41), color=C.COL_KEPT, lw=0)
    med_all = S["rel_spread_median_kept"] * 100
    ax.axvline(med_all, color=C.COL_TEXT, ls=(0, (3, 2)), lw=0.7)
    ax.text(med_all + 1, ax.get_ylim()[1] * 0.95, f"median {med_all:.1f}%\n(all kept edges)", fontsize=5.6,
            va="top", linespacing=1.15)
    ax.set_xlabel("(max − min) / max |weight| over\ncarrying members (%)")
    ax.set_ylabel("edges (sample)")
    ax.text(0.97, 0.62, r"$\bar{Q}$ is the same in every member;" "\nonly the normalized peak signal $s$\n"
            "changes, and only with $q$", transform=ax.transAxes, ha="right", va="top", fontsize=5.4,
            color=C.COL_MUTED, linespacing=1.2)
    return rel



def tables(S, hist, curve, m, ws):
    """support_histogram, support_threshold_curve, front_members_vs_consensus and weight_sample, as in
    the original."""
    E = S["thresholds"]["50"]["edges"]
    rel = (ws.wmax - ws.wmin) / np.maximum(ws.wmax.abs(), ws.wmin.abs()) * 100
    hist_t = hist.rename(columns={"support": "support_of_61", "edges": "candidate_edges"}).assign(
        kept_at_50pct=lambda t: t.support_of_61 >= 31)
    curve_t = curve.rename(columns={"k": "minimum_support_of_61", "edges": "edges_kept", "genes": "target_genes_kept",
                          "factors": "factors_kept"})
    mt = pd.DataFrame(dict(peak_call_q=m.q, effect_size_floor_L=m.lfc, detection_floor_P=m.pct,
                           low_signal_trim_c=m.crci.astype(int), member_edges=m.edges, member_target_genes=m.genes,
                           member_factors=m.factors, edges_in_consensus=m.in_cons50,
                           fraction_of_consensus_in_member=m.in_cons50 / E,
                           fraction_of_member_in_consensus=m.in_cons50 / m.edges,
                           representative_setting=m.representative))
    wt = pd.DataFrame(dict(representative_weight=ws.rep, consensus_weight=ws.cons, support_of_61=ws.support,
                      member_weight_min=ws.wmin, member_weight_max=ws.wmax, relative_spread_pct=rel))
    return dict(support_histogram=hist_t, support_threshold_curve=curve_t, front_members_vs_consensus=mt,
                weight_sample=wt)


def figure(S, hist, curve, m, ws):
    C.setup()
    E = S["thresholds"]["50"]["edges"]
    fig = plt.figure(figsize=(W, H))
    top, bot, hh = 0.575, 0.105, 0.36
    ax_a = fig.add_axes([0.075, top, 0.29, hh])
    panel_hist(ax_a, hist, S)
    ax_b = fig.add_axes([0.455, top, 0.22, hh])
    panel_curve(ax_b, curve, "edges", "edges kept", S)
    ax_c = fig.add_axes([0.77, top, 0.21, hh])
    panel_curve(ax_c, curve, "genes", "target genes kept", S)
    ax_d = fig.add_axes([0.075, bot, 0.29, hh])
    panel_members(ax_d, m, E)
    ax_e = fig.add_axes([0.43, bot, 0.25, hh])
    panel_weights(ax_e, ws, S)
    ax_f = fig.add_axes([0.77, bot, 0.21, hh])
    panel_spread(ax_f, ws, S)
    if C.LETTERS:
        for x, y, s in ((0.0, 0.995, "A"), (0.385, 0.995, "B"), (0.70, 0.995, "C"),
                        (0.0, 0.525, "D"), (0.385, 0.525, "E"), (0.70, 0.525, "F")):
            fig.text(x, y, s, fontsize=8, fontweight="bold", va="top")
    return fig
