"""supp_clustering C: distributions of the per-layer distances d_R, d_E, d_A and the fused distance
(item layer-distance-distributions, matplotlib).

Code from the figure scripts of the paper: supp/scripts/build_layer_distance_distributions.py (see
NOTICE.txt of this stage). The drawing code is unchanged. The changes:

- The histograms need the four distance matrices of the clustering rerun (4 x 85 MB, all 10,665,271
  gene pairs). They are not in the repository. extract_sm8.py runs build_tables() of the original on
  the rerun cache (one matrix at a time) and writes its two tables to data/communities/
  fingerprint_extract: the pairs per 0.02 bin (layer_distance_histograms.csv) and the summary at full
  precision (layer_distance_summary.csv; the original rounded it to 6 decimals). The panel starts
  from these tables. The checks of build_tables() (the fused distance is the mean of the three, the
  ROP65 and ROP48 distances, the mean fused distance in the community of ROP65) are in extract_sm8.py.
- The style is applied at the start of the figure (sm8_style.setup). The panel letters are not drawn
  (LETTERS = False). The page layout adds them.
- plot() returns the figure. The panel module writes the region of the page.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

import fingerprint_inputs as I
from sm8_style import COL_MUTED, COL_TEXT, FIG_W, setup

ID = "layer-distance-distributions"
LETTERS = False
EDGES = np.round(np.arange(0, 1.0001, 0.02), 2)

COL_ALL = "#c9c9c9"
COL_ALL_DARK = "#8c8c8c"
COL_WITHIN = "#0f6e5c"          # community green
COL_LAYER = {"R": "#0b0b0b", "E": "#4d4d4d", "A": "#8c510a", "fused": "#0b0b0b"}
INT_KEYS = ("genes", "pairs", "within_community_pairs")


def build_tables():
    """(Hh, s): the histogram table and the summary of the original build_tables(), from the extract."""
    Hh = pd.read_csv(I.EXTRACT / "layer_distance_histograms.csv")
    S = pd.read_csv(I.EXTRACT / "layer_distance_summary.csv").set_index("key")["value"]
    s = {k: (int(v) if k in INT_KEYS else float(v)) for k, v in S.items()}
    assert (s["genes"], s["pairs"], s["within_community_pairs"]) == (4619, 10665271, 143246)
    assert s["pairs"] == s["genes"] * (s["genes"] - 1) // 2
    assert [round(s[f"rop65_rop48_{k}"], 2) for k in ("dR", "dE", "dA", "fused")] == [0.59, 0.08, 0.15, 0.27]
    for L in ("R", "E", "A", "fused"):
        d = Hh[Hh.layer == L]
        n_all = int(d.pairs_all.sum()) - (int(d.pairs_all[d.bin_lo == d.bin_hi].sum()) if L == "R" else 0)
        n_r1 = int(Hh[(Hh.layer == "R") & (Hh.bin_lo == Hh.bin_hi)].pairs_all.iloc[0])
        assert n_all + (n_r1 if L == "R" else 0) == s["pairs"], L
    return Hh, s


def plot(Hh, s):
    plt = setup()
    H = 2.3
    fig = plt.figure(figsize=(FIG_W, H))
    y0, h = 0.78, 1.15
    xs = (0.42, 2.48, 4.07, 5.66)
    w, wp = 1.28, 0.18            # panel width; point-mass panel width (a)
    NA, NW = s["pairs"], s["within_community_pairs"]
    titles = dict(R=r"regulatory $d_R$", E=r"expression $d_E$", A=r"accessibility $d_A$",
                  fused=r"fused $d$")
    axes = []
    for k, L in enumerate(("R", "E", "A", "fused")):
        ax = fig.add_axes([xs[k] / FIG_W, y0 / H, w / FIG_W, h / H])
        axes.append(ax)
        d = Hh[(Hh.layer == L) & (Hh.bin_lo < Hh.bin_hi)]
        x = d.bin_lo.to_numpy()
        pa = 100 * d.pairs_all.to_numpy() / NA
        pw = 100 * d.pairs_within.to_numpy() / NW
        if L == "fused":
            p1 = 100 * d.pairs_all_dR1.to_numpy() / NA
            ax.bar(x, pa - p1, width=0.02, align="edge", color=COL_ALL, lw=0)
            ax.bar(x, p1, width=0.02, align="edge", bottom=pa - p1, color="white", lw=0.3,
                   edgecolor=COL_ALL_DARK, hatch="//////")
        else:
            ax.bar(x, pa, width=0.02, align="edge", color=COL_ALL, lw=0)
        ax.step(np.r_[x, 1.0], np.r_[pw, pw[-1]], where="post", color=COL_WITHIN, lw=0.9)
        ax.set_xlim(0, 1)
        ax.set_xticks([0, 0.5, 1])
        ax.set_xticklabels(["0", "0.5", "1"])
        ax.set_ylim(0, max(pa.max(), pw.max()) * 1.15)
        ax.set_xlabel(titles[L], color=COL_LAYER[L])
        if k == 0:
            ax.set_ylabel("pairs per 0.02 bin (%)")
        tx, ha = (0.03, "left") if L == "R" else (0.98, "right")
        ax.text(tx, 0.99, f"median, all {s[f'{L}_median_all']:.2f}", transform=ax.transAxes,
                fontsize=5.6, va="top", ha=ha, color=COL_ALL_DARK)
        ax.text(tx, 0.88, f"median, within {s[f'{L}_median_within']:.2f}", transform=ax.transAxes,
                fontsize=5.6, va="top", ha=ha, color=COL_WITHIN)
        if LETTERS:
            fig.text((xs[k] - 0.38) / FIG_W, (y0 + h + 0.26) / H, "ABCD"[k], fontsize=9.5,
                     fontweight="bold", va="top", bbox=dict(boxstyle="square,pad=0.18", fc="white", ec="none"))
    # (a) point mass at d_R = 1
    axp = fig.add_axes([(xs[0] + w + 0.12) / FIG_W, y0 / H, wp / FIG_W, h / H])
    pm = Hh[(Hh.layer == "R") & (Hh.bin_lo == Hh.bin_hi)].iloc[0]
    a1, w1 = 100 * pm.pairs_all / NA, 100 * pm.pairs_within / NW
    axp.bar([0], [a1], width=0.8, color=COL_ALL, lw=0)
    axp.bar([1], [w1], width=0.8, color="white", edgecolor=COL_WITHIN, lw=0.9)
    axp.set_xlim(-0.6, 1.6)
    axp.set_ylim(0, 45)
    axp.set_yticks([0, 20, 40])
    axp.set_xticks([0.5])
    axp.set_xticklabels([r"$d_R{=}1$"], fontsize=5.6)
    axp.tick_params(axis="x", length=0)
    axp.yaxis.tick_right()
    axp.spines["right"].set_visible(True)
    axp.spines["left"].set_visible(False)
    axp.text(0, a1 + 1, f"{a1:.1f}", ha="center", va="bottom", fontsize=5.4, color=COL_ALL_DARK)
    axp.text(1, w1 + 1, f"{w1:.1f}", ha="center", va="bottom", fontsize=5.4, color=COL_WITHIN)
    axp.set_title("pairs (%)", fontsize=5.6, pad=2, color=COL_MUTED)
    axes[0].text(0.03, 0.72, r"$d_R < 1$ only", transform=axes[0].transAxes, fontsize=5.6,
                 va="top", color=COL_TEXT)
    axes[3].text(0.98, 0.76, r"hatched: $d_R = 1$," + "\nordered by E and A", transform=axes[3].transAxes,
                 fontsize=5.6, va="top", ha="right", color=COL_TEXT)
    # legend + statement
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    handles = [Patch(fc=COL_ALL, lw=0, label=f"all {NA:,} pairs of {s['genes']:,} clustered genes"),
               Line2D([], [], color=COL_WITHIN, lw=0.9, label=f"{NW:,} pairs within gene communities"),
               Patch(fc="white", ec=COL_ALL_DARK, hatch="//////", lw=0.3,
                     label=r"pairs with no shared regulatory coordinate ($d_R = 1$)")]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.005, 0.105),
               ncol=3, fontsize=5.8, handlelength=1.4, columnspacing=1.5)
    fig.text(0.06 / FIG_W, 0.19 / H,
             f"{100 * s['share_pairs_dR1']:.1f}% of all pairs and {100 * s['share_within_pairs_dR1']:.1f}% "
             r"of within-community pairs share no regulatory coordinate ($d_R = 1$)",
             fontsize=6.3, va="top", color=COL_TEXT)
    return fig
