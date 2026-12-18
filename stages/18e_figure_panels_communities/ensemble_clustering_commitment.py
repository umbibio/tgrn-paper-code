"""supp_clustering D and E: the co-association block around the community of ROP65 and the support of
the clustered genes (item ensemble-clustering-commitment, matplotlib).

Code from the figure scripts of the paper: supp/scripts/build_ensemble_clustering_commitment.py (see
NOTICE.txt of this stage). The drawing code is unchanged. The changes:

- The co-association matrix of the clustering rerun (4,619 x 4,619, 85 MB) is not in the repository.
  The consensus tree on 1 - a (average linkage, cut at 0.7) needs all of it. extract_sm8.py runs the
  tree and the support of the original on the rerun cache, checks them against the stored labels and
  against data/communities/gene_support.csv (the gene table of the original build: consensus group,
  tree position, outcome and support to 6 decimals), and keeps the co-association block of the 392
  genes of panel D and the support of all genes at full precision. Here the tables of the original
  build_tables() are made from gene_support.csv and the extract. The support floor and the size floor
  are applied again to the support and the groups, and must give the stored labels.
- The rerun checks of the original (adjusted Rand index 1 to the stored clustering, the same label for
  all 4,619 genes) are in extract_sm8.py.
- The style is applied at the start of the figure (sm8_style.setup). The panel letters are not drawn
  (LETTERS = False). The page layout adds them.
- plot() returns the figure. The panel module writes the region of the page.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Patch, Rectangle  # noqa: F401

import fingerprint_inputs as I
from sm8_style import COL_MUTED, COL_TEXT, FIG_W, setup

ID = "ensemble-clustering-commitment"
LETTERS = False
GENE, GENE_NAME = "TGME49_305270", "ROP65"
TAU, KMIN, MCOM = 0.3, 0.3, 10
N_SIDE = 6                       # consensus groups shown on each side of the group of ROP65

OUTCOMES = ["committed", "group_below_size_floor", "below_support_floor"]
OUT_LAB = {"committed": "committed",
           "group_below_size_floor": "unassigned: group below 10 genes",
           "below_support_floor": "unassigned: below support floor"}
OUT_COL = {"committed": "#0f6e5c",                 # community green
           "group_below_size_floor": "#c2a878",    # tan
           "below_support_floor": "#7b5ea7"}       # purple
COL_GENE = "#e69f00"                               # ROP65 / its community, as in Fig 4
CMAP = "cividis"


# ------------------------------------------------------------------ data
def build_tables():
    """(G, bg, B, H, n) of the original build_tables(), from gene_support.csv and the extract."""
    genes = I.extract_genes()
    gs = pd.read_csv(I.COMM / "gene_support.csv")
    assert list(gs.gene_id) == genes
    kappa = I.extract_array("support")
    assert kappa.shape == (len(genes),)
    assert (gs.support.to_numpy() == pd.Series(kappa).round(6).to_numpy()).all()
    raw = gs.consensus_group.to_numpy()
    leaf_pos = gs.consensus_tree_position.to_numpy()
    assert sorted(leaf_pos) == list(range(len(genes)))
    leaves = np.argsort(leaf_pos)

    kept = np.where(kappa >= KMIN, raw, -1)
    vc = pd.Series(kept).value_counts()
    big = {c for c, s in vc.items() if c != -1 and s >= MCOM}
    fin = np.array([c if c in big else -1 for c in kept])
    outcome = np.where(fin != -1, "committed",
                       np.where(kappa < KMIN, "below_support_floor", "group_below_size_floor"))
    assert (outcome == gs.outcome.to_numpy()).all()

    st = I.labels().set_index("target_ids").loc[genes]
    meta = I.cluster_meta()
    assert ((fin != -1) == (st.cluster_ids != "ml-NA").to_numpy()).all()
    com = fin != -1
    assert np.allclose(kappa[com], st.support.to_numpy()[com], atol=1e-12)
    # same partition of the committed genes
    assert pd.crosstab(fin[com], st.cluster_ids.to_numpy()[com]).astype(bool).sum(axis=1).eq(1).all()

    G = pd.DataFrame(dict(gene_id=genes, cluster_id=st.cluster_ids.to_numpy(),
                          consensus_group=raw, consensus_group_size=pd.Series(raw).map(
                              pd.Series(raw).value_counts()).to_numpy(),
                          support=kappa, outcome=outcome, consensus_tree_position=leaf_pos))
    assert (G.consensus_group_size.to_numpy() == gs.consensus_group_size.to_numpy()).all()
    assert (G.cluster_id.to_numpy() == gs.cluster_id.to_numpy()).all()

    # ---- block for (b): consensus groups around the group of ROP65, in tree order
    order_groups = list(dict.fromkeys(raw[leaves]))
    g0 = raw[genes.index(GENE)]
    k = order_groups.index(g0)
    sel_groups = order_groups[max(0, k - N_SIDE):k + N_SIDE + 1]
    blk = [i for i in leaves if raw[i] in sel_groups]
    assert [genes[i] for i in blk] == I.extract_list("coassoc_block_genes.txt")
    B = I.extract_array("coassoc_block").astype(np.float64)
    assert B.shape == (len(blk), len(blk))
    bg = G.iloc[blk].reset_index(drop=True)
    bg.insert(0, "block_position", np.arange(1, len(blk) + 1))

    # ---- histogram table for (c)
    edges = np.round(np.arange(0, 1.0001, 0.02), 2)
    H = pd.DataFrame({"bin_lo": edges[:-1], "bin_hi": edges[1:]})
    for o in OUTCOMES:
        H[o] = np.histogram(kappa[outcome == o], bins=edges)[0]

    n = dict(
        target_genes=4713, clustered_genes=len(genes), genes_per_replicate=int(round(0.8 * len(genes))),
        replicates=120, consensus_groups=int(len(np.unique(raw))),
        consensus_groups_singletons=int((pd.Series(raw).value_counts() == 1).sum()),
        communities=int(len(big)), committed=int(com.sum()), unassigned=int((~com).sum()),
        unassigned_support_floor=int((outcome == "below_support_floor").sum()),
        unassigned_size_floor=int((outcome == "group_below_size_floor").sum()),
        support_committed_min=round(float(kappa[com].min()), 4),
        support_committed_median=round(float(np.median(kappa[com])), 4),
        support_committed_max=round(float(kappa[com].max()), 4),
        rop65_support=round(float(kappa[genes.index(GENE)]), 4),
        rop65_community_size=int((fin == fin[genes.index(GENE)]).sum()),
        rop65_support_rank_in_community=int((kappa[fin == fin[genes.index(GENE)]] >
                                             kappa[genes.index(GENE)]).sum() + 1),
        rop65_group_size_before_floors=int((raw == g0).sum()),
        block_genes=len(blk), block_groups=len(sel_groups),
        mean_codraw_replicates_typical_pair=round(120 * 0.8 * (0.8 * len(genes) - 1) / (len(genes) - 1), 1),
    )
    assert n["communities"] == meta["k"] == 108 and n["committed"] == meta["committed"] == 3838
    assert n["unassigned_support_floor"] == 157 and n["unassigned_size_floor"] == 624
    assert n["genes_per_replicate"] == 3695 and n["rop65_community_size"] == 176
    return G, bg, B, H, n


# ------------------------------------------------------------------ plot
def flow(fig, H, n):
    y0, h = 3.74, 1.22                   # inches from the bottom
    x0, w, gap = 0.06, 1.29, 0.14
    steps = [
        ("Three layers",
         ["R: consensus edge weights,", "activation and repression", "halves, √, unit length",
          "E, A: profile and derivative", f"{n['clustered_genes']:,} of {n['target_genes']:,} genes",
          "have all three"]),
        ("Fused distance",
         [r"per layer: angle / $\theta_\ell$", "(0 same, 1 most distant)", "",
          r"$d = (d_R + d_E + d_A)\,/\,3$", "for every gene pair"]),
        (f"{n['replicates']} replicates",
         [f"{n['genes_per_replicate']:,} genes (80%) drawn", "average linkage",
          "dynamic tree cut,", "minimum size 10", "seed 0"]),
        ("Co-association",
         [r"$a(g,h)$: share of the replicates", "drawing both genes that", "put them in one cluster",
          "", "0 never, 1 always together"]),
        ("Cut and commit",
         [r"average linkage on $1 - a$,", r"cut at 0.7 ($a \geq 0.3$)",
          r"support floor $\kappa_g \geq 0.3$", "size floor 10 genes"]),
    ]
    for i, (title, lines) in enumerate(steps):
        x = x0 + i * (w + gap)
        last = i == 4
        ec = OUT_COL["committed"] if last else "#8c8c8c"
        fig.patches.append(FancyBboxPatch((x / FIG_W, y0 / H), w / FIG_W, h / H,
                                          boxstyle="round,pad=0,rounding_size=0.012",
                                          transform=fig.transFigure, fc="white", ec=ec, lw=0.7))
        fig.text((x + 0.07) / FIG_W, (y0 + h - 0.07) / H, f"{i + 1}", fontsize=6.8, fontweight="bold",
                 va="top", color=ec if last else COL_TEXT)
        fig.text((x + 0.2) / FIG_W, (y0 + h - 0.07) / H, title, fontsize=6.6, fontweight="bold", va="top")
        for j, s in enumerate(lines):
            fig.text((x + 0.07) / FIG_W, (y0 + h - 0.25 - j * 0.112) / H, s, fontsize=5.7, va="top",
                     color=COL_TEXT)
        if last:
            yy = y0 + h - 0.25 - len(lines) * 0.112 - 0.03
            fig.text((x + 0.07) / FIG_W, yy / H, f"{n['communities']} communities,", fontsize=5.9,
                     va="top", fontweight="bold", color=OUT_COL["committed"])
            fig.text((x + 0.07) / FIG_W, (yy - 0.112) / H, f"{n['committed']:,} genes committed",
                     fontsize=5.9, va="top", fontweight="bold", color=OUT_COL["committed"])
            fig.text((x + 0.07) / FIG_W, (yy - 0.224) / H,
                     f"{n['unassigned']} unassigned ({n['unassigned_support_floor']} support,",
                     fontsize=5.7, va="top", color=COL_TEXT)
            fig.text((x + 0.07) / FIG_W, (yy - 0.336) / H, f"{n['unassigned_size_floor']} size floor)",
                     fontsize=5.7, va="top", color=COL_TEXT)
        if i < 4:
            xa = x + w
            fig.patches.append(FancyArrowPatch(((xa + 0.02) / FIG_W, (y0 + h / 2) / H),
                                               ((xa + gap - 0.02) / FIG_W, (y0 + h / 2) / H),
                                               transform=fig.transFigure, arrowstyle="-|>",
                                               mutation_scale=6, lw=0.8, color="#6b6b6b"))
    if LETTERS:
        fig.text(0.0, (y0 + h + 0.12) / H, "A", fontsize=9.5, fontweight="bold", va="top",
                 bbox=dict(boxstyle="square,pad=0.18", fc="white", ec="none"))


def heat(fig, H, bg, B):
    n = len(bg)
    x0, y0, s = 0.62, 0.40, 2.75          # heatmap square (in)
    bar, bgap = 0.07, 0.03
    ax = fig.add_axes([x0 / FIG_W, y0 / H, s / FIG_W, s / H])
    im = ax.imshow(B, cmap=CMAP, vmin=0, vmax=1, interpolation="nearest", aspect="auto",
                   extent=(0, n, n, 0))
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    # outlines: consensus groups with >= 2 genes
    pos = 0
    for g, sub in bg.groupby("consensus_group", sort=False):
        m = len(sub)
        if m >= 2:
            ax.add_patch(Rectangle((pos, pos), m, m, fill=False, ec="white", lw=0.6))
        pos += m
    # side bars (left and top)
    cols = [OUT_COL[o] for o in bg.outcome]
    axl = fig.add_axes([(x0 - bar - bgap) / FIG_W, y0 / H, bar / FIG_W, s / H])
    axt = fig.add_axes([x0 / FIG_W, (y0 + s + bgap) / H, s / FIG_W, bar / H])
    for i, c in enumerate(cols):
        axl.add_patch(Rectangle((0, i), 1, 1, fc=c, lw=0))
        axt.add_patch(Rectangle((i, 0), 1, 1, fc=c, lw=0))
    axl.set_xlim(0, 1)
    axl.set_ylim(n, 0)
    axt.set_xlim(0, n)
    axt.set_ylim(0, 1)
    for a in (axl, axt):
        a.axis("off")
    # community of ROP65: orange bracket on the right + ROP65 tick
    sub = bg[bg.cluster_id == bg.loc[bg.gene_id == GENE, "cluster_id"].iloc[0]]
    grp = bg[bg.consensus_group == bg.loc[bg.gene_id == GENE, "consensus_group"].iloc[0]]
    a0, a1 = grp.block_position.min() - 1, grp.block_position.max()
    yb = lambda v: y0 + s * (1 - v / n)                                              # noqa: E731
    xb = x0 + s + 0.04
    fig.add_artist(Line2D([xb / FIG_W] * 2, [yb(a0) / H, yb(a1) / H], color=COL_GENE, lw=1.4))
    fig.text((xb + 0.05) / FIG_W, yb((a0 + a1) / 2) / H,
             f"community\nof ROP65\n({len(sub)} committed,\n{len(grp) - len(sub)} below\nsupport floor)",
             fontsize=5.6, va="center", color=COL_TEXT, linespacing=1.15)
    r = int(bg.loc[bg.gene_id == GENE, "block_position"].iloc[0]) - 0.5
    fig.add_artist(Line2D([(x0 - bar - bgap - 0.10) / FIG_W, (x0 - bar - bgap - 0.01) / FIG_W],
                          [yb(r) / H] * 2, color=COL_GENE, lw=1.0))
    fig.text((x0 - bar - bgap - 0.11) / FIG_W, yb(r) / H, GENE_NAME, fontsize=5.6, ha="right",
             va="center", color=COL_GENE, fontweight="bold")
    fig.text(x0 / FIG_W, (y0 - 0.06) / H,
             f"{n} genes in consensus-tree order ({bg.consensus_group.nunique()} consensus groups)",
             fontsize=5.8, va="top", color=COL_MUTED)
    # color bar
    cax = fig.add_axes([(x0 + s + 0.12) / FIG_W, (y0 + 0.05) / H, 0.07 / FIG_W, 0.95 / H])
    cb = fig.colorbar(im, cax=cax, ticks=[0, 0.3, 0.5, 1.0])
    cb.outline.set_linewidth(0.4)
    cb.ax.tick_params(labelsize=5.6, width=0.4, length=1.8)
    cb.set_label(r"co-association $a(g,h)$", fontsize=6)
    if LETTERS:
        fig.text(0.0, 3.5 / H, "B", fontsize=9.5, fontweight="bold", va="top",
                 bbox=dict(boxstyle="square,pad=0.18", fc="white", ec="none"))


def hist(fig, H, Ht, G, n):
    x0, y0, w, h = 5.0, 1.22, 2.1, 1.72
    ax = fig.add_axes([x0 / FIG_W, y0 / H, w / FIG_W, h / H])
    bottom = np.zeros(len(Ht))
    for o in OUTCOMES:
        ax.bar(Ht.bin_lo, Ht[o], width=0.02, align="edge", bottom=bottom, color=OUT_COL[o], lw=0,
               label=OUT_LAB[o])
        bottom += Ht[o].to_numpy()
    ax.axvline(KMIN, color=COL_TEXT, lw=0.8, ls=(0, (3, 2)))
    ymax = bottom.max()
    ax.set_ylim(0, ymax * 1.28)
    ax.text(KMIN - 0.015, ymax * 1.22, "support\nfloor 0.3", fontsize=5.6, ha="right", va="top")
    ks = float(G.loc[G.gene_id == GENE, "support"].iloc[0])
    b = int(ks // 0.02)
    ax.annotate(f"{GENE_NAME}\n{ks:.2f}", xy=(ks, bottom[b] + 3), xytext=(ks + 0.13, bottom[b] + ymax * 0.32),
                fontsize=5.8, color=COL_GENE, fontweight="bold", ha="center",
                arrowprops=dict(arrowstyle="-|>", color=COL_GENE, lw=0.8, mutation_scale=5,
                                shrinkA=1, shrinkB=0))
    ax.set_xlim(-0.02, 1.0)
    ax.set_xlabel(r"support $\kappa_g$ (mean $a$ to own group)")
    ax.set_ylabel("genes")
    ax.legend(loc="upper left", bbox_to_anchor=(-0.16, -0.27), fontsize=5.8, handlelength=1.0,
              ncol=1, borderaxespad=0, title="outcome (side bars in B, colors in C)",
              title_fontsize=5.8, alignment="left")
    ax.set_title(f"Support of the {n['clustered_genes']:,} clustered genes", fontsize=6.6, pad=3)
    if LETTERS:
        fig.text((x0 - 0.5) / FIG_W, 3.5 / H, "C", fontsize=9.5, fontweight="bold", va="top",
                 bbox=dict(boxstyle="square,pad=0.18", fc="white", ec="none"))


def plot(G, bg, B, Ht, n):
    plt = setup()
    H = 5.1
    fig = plt.figure(figsize=(FIG_W, H))
    flow(fig, H, n)
    heat(fig, H, bg, B)
    hist(fig, H, Ht, G, n)
    return fig
