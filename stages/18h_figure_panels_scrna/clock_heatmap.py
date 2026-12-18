"""The heatmap of the periodic genes of the WT clock, with the phase strip above it: panel D of supp_clock (lower part).

Code from the figure scripts of the paper: build_s5_heatmap() of
planning/supp_first_drafts_2026-10-21/scripts/render_rerenders.py, called by build_heatmap(80, 57) of
planning/methods_supp_2026-10-25/scripts/render_reused.py (see src/tgrn_paper/NOTICE). It is the heatmap
of item panel (c) of cc-clock-periodic-genes (build_cc_clock_periodic_genes.py) without the peak-time
histogram, at the size of the page layout. The drawing code is unchanged. The changes:

- Input: heatmap_zscore.csv.gz of the item build (genes x 36 bins of 10 min), a fixed input in
  data/supp_figures/supp_clock/.
- The style is clock_common.mpl_setup() (sm2clock_common.mpl_setup of the original).
- build() returns the z-score table and the figure. The stage writes the files.
"""
from __future__ import annotations

import numpy as np

import clock_common as K

MM = 1 / 25.4
W_MM, H_MM = 80.0, 57.0          # render_reused.build_heatmap(80.0, 57.0)


def load():
    return K.read_csv(K.INPUTS / "heatmap_zscore.csv.gz", index_col=0)   # genes x 36 bins


def build_s5_heatmap(Z, w_mm=W_MM, h_mm=H_MM):
    """sm2_4 C without the peak-time histogram: phase strip + z-scored heatmap (code of the build script)."""
    plt = K.mpl_setup()
    from matplotlib.gridspec import GridSpec
    fig = plt.figure(figsize=(w_mm * MM, h_mm * MM))
    gc = GridSpec(2, 2, figure=fig, left=11.5 / w_mm, right=1 - 9.5 / w_mm, top=1 - 0.6 / h_mm,
                  bottom=7.2 / h_mm, height_ratios=[0.055, 1], width_ratios=[1, 0.035], hspace=0.06, wspace=0.05)
    axs = fig.add_subplot(gc[0, 0])
    axm = fig.add_subplot(gc[1, 0], sharex=axs)
    axc = fig.add_subplot(gc[1, 1])
    axs.set_ylim(0, 1)
    K.phase_strip(axs, 0, 1, fs=5.0)
    axs.set_yticks([])
    axs.tick_params(axis="x", labelbottom=False, length=0)
    for sp in axs.spines.values():
        sp.set_visible(False)
    V = Z.to_numpy().T   # bins x genes (as the build script)
    hw = 6 / 36 / 2
    V = np.vstack([V, V[:1]])
    im = axm.imshow(V.T, aspect="auto", cmap="viridis", vmin=-1.5, vmax=2.5, extent=[-hw, 6 + hw, V.shape[1], 0],
                    interpolation="nearest", rasterized=True)
    axm.set_xlim(0, 6)
    axm.set_xticks(range(7))
    axm.set_yticks([])
    for sp in axm.spines.values():
        sp.set_visible(False)
    axm.set_xlabel("Assigned time (h)", labelpad=1)
    axm.set_ylabel(f"{K.fmt_n(Z.shape[0])} periodic genes,\nordered by peak time", labelpad=2, linespacing=1.1)
    cb = fig.colorbar(im, cax=axc)
    cb.set_label("z-score of pooled log expression", labelpad=2)
    cb.outline.set_visible(False)
    cb.solids.set_rasterized(True)
    return fig
