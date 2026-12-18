"""supp_clustering F: the mean profiles of the community of ROP65 with the timing descriptors
(item community-profile-timing, matplotlib).

Code from the figure scripts of the paper: supp/scripts/build_community_profile_timing.py (see
NOTICE.txt of this stage). The timing code and the drawing code are unchanged. The changes:

- The inputs are files in data/. The mean and SD profiles of the community are the rea002 rows of
  data/communities/profiles_long.csv.gz (the same values as mean_*.csv and std_*.csv of the
  community-profile stage). The gene profiles of ROP65 and ROP48 come from the profile rows of the
  fingerprint extract.
- The check that the stored mean and SD equal the mean and population SD of the 176 member profiles
  needs the profiles of all members. extract_sm8.py does it on the full profile files.
- The style is applied at the start of the figure (sm8_style.setup). The panel letters are not drawn
  (LETTERS = False). The page layout adds them.
- build_tables() returns the members table too. plot() returns the figure. The panel module writes
  the regions of the page.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

import fingerprint_inputs as I
from legacy_csv import read_csv
from sm8_style import COL_MUTED, COL_TEXT, FIG_W, setup

ID = "community-profile-timing"
LETTERS = False
COMM, COMM_ML = "rea002", "ml002"
GENE, GENE_NAME = "TGME49_305270", "ROP65"
PARTNER, PARTNER_NAME = "TGME49_218270", "ROP48"
PERIOD = 6.0

# Fig 3F layer colors and the ROP65 orange
COL_LAYER = {"expression": "#4d4d4d", "accessibility": "#8c510a"}
COL_GENE = "#e69f00"
COL_PARTNER = "#009e73"
COL_FWHM = "#ebe6f3"           # light lavender, apart from the gray (E) and brown (A) bands
LAYERS = (("expression", "expr", "rnaexpr_scaled_v2.csv.gz", "Expression (scaled)"),
          ("accessibility", "accs", "chraccs_scaled_v2.csv.gz", "Accessibility (scaled)"))


# ------------------------------------------------------------------ timing check
def crossing(t, y, thr, start, step, upward):
    """Walk from index `start` in direction `step` over the 3-cycle extended curve and return
    the interpolated time of the first crossing of `thr` of the requested sense."""
    i = start
    for _ in range(len(y) // 3):
        j = i + step
        a, b = (j, i) if step < 0 else (i, j)          # a precedes b in time
        ok = (y[a] < thr <= y[b]) if upward else (y[a] >= thr > y[b])
        if ok:
            return t[a] + (thr - y[a]) * (t[b] - t[a]) / (y[b] - y[a])
        i = j
    return np.nan


def timing(times, curve):
    t, y = times[:-1], curve[:-1]                      # drop the repeated 6 h end point
    n = len(y)
    pk, tr = int(np.argmax(y)), int(np.argmin(y))
    thr = y[tr] + 0.5 * (y[pk] - y[tr])
    te = np.concatenate([t - PERIOD, t, t + PERIOD])
    ye = np.concatenate([y, y, y])
    rise = crossing(te, ye, thr, pk + n, -1, True) % PERIOD
    fall = crossing(te, ye, thr, pk + n, +1, False) % PERIOD
    fwhm = (t[pk] - rise) % PERIOD + (fall - t[pk]) % PERIOD
    return dict(peak_time=t[pk], trough_time=t[tr], peak_value=y[pk], trough_value=y[tr],
                amplitude=y[pk] - y[tr], half_level=thr, rise_time=rise, fall_time=fall,
                fwhm=fwhm)


# ------------------------------------------------------------------ data
def build_tables():
    """(P, T, Mb): the profiles, the timing descriptors and the members of the community of ROP65."""
    ann = read_csv(I.COMM / "clusters_annotated.csv").set_index("cluster_id")
    lab = I.labels().set_index("target_ids")
    members = lab.index[lab.cluster_ids == COMM_ML].tolist()
    assert len(members) == 176 == ann.loc[COMM, "size"]
    assert round(lab.loc[GENE, "support"], 2) == 0.70
    assert lab.loc[PARTNER, "cluster_ids"] == COMM_ML
    assert I.extract_manifest()["checks"]["rea002_expression_mean_sd_max_abs_diff"] < 1e-9
    assert I.extract_manifest()["checks"]["rea002_accessibility_mean_sd_max_abs_diff"] < 1e-9
    pl = read_csv(I.COMM / "profiles_long.csv.gz")

    prof_rows, tim_rows = [], []
    for layer, pre, fn, _ in LAYERS:
        q = pl[(pl.cluster_id == COMM) & (pl.modality == layer)]
        mean = pd.Series(q["mean"].to_numpy(), index=q.time_h.to_numpy())
        sd = pd.Series(q["std"].to_numpy(), index=q.time_h.to_numpy())
        times = mean.index.astype(float).to_numpy()
        gp = I.profiles(fn)
        assert np.allclose(gp.columns.astype(float).to_numpy(), times, atol=1e-4)
        tm = timing(times, mean.to_numpy())
        for k in ("peak_time", "trough_time", "amplitude", "rise_time", "fall_time", "fwhm"):
            assert abs(tm[k] - ann.loc[COMM, f"{pre}_{k}"]) < 1e-6, (layer, k)
        tim_rows.append(dict(layer=layer, n_members=len(members), **{k: round(v, 6) for k, v in
                                                                     tm.items()},
                             coherence=round(ann.loc[COMM, f"{pre}_coherence"], 6)))
        prof_rows.append(pd.DataFrame(dict(
            layer=layer, time_h=times, community_mean=mean.to_numpy(), community_sd=sd.to_numpy(),
            rop65=gp.loc[GENE].to_numpy(float), rop48=gp.loc[PARTNER].to_numpy(float))))
    P = pd.concat(prof_rows, ignore_index=True)
    T = pd.DataFrame(tim_rows)
    Mb = lab.loc[members].reset_index().rename(columns=dict(target_ids="gene_id",
                                                            cluster_ids="cluster_id"))
    return P, T, Mb


# ------------------------------------------------------------------ plot
def plot(P, T):
    plt = setup()
    H = 2.3
    fig = plt.figure(figsize=(FIG_W, H))
    axw, axh, x0s, y0 = 2.85, 1.45, (0.55, 4.1), 0.50
    for k, (layer, _, _, ylab) in enumerate(LAYERS):
        ax = fig.add_axes([x0s[k] / FIG_W, y0 / H, axw / FIG_W, axh / H])
        d = P[P.layer == layer]
        tm = T[T.layer == layer].iloc[0]
        t, m, s = d.time_h.to_numpy(), d.community_mean.to_numpy(), d.community_sd.to_numpy()
        col = COL_LAYER[layer]
        ax.axvspan(tm.rise_time, tm.fall_time, color=COL_FWHM, lw=0, zorder=0)
        ax.fill_between(t, m - s, m + s, color=col, alpha=0.16, lw=0, zorder=1)
        ax.plot(t, d.rop48, color=COL_PARTNER, lw=0.9, zorder=3)
        ax.plot(t, d.rop65, color=COL_GENE, lw=0.9, zorder=3)
        ax.plot(t, m, color=col, lw=1.6, zorder=4)
        ax.axhline(tm.half_level, color=COL_TEXT, lw=0.6, ls=(0, (3, 2)), zorder=2)
        ax.text(0.06, tm.half_level + 0.015, r"half-amplitude level $\eta$", fontsize=5.6,
                color=COL_TEXT, va="bottom")
        ax.set_xlim(0, 6)
        ax.set_ylim(-0.05, 1.18)
        ax.set_xticks(range(7))
        ax.set_yticks([0, 0.5, 1.0])
        ax.set_xlabel("Time (h)")
        ax.set_ylabel(ylab)
        # rise / peak / fall marks along the top
        ytop = 1.10
        for key, name, mk in (("rise_time", "rise", ">"), ("peak_time", "peak", "o"),
                              ("fall_time", "fall", "<")):
            x = tm[key]
            ax.plot([x, x], [-0.05, ytop - 0.04], color=COL_MUTED, lw=0.45, zorder=2)
            ax.scatter([x], [ytop - 0.04], marker=mk, s=9, color=col, zorder=5, lw=0)
        lab = dict(rise_time=("rise", "right"), peak_time=("peak", "center"),
                   fall_time=("fall", "left"))
        for key, (name, ha) in lab.items():
            dx = {"right": -0.06, "center": 0.0, "left": 0.06}[ha]
            ax.text(tm[key] + dx, ytop, f"{name}\n{tm[key]:.2f} h", fontsize=5.4, ha=ha,
                    va="bottom", color=COL_TEXT, linespacing=1.0)
        ax.annotate("", xy=(tm.fall_time, 0.02), xytext=(tm.rise_time, 0.02),
                    arrowprops=dict(arrowstyle="<->", lw=0.6, color=COL_TEXT,
                                    shrinkA=0, shrinkB=0))
        ax.text((tm.rise_time + tm.fall_time) / 2, 0.045, f"FWHM {tm.fwhm:.2f} h", fontsize=5.6,
                ha="center", va="bottom", color=COL_TEXT,
                bbox=dict(fc=COL_FWHM, ec="none", pad=0.6), zorder=6)
        if LETTERS:
            fig.text((x0s[k] - 0.5) / FIG_W, (y0 + axh + 0.27) / H, "AB"[k], fontsize=8,
                     fontweight="bold", va="top")
        title = f"{layer.capitalize()}, community of ROP65 ({int(tm.n_members)} genes)"
        fig.text((x0s[k]) / FIG_W, (y0 + axh + 0.27) / H, title, fontsize=6.8, va="top")
    # legend (shared), under the title line at the right
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    handles = [Line2D([], [], color=COL_LAYER["expression"], lw=1.6, label="community mean"),
               Patch(fc=COL_LAYER["expression"], alpha=0.16, lw=0, label="mean ± SD of members"),
               Patch(fc=COL_FWHM, lw=0, label="FWHM interval (rise to fall)"),
               Line2D([], [], color=COL_GENE, lw=0.9, label=GENE_NAME),
               Line2D([], [], color=COL_PARTNER, lw=0.9, label=PARTNER_NAME)]
    fig.legend(handles=handles, loc="lower center", ncol=5, bbox_to_anchor=(0.5, 0.0),
               fontsize=5.8, columnspacing=1.4, handlelength=1.6)
    return fig
