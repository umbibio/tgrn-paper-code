"""Time windows and cell-cycle composition of AP2XII-8 against WT.

Code from the figure scripts of the paper: supp/scripts/build_de_windows_composition.py (see
src/tgrn_paper/NOTICE). The calculations and the drawing code are unchanged. The changes:

- The cells (singlets with time error < 0.25 h) come from data/scrna/annotations and
  data/scrna/doublets, as in the original. The original checked them against the cell table of the
  per-seed DE run (AP2XII-8.stage5_cells.csv.gz). That check reads the table of stage 18b when it is
  there, else the stored copy of the table in data/reference/seminar/.
- The original also checked the cell counts against a member table of the figure folder. Here the
  counts are fixed values (2,891 KD and 6,924 WT cells).
- The UMAP coordinates are data/scrna/umap/shared_umap_cells.csv.gz (the file of Fig 2).
- main() is split into compute(), tables() and figure().
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

import de_timecourse_core as D

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
CSV = DATA / "scrna"
UMAP = CSV / "umap" / "shared_umap_cells.csv.gz"
CELLS_18B = ROOT / "outputs" / "18b_de_perseed_ap2xii8" / "AP2XII-8.stage5_cells.csv.gz"
CELLS_STORED = DATA / "reference" / "seminar" / "AP2XII-8.stage5_cells.csv.gz"
ID = "de-windows-composition"
WT_DATASET = "RH_221220.WT"
COL_WIN = "#d08a1e"           # the example window (as in de-partition-pooling)
COL_BG = "#d9d9d9"
EX_START, EX_END = 150, 210
EX_SET = 3


def load_cells(dataset):
    ann = pd.read_csv(CSV / "annotations" / f"{dataset}.filtered10.annotations.{D.ANNOT}.csv.gz", index_col=0)
    dbl = pd.read_csv(CSV / "doublets" / f"{dataset}.filtered10.doublets.csv.gz", index_col=0)
    df = ann.join(dbl[["singlet"]], how="left")
    df = df[df["singlet"].fillna(False).astype(bool) & (df["time_error"] < 0.25)]
    return df[["time", "time_error"]].copy()


def window_label(t_min, s):
    """Window of set s (1-4) holding a cell at t_min: sets start at 15 (s-1) + 60 j min."""
    off = 15 * (s - 1)
    a = (np.floor(((t_min - off) % 360) / 60) * 60 + off) % 360
    return a.astype(int), ((a + 60) % 360).astype(int)


def compute():
    """The cells, the 0.5 h bins, the 15 min segments, the 24 windows and the UMAP cells."""
    kd = load_cells(D.EX_DATASET)
    wt = load_cells(WT_DATASET)
    assert len(kd) == 2891 and len(wt) == 6924
    # cross-check with the per-seed re-run cell table (cells and window labels)
    ref_path = CELLS_18B if CELLS_18B.is_file() else CELLS_STORED
    ref = pd.read_csv(ref_path, index_col=0)
    for df, b in ((kd, "KD"), (wt, "WT")):
        r = ref[ref.batch == b].copy()
        r.index = r.index.str.replace(f"_{b}$", "", regex=True)
        assert set(r.index) == set(df.index), b
        r = r.loc[df.index]
        assert np.allclose(r.time, df.time)
        for s in range(1, 5):
            a, e = window_label(df.time.to_numpy() * 60, s)
            lab = [f"{x:03d}m_to_{(x + 60 if x + 60 == 360 else y):03d}m" for x, y in zip(a, e)]
            assert (r[f"interval_{s}"].to_numpy() == np.array(lab)).all(), (b, s)
            df[f"set{s}_start"] = a

    # ---- a: 0.5 h bins -------------------------------------------------------------
    edges = np.arange(0, 6.01, 0.5)
    k1 = np.histogram(kd.time % 6, edges)[0]
    k2 = np.histogram(wt.time % 6, edges)[0]
    n1, n2 = len(kd), len(wt)
    p1, p2 = k1 / n1, k2 / n2
    lr = np.log(p1 / p2)
    se = np.sqrt(1 / k1 - 1 / n1 + 1 / k2 - 1 / n2)
    z = stats.norm.ppf(0.975)
    bins = pd.DataFrame(dict(bin_start_h=edges[:-1], bin_end_h=edges[1:], n_kd=k1, n_wt=k2, share_kd=p1,
                             share_wt=p2, log2_ratio=lr / np.log(2), ci95_lo=(lr - z * se) / np.log(2),
                             ci95_hi=(lr + z * se) / np.log(2)))
    # ---- b: 15 min segments and windows ----------------------------------------------
    sedges = np.arange(0, 361, 15)
    seg = pd.DataFrame(dict(segment_start_min=sedges[:-1], segment_end_min=sedges[1:],
                            n_kd=np.histogram((kd.time * 60) % 360, sedges)[0],
                            n_wt=np.histogram((wt.time * 60) % 360, sedges)[0]))
    wins = []
    for s in range(1, 5):
        for j in range(6):
            a = (15 * (s - 1) + 60 * j) % 360
            wins.append(dict(window_set=s, start_min=a, end_min=(a + 60) % 360,
                             n_kd=int((kd[f"set{s}_start"] == a).sum()), n_wt=int((wt[f"set{s}_start"] == a).sum())))
    wins = pd.DataFrame(wins)
    wins["center_h"] = ((wins.start_min + 30) % 360) / 60
    wins["example"] = (wins.start_min == EX_START) & (wins.window_set == EX_SET)
    assert wins.n_kd.sum() == 4 * n1 and wins.n_wt.sum() == 4 * n2
    ex = wins[wins.example].iloc[0]
    assert (ex.n_kd, ex.n_wt) == (635, 1220)

    # ---- c: stored-embedding UMAP -------------------------------------------------------
    u = pd.read_csv(UMAP, index_col=0)
    um = {}
    counts = []
    for name, df, raw in (("WT", wt, "RH"), (D.EX_FACTOR, kd, "AP2XII-8")):
        key = df.index + "_" + raw
        j = u.reindex(key)
        has = j.UMAP1.notna().to_numpy()
        inwin = (df[f"set{EX_SET}_start"] == EX_START).to_numpy()
        um[name] = pd.DataFrame(dict(condition=name, barcode=df.index, time_h=df.time.to_numpy(),
                                     in_window=inwin, umap1=j.UMAP1.to_numpy(), umap2=j.UMAP2.to_numpy()))[has]
        counts.append(dict(condition=name, n_cells=len(df), n_with_umap=int(has.sum()),
                           n_window=int(inwin.sum()), n_window_with_umap=int((inwin & has).sum())))
    counts = pd.DataFrame(counts)

    return dict(kd=kd, wt=wt, edges=edges, sedges=sedges, p1=p1, p2=p2, n1=n1, n2=n2, bins=bins, seg=seg,
                wins=wins, ex=ex, um=um, counts=counts, check=ref_path)


def tables(c):
    """time_bins, segments, windows, window_cells_umap and counts, as in the original."""
    bins, seg, wins, um, counts = (c[k].copy() for k in ("bins", "seg", "wins", "um", "counts"))
    bins.insert(0, "factor", D.EX_FACTOR)
    seg.insert(0, "factor", D.EX_FACTOR)
    wins.insert(0, "factor", D.EX_FACTOR)
    counts.insert(0, "factor", D.EX_FACTOR)
    return dict(time_bins=bins, segments=seg, windows=wins, window_cells_umap=pd.concat(um.values()),
                counts=counts)


def figure(c):
    kd, wt, edges, sedges, p1, p2, n1, n2, bins, seg, wins, ex, um, counts = (
        c[k] for k in ("kd", "wt", "edges", "sedges", "p1", "p2", "n1", "n2", "bins", "seg", "wins", "ex", "um",
                       "counts"))
    plt = D.setup_mpl()
    from matplotlib.patches import Patch, Rectangle
    from matplotlib.lines import Line2D
    FW, FH = 6.5, 4.75
    fig = plt.figure(figsize=(FW, FH))

    def box(x, y, w, h, **kw):
        return fig.add_axes([x / FW, y / FH, w / FW, h / FH], **kw)

    # a, left: shares
    ax = box(0.45, 2.85, 2.55, 1.55)
    c = (edges[:-1] + edges[1:]) / 2
    bw = 0.2
    ax.bar(c - bw / 2, p2 * 100, width=bw, color=D.COL_WT, lw=0, label=f"WT ({D.fmt(n2)} cells)")
    ax.bar(c + bw / 2, p1 * 100, width=bw, color=D.COL_KD, lw=0, label=f"{D.EX_FACTOR} ({D.fmt(n1)} cells)")
    ax.axhline(100 / 12, color="#777777", lw=0.5, ls=":", zorder=0)
    ax.text(6, 100 / 12 + 0.25, "uniform", fontsize=D.FS, color=D.COL_MUTED, ha="right", va="bottom")
    ax.set_xlim(0, 6)
    ax.set_xticks(range(7))
    ax.set_ylim(0, 14)
    ax.set_xlabel("transferred time (h)")
    ax.set_ylabel("cells per 0.5 h bin (%)")
    ax.legend(loc="upper left", ncol=2, handlelength=1.0, columnspacing=1.2, borderaxespad=0.1)
    D.letter(fig, ax, "A", dx_pt=-26)
    # a, right: log2 ratio
    ax = box(3.75, 2.85, 2.55, 1.55)
    ax.axhline(0, color="#444444", lw=0.5)
    ax.errorbar(c, bins.log2_ratio, yerr=[bins.log2_ratio - bins.ci95_lo, bins.ci95_hi - bins.log2_ratio],
                fmt="o", ms=2.6, color=D.COL_KD, elinewidth=0.7, capsize=1.2, capthick=0.6)
    ax.set_xlim(0, 6)
    ax.set_xticks(range(7))
    ax.set_ylim(-1, 1)
    ax.set_xlabel("transferred time (h)")
    ax.set_ylabel("log$_2$ (KD share / WT share)")
    ax.text(0.02, 0.97, "95% CI", transform=ax.transAxes, va="top", fontsize=D.FS, color=D.COL_MUTED)

    # b: segments + windows
    ax = box(0.45, 1.42, 2.55, 0.95)
    for col, cnd, lab in ((D.COL_WT, "n_wt", "WT"), (D.COL_KD, "n_kd", D.EX_FACTOR)):
        y = seg[cnd].to_numpy()
        ax.stairs(y, sedges / 60, color=col, lw=0.9, label=lab, baseline=None)
    ax.axvspan(EX_START / 60, EX_END / 60, color=COL_WIN, alpha=0.18, lw=0, zorder=0)
    ax.set_xlim(0, 6)
    ax.set_ylim(0, 500)
    ax.set_xticks(range(7))
    ax.set_xticklabels([])
    ax.set_ylabel("cells per 15 min")
    ax.legend(loc="upper left", ncol=2, handlelength=1.2, borderaxespad=0.1, columnspacing=1.0)
    ax.text(EX_END / 60 + 0.08, 490, f"150–210 min window\n{ex.n_kd} KD, {D.fmt(ex.n_wt)} WT cells",
            fontsize=D.FS, va="top", ha="left", color=D.COL_TEXT)
    D.letter(fig, ax, "B", dx_pt=-26)
    axw = box(0.45, 0.42, 2.55, 0.86)
    for s in range(1, 5):
        yy = 4 - s
        for _, w in wins[wins.window_set == s].iterrows():
            a, e = w.start_min / 60, w.start_min / 60 + 1
            col = COL_WIN if w.example else "#c6dbef"
            for lo, hi in ((a, min(e, 6)), (0, e - 6) if e > 6 else (None, None)):
                if lo is None or hi <= lo:
                    continue
                axw.add_patch(Rectangle((lo + 0.012, yy + 0.12), hi - lo - 0.024, 0.76, facecolor=col,
                                        edgecolor="none"))
    axw.set_xlim(0, 6)
    axw.set_ylim(0, 4)
    axw.set_yticks([3.5, 2.5, 1.5, 0.5])
    axw.set_yticklabels([f"set {s}" for s in range(1, 5)])
    axw.tick_params(axis="y", length=0)
    axw.spines["left"].set_visible(False)
    axw.set_xticks(range(7))
    axw.set_xlabel("transferred time (h)")

    # c: UMAP
    allu = pd.concat(um.values())
    pad = 0.4
    lim = ((allu.umap1.min() - pad, allu.umap1.max() + pad), (allu.umap2.min() - pad, allu.umap2.max() + pad))
    for i, name in enumerate(["WT", D.EX_FACTOR]):
        d = um[name]
        ax = box(3.55 + i * 1.45, 0.42, 1.38, 1.80)
        ax.scatter(d.umap1[~d.in_window], d.umap2[~d.in_window], s=0.6, color=COL_BG, lw=0, rasterized=True)
        ax.scatter(d.umap1[d.in_window], d.umap2[d.in_window], s=0.9, color=COL_WIN, lw=0, rasterized=True)
        ax.set_xlim(*lim[0])
        ax.set_ylim(*lim[1])
        ax.set_aspect("equal", adjustable="box")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_xlabel("UMAP 1")
        if i == 0:
            ax.set_ylabel("UMAP 2")
            D.letter(fig, ax, "C", dx_pt=-16, dy_pt=28)
        cnt = counts.set_index("condition").loc[name]
        ax.set_title(f"{name}\n{D.fmt(cnt.n_window_with_umap)} of {D.fmt(cnt.n_with_umap)} cells", pad=2)
    fig.legend(handles=[Line2D([], [], marker="o", ls="", ms=3, color=COL_WIN, label="cells of the 150–210 min window"),
                        Line2D([], [], marker="o", ls="", ms=3, color=COL_BG, label="other cells of the library")],
               loc="lower left", bbox_to_anchor=(3.55 / FW, 2.27 / FH), ncol=2, handletextpad=0.2,
               columnspacing=1.0, borderaxespad=0)
    return fig
