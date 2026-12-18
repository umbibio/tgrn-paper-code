"""The panels C and F of supp_clock, drawn for the page layout from stored tables.

Code from the figure scripts of the paper: clock_phase_loop() and clock_validation() of
planning/methods_supp_2026-10-25/scripts/render_new.py (see src/tgrn_paper/NOTICE). The drawing code
and the asserts are unchanged. The changes:

- The functions take their tables as arguments and return the figure. The stage writes the files.
  The original read the item tables of the clock figures. The stage makes these tables again from
  data/ (clock_reference_trajectory.py, clock_hours_phase.py, clock_transfer.py, clock_overview.py),
  in the form that the original wrote and read.
- clock_validation(): the library labels come from data/common/factors.csv (factor names and
  aliases, and "WT" for the WT library), in place of the member table supp/_members/datasets.csv of the
  figure build. The check of the stage compares the labels with a copy of that table.
- Removed: the source lists (the page layout records them) and the other panels of render_new.py.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from clock_render_common import C_MUTED, C_THR, FS, FS_S, PHASE_COL, Panel, fmt, mpl


def library_labels(samples, factors_csv) -> pd.Series:
    """Factor name of each library: "WT" for the WT library, else the name before "_RH", with the aliases
    of factors.csv (HP1 is EPL1, MYBX is Cdc5, MYBY is DMAP1)."""
    f = pd.read_csv(factors_csv)
    alias = {}
    for name, al in zip(f["factor"], f["aliases"].fillna("")):
        alias[name] = name
        for a in str(al).split(";"):
            if a.strip():
                alias[a.strip()] = name
    out = {}
    for s in samples:
        raw = "WT" if s == "RH_221220.WT" else s.split("_RH")[0]
        out[s] = "WT" if raw == "WT" else alias.get(raw)
    return pd.Series(out, name="factor")


# ===================================================================================================== supp_clock
def clock_phase_loop(cells, sm, curve, hours, comp, summ, w=64.0, h=60.0):
    """supp_clock C: WT cells on PC1-PC2 colored by the phase label, the clock curve, whole hours and the origin
    (0 h, between C and G1a); the strip below shows the phase composition along assigned time.

    cells: barcode, PC1, PC2 (cells_pc_time.csv.gz). sm: barcode, phase_reference (wt_self_mapping.csv.gz).
    curve: time_h, PC1, PC2 (clock_curve.csv.gz). hours: hour_marks.csv. comp: phase_composition.csv.
    summ: phase_summary.csv."""
    from matplotlib.patches import Rectangle
    plt = mpl()
    sm = sm[["barcode", "phase_reference"]]
    curve = curve[["time_h", "PC1", "PC2"]]
    summ = summ.set_index("phase")
    d = cells.merge(sm, on="barcode", how="left")
    assert d["phase_reference"].notna().all() and len(d) == 6985
    P = Panel(plt, w, h)
    ax = P.ax(9.0, 1.0, w - 10.5, h - 22.5)
    rng = np.random.default_rng(0)
    d = d.iloc[rng.permutation(len(d))]
    ax.scatter(d["PC1"], d["PC2"], c=d["phase_reference"].map(PHASE_COL), s=0.6, lw=0, rasterized=True, alpha=0.8)
    cv = curve.sort_values("time_h")
    ax.plot(np.r_[cv["PC1"], cv["PC1"].iloc[:1]], np.r_[cv["PC2"], cv["PC2"].iloc[:1]], color="#111", lw=0.8)
    for _, r in hours.iterrows():
        if r["hour"] in (0, 6):
            continue
        ax.plot(r["PC1"], r["PC2"], "o", ms=2.6, mfc="white", mec="#111", mew=0.5, zorder=5)
        dx = 3.2 if r["hour"] < 5 else -3.0
        ax.text(r["PC1"] + dx, r["PC2"], f"{int(r['hour'])} h", fontsize=FS_S, ha="left" if dx > 0 else "right",
                va="center", bbox=dict(fc="white", ec="none", pad=0.3, alpha=0.85))
    o = hours[hours["hour"] == 0].iloc[0]
    ax.plot(o["PC1"], o["PC2"], marker="*", ms=7, mfc=C_THR, mec="#111", mew=0.4, zorder=6)
    ax.annotate("origin, 0 h = 6 h\n(C | G1a)", xy=(o["PC1"], o["PC2"]), xytext=(o["PC1"] + 17, o["PC2"] + 9.5),
                fontsize=FS_S, ha="left", va="center", arrowprops=dict(arrowstyle="-", lw=0.45, color="#111"))
    # direction of increasing time: arrow along the curve after the origin
    c2 = cv[(cv["time_h"] > 0.25) & (cv["time_h"] < 0.65)]
    ax.annotate("", xy=(c2["PC1"].iloc[-1], c2["PC2"].iloc[-1]), xytext=(c2["PC1"].iloc[0], c2["PC2"].iloc[0]),
                arrowprops=dict(arrowstyle="-|>", color=C_THR, lw=0.9, mutation_scale=7), zorder=7)
    ax.set_xlabel("PC1")
    ax.set_ylabel("PC2")
    ax.set_aspect("equal", adjustable="datalim")
    ax.set_ylim(-34, 36)
    ax.tick_params(labelsize=5)
    # composition strip along assigned time
    sa = P.ax(9.0, h - 15.0, w - 10.5, 3.0)
    bw = comp["bin_center_h"].diff().median()
    for _, r in comp.iterrows():
        y = 0.0
        for ph in ["G1a", "G1b", "S", "M", "C"]:
            f = r[f"fraction_{ph}"]
            sa.add_patch(Rectangle((r["bin_center_h"] - bw / 2, y), bw, f, fc=PHASE_COL[ph], ec="none"))
            y += f
    sa.set_xlim(0, 6)
    sa.set_ylim(0, 1)
    sa.set_yticks([])
    sa.set_xticks(range(7))
    sa.tick_params(labelsize=5)
    for s in ("left",):
        sa.spines[s].set_visible(False)
    sa.set_xlabel("Assigned time (h); phase composition per 0.25 h", labelpad=1)
    # legend: phases with median times
    x = 9.0
    for ph in ["G1a", "G1b", "S", "M", "C"]:
        P.fig.patches.append(Rectangle(((x) / w, 1 - (h - 0.6) / h), 1.6 / w, 1.6 / h, fc=PHASE_COL[ph], ec="none",
                                       transform=P.fig.transFigure, figure=P.fig))
        P.text(x + 2.0, h - 1.4, f"{ph} {summ.loc[ph, 'median_time_h']:.2f} h", fontsize=FS_S, va="center")
        x += 11.0
    P.text(9.0, h - 4.6, "Phase label (median time):", fontsize=FS_S, color=C_MUTED, va="bottom")
    P.text(0.0, h - 0.0, "", fontsize=1)
    return P.fig


def clock_validation(sm, ret, labels, w=174.0, h=46.0):
    """supp_clock F: WT self-mapping (transferred against reference time; circular error; phase agreement) and the
    share of singlets passing the time-error filter in each of the 22 libraries.

    sm: wt_self_mapping.csv.gz. ret: retained_per_library.csv. labels: library -> factor name.
    Returns the figure and the libraries in the order of the bars."""
    plt = mpl()
    err = float(np.mean(np.abs(sm["circular_difference_h"])))
    agree = float((sm["phase_reference"] == sm["phase_transferred"]).mean())
    assert abs(err - 0.061) < 0.0005 and abs(agree - 0.911) < 0.0005, (err, agree)
    P = Panel(plt, w, h)
    ax = P.ax(9.0, 3.0, 36.0, 34.0)
    H2, xe, ye = np.histogram2d(sm["time_h_reference"], sm["time_h_transferred"], bins=60, range=[[0, 6], [0, 6]])
    from matplotlib.colors import LogNorm
    im = ax.pcolormesh(xe, ye, np.ma.masked_equal(H2.T, 0), cmap="Greys", norm=LogNorm(1, H2.max()),
                       rasterized=True)
    ax.plot([0, 6], [0, 6], color=C_THR, lw=0.5, ls=(0, (3, 2)))
    ax.set_xlim(0, 6)
    ax.set_ylim(0, 6)
    ax.set_xticks(range(7))
    ax.set_yticks(range(7))
    ax.set_aspect("equal")
    ax.set_xlabel("Reference time (h)")
    ax.set_ylabel("Transferred time (h)")
    ax.set_title("WT self-mapping", fontsize=FS, pad=1.5)
    ax.text(0.15, 5.85, f"{fmt(len(sm))} WT cells\nmean |circular difference|\n{err:.3f} h\n"
            f"phase agreement {100 * agree:.1f}%", fontsize=FS_S, va="top", ha="left", linespacing=1.15)
    cax = P.ax(46.5, 8.0, 1.3, 24.0)
    cb = P.fig.colorbar(im, cax=cax)
    cb.set_label("Cells per bin", fontsize=FS_S, labelpad=1)
    cb.ax.tick_params(labelsize=5, width=0.4, length=1.5)
    cb.outline.set_linewidth(0.4)
    # pass rate per library
    ret = ret.copy()
    mem = labels
    ret["label"] = ret["sample"].map(mem)
    assert ret["label"].notna().all()
    ret = ret.sort_values("pct_retained")
    bx = P.ax(66.0, 3.0, w - 67.5, 30.0)
    x = np.arange(len(ret))
    cols = ["#4d4d4d" if l == "WT" else "#8f8d88" for l in ret["label"]]
    bx.bar(x, ret["pct_retained"], width=0.72, color=cols, lw=0)
    bx.set_xticks(x)
    bx.set_xticklabels(ret["label"], rotation=90, fontsize=5)
    bx.set_xlim(-0.6, len(ret) - 0.4)
    bx.set_ylim(80, 100)
    bx.set_yticks([80, 85, 90, 95, 100])
    bx.set_ylabel("Singlets kept,\ntime error < 0.25 h (%)", linespacing=1.1)
    for i, (_, r) in enumerate(ret.iterrows()):
        if r["label"] in ("HDAC3", "SNIP1", "WT"):
            bx.text(i, r["pct_retained"] + 0.3, f"{r['pct_retained']:.1f}", ha="center", va="bottom", fontsize=5)
    tot_s, tot_r = ret["n_singlets"].sum(), ret["n_retained"].sum()
    bx.set_title(f"Transfer to each library: {fmt(tot_r)} of {fmt(tot_s)} singlets kept ({100 * tot_r / tot_s:.1f}%); "
                 "WT: self-mapping", fontsize=FS, pad=1.5)
    return P.fig, ret, (H2, xe, ye), err, agree
