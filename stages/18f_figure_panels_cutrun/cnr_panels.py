"""Fig 3A (CUT&RUN signal around the TSS of the 21 factors) and the CUT&RUN peaks and target genes per
factor (cnr_counts, panel B of an earlier layout of Fig 3).

Code from the figure script of the paper: fig3/scripts/build_cnr_panels.py, with the factor names of
fig2/scripts/factor_names.py. See src/tgrn_paper/NOTICE.

Inputs (data/cnr/):

  mtx_nodups/<sample>.nodups.TSS_mtx.gz   deepTools computeMatrix reference-point matrices of the 21
      network libraries: TSS -2 kb to +2 kb, 10 bp bins (400), "missing data as zero" false. 8,778
      gene rows each, in the same order in all 21 files. The 600 rows on KE* scaffolds are dropped,
      which leaves the 8,178 genes of TSS_1000bpUp_1000bpDown.bed. The other NaN values (77 bins in
      2 genes) are bins past a chromosome end. They are left out of the statistics (nan-aware), not
      set to zero.
  peakcalls/2026-08-11_nodups_q0.075_fe1.0/<sample>_Vs_IgG_CnR_peaks.narrowPeak   MACS2 peaks against
      IgG_CnR. n_peaks = the rows (one row per peak).
  qc/macs2_peaks_2026-08-11_nodups_q0.075_fe1.0_all_peak_calling_qc.csv   Called_Peaks of each peak
      file (a check of n_peaks).
  network_CnR_2026-08-11_nodups_q0.075_fe1.0.csv.gz   the factor -> gene table of the network (promoter
      overlap, TSS +/- 1 kb). n_genes = the unique genes of a factor. Checked here against a new
      derivation: the genes whose TSS +/- 1 kb window (TSS_1000bpUp_1000bpDown.bed) overlaps a peak by
      at least 1 bp.

Normalization of Fig 3A: for each factor, every gene row is divided by one number, the flank level =
the mean of the all-gene MEDIAN profile over |d| >= 1.5 kb (the outer 50 bins on each side). The y axis
is "signal / flank", shared by the 21 plots. Line = median over the target genes, band = interquartile
range over the target genes (per bin), gray line = median over all 8,178 genes.

Changes from the original script:
  - The absolute paths are replaced by paths in data/. The QC table is read from data/cnr/qc/ (the
    same bytes as the copy in the peak-call folder). factors.csv is data/common/factors.csv.
  - Only the placed variant of panel A is kept (fig3_cnr_tss_bg: the target genes over all genes).
    The all-gene variant (fig3_cnr_tss) and the IgG variant (--with-igg, fig3_cnr_tss_bg_igg) are
    not placed and are not made. tss_figure() therefore always draws the background line, and the
    IgG branches are removed. The calculation and the drawing code are otherwise unchanged.
  - The check of each gene set against <sample>_Vs_IgG_CnR_peaks.promoter_intersections.tsv is not
    kept (those files are not in the bundle). The new derivation of each gene set from the peaks and
    the TSS windows is kept.
  - load_tss() also returns the per-bin values before the clip of the plot, for the TSV files.
  - No command-line options. The SVG and HTML outputs are not written. The factor order is "peaks"
    (the default and the order of the placed panel).
"""
from __future__ import annotations

import glob
import gzip
import json
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go

from tgrn_paper.figures import kaleido_compat  # noqa: F401
from tgrn_paper.figures.fonts import PLOTLY_FONT as FONT

ROOT = Path(__file__).resolve().parents[2]
CNR = ROOT / "data" / "cnr"
RUN = "2026-08-11_nodups_q0.075_fe1.0"
# TSS matrix set for panel A: directory + filename pattern (deduplicated reads).  The file stem
# (<sample>) is the filename minus MTX_SUFFIX; the header sample label is <sample>.nodups.
MTX_DIR = CNR / "mtx_nodups"
MTX_SUFFIX = ".nodups.TSS_mtx.gz"
MTX_LABEL_SUFFIX = ".nodups"
MTX_GLOB = str(MTX_DIR / f"*{MTX_SUFFIX}")
MTX_SKIP_STEMS = {"IgG_CnR"}  # control track, not a factor (not in the bundle)
PEAK_DIR = CNR / "peakcalls" / RUN
QC_CSV = CNR / "qc" / f"macs2_peaks_{RUN}_all_peak_calling_qc.csv"
NET_CSV = CNR / f"network_CnR_{RUN}.csv.gz"
TSS_BED = CNR / "TSS_1000bpUp_1000bpDown.bed"
FACTORS_CSV = ROOT / "data" / "common" / "factors.csv"
PROMOTER_W = 1000
DROP_PREFIX = "KE"            # KE* scaffolds: dropped everywhere

# fig2/scripts/factor_names.py: raw name as it appears in the data-file prefixes -> canonical display name
CANONICAL_NAME = {
    "HP1": "EPL1",
    "MYBX": "Cdc5",
    "MYBY": "DMAP1",
}


def display_name(raw: str) -> str:
    """Canonical name to show a reader, for a raw on-disk factor name."""
    return CANONICAL_NAME.get(raw, raw)


# ---------------------------------------------------------------------------
# print geometry (1 layout px = 1/96 in = 0.75 pt); panels are placed 1:1
# ---------------------------------------------------------------------------
IMG_SCALE = 3.2
FS_TICK_PT = 6.0
FS_LABEL_PT = 6.0
FS_TITLE_PT = 6.5
LETTER_BOX_PX = 14 / 0.75     # 18.7 px white panel-letter box, top-left corner

COL_TEXT = "#1a1a1a"
COL_TEXT_SEC = "#555555"
COL_LINE = "#2a6fb0"
COL_BAND = "rgba(42,111,176,0.22)"
COL_GUIDE = "rgba(0,0,0,0.30)"
COL_AXIS = "#888888"
COL_BG = "#a3a3a3"            # background (all genes) curve
COL_PEAKS = "#2a6fb0"
COL_GENES = "#1b8a6b"

# ---- panel A: 7 x 3 grid ---------------------------------------------------
A_W, A_H = 416, 200           # 4.333 x 2.083 in
A_MARGIN = dict(l=27, r=3, t=3, b=23)
A_COLS, A_ROWS = 7, 3
A_HGAP = 4                    # px between cells
A_VGAP = 2                    # px between a cell's x axis and the next title band
A_TITLE_PX = 12               # title band above each cell's plot box
FLANK_KB = 1.5
A_YRANGE_BG = (0.0, 16.0)     # target genes: band/line above are clipped + flagged "\u2191 max"
A_YTICKS = (1, 4)             # nothing near the top: keeps the letter box clear

# ---- panel B: labels | peaks | genes -----------------------------------------
B_W, B_H = 208, 200           # 2.167 x 2.083 in
B_MARGIN = dict(l=2, r=2, t=13, b=23)
B_LABEL_PX = 42               # factor-name column
B_GAP_PX = 12                 # between the two bar columns
B_XMAX = 6.1                  # log10 axis end: room for the value text
B_BAR_FRAC = 0.62             # bar thickness, in row units


def pt_px(pt):
    return round(pt * 4 / 3, 2)


# ===========================================================================
# factor names
# ===========================================================================
SUFFIX_RE = re.compile(r"(_Intracellular)?(_CnR)?(_rep\d)?(-V5|-Ty)?$")
EXTRA_CANONICAL = {"AP2XII2": "AP2XII-2"}   # the V5 line drops the hyphen


def canonical_factor(sample: str, canon: set[str]) -> str:
    """Canonical factors.csv name for a CUT&RUN sample label."""
    stem = SUFFIX_RE.sub("", sample)
    name = EXTRA_CANONICAL.get(stem, display_name(stem))
    if name not in canon:
        raise KeyError(f"{sample!r} -> {name!r} is not a canonical factor name")
    return name


def load_canonical() -> set[str]:
    fac = pd.read_csv(FACTORS_CSV)
    return set(fac["factor"])


# ===========================================================================
# data
# ===========================================================================
def read_mtx(path):
    with gzip.open(path, "rt") as fh:
        hdr = json.loads(fh.readline()[1:])
    assert hdr["upstream"] == [2000] and hdr["downstream"] == [2000] and hdr["bin size"] == [10]
    assert hdr["ref point"] == ["TSS"]
    df = pd.read_csv(path, sep="\t", skiprows=1, header=None, na_values=["nan", "NaN"])
    assert df.shape[1] == 6 + 400, df.shape
    return hdr["sample_labels"][0], df


def load_targets():
    """{canonical factor: set of q0.075 promoter-assigned target genes}."""
    net = pd.read_csv(NET_CSV, usecols=["factor_name", "gene_id"])
    return {f: set(g) for f, g in net.groupby("factor_name").gene_id}


def load_tss(canon, targets):
    """{factor: dict(sample, file, n_total, n_kept, med, q25, q75, flank, t_med, t_q25, t_q75)}.

    med/q25/q75 are per-bin (nan-aware) median and quartiles over all chromosome
    genes.  flank = mean of the all-gene median profile over |d| >= FLANK_KB.
    The same statistics over the factor's target genes are added as t_med/t_q25/t_q75,
    divided by the *same* all-gene flank scalar so both curves share one scale.
    """
    x = (np.arange(400) - 200 + 0.5) * 10 / 1000       # bin centres, kb
    flank = np.abs(x) >= FLANK_KB
    out, genes_ref = {}, None
    files = sorted(glob.glob(MTX_GLOB))
    for fp in files:
        sample = os.path.basename(fp)[: -len(MTX_SUFFIX)]
        if sample in MTX_SKIP_STEMS:
            continue
        label, df = read_mtx(fp)
        assert label == sample + MTX_LABEL_SUFFIX, (fp, label)
        f = canonical_factor(sample, canon)
        keep = ~df[0].astype(str).str.startswith(DROP_PREFIX)
        dk = df[keep]
        g = tuple(dk[3])
        if genes_ref is None:
            genes_ref = g
        assert g == genes_ref, f"{fp}: gene rows differ from the other matrices"
        m = dk.iloc[:, 6:].to_numpy(float)
        med = np.nanmedian(m, axis=0)
        q25, q75 = np.nanpercentile(m, [25, 75], axis=0)
        fl = float(med[flank].mean())
        assert fl > 0 and (med[flank] > 0).all(), f"{f}: zero all-gene median in the flank"
        out[f] = dict(sample=sample, file=os.path.basename(fp), n_total=len(df),
                      n_kept=int(keep.sum()), n_nan_kept=int(np.isnan(m).sum()),
                      n_nan_genes=int(np.isnan(m).any(axis=1).sum()),
                      med=med / fl, q25=q25 / fl, q75=q75 / fl, flank=fl)
        sel = dk[3].isin(targets[f]).to_numpy()
        assert sel.sum() == len(targets[f]), f"{f}: targets missing from the matrix"
        mt = m[sel]
        out[f].update(n_targets=int(sel.sum()), t_med=np.nanmedian(mt, axis=0) / fl,
                      t_q25=np.nanpercentile(mt, 25, axis=0) / fl,
                      t_q75=np.nanpercentile(mt, 75, axis=0) / fl)
    return x, out, genes_ref


def tss_windows():
    bed = pd.read_csv(TSS_BED, sep="\t", header=None,
                      names=["chrom", "start", "end", "gene_id", "score", "strand"])
    assert ((bed.end - bed.start) == 2 * PROMOTER_W).all()
    return bed


def promoter_genes(peaks: pd.DataFrame, bed: pd.DataFrame) -> set[str]:
    """Genes whose TSS +/- PROMOTER_W window overlaps >= 1 bp of a peak."""
    hits = set()
    for ch, g in bed.groupby("chrom"):
        p = peaks[peaks.chrom == ch]
        if p.empty:
            continue
        ov = ((p.start.to_numpy()[:, None] < g.end.to_numpy()[None, :])
              & (p.end.to_numpy()[:, None] > g.start.to_numpy()[None, :]))
        hits |= set(g.gene_id.to_numpy()[ov.any(axis=0)])
    return hits


def load_counts(canon, tss):
    net = pd.read_csv(NET_CSV)
    qc = pd.read_csv(QC_CSV)
    qc = qc[qc.Peak_Call_Type == "narrowPeak"].set_index("Peak_File")
    bed = tss_windows()
    rows = []
    for pf, sub in net.groupby("peaks_file"):
        sample = pf.split("_Vs_")[0]
        f = canonical_factor(sample, canon)
        names = set(sub.factor_name)
        assert names == {f}, (pf, names, f)          # table already canonical
        assert tss[f]["sample"] == sample, (f, tss[f]["sample"], sample)
        pk = pd.read_csv(PEAK_DIR / pf, sep="\t", header=None).iloc[:, :3]
        pk.columns = ["chrom", "start", "end"]
        n_all = len(pk)
        pk = pk[~pk.chrom.astype(str).str.startswith(DROP_PREFIX)]
        assert not pk.duplicated().any(), pf
        genes = set(sub.gene_id)
        assert len(genes) == len(sub), f"{pf}: duplicated gene rows"
        assert promoter_genes(pk, bed) == genes, f"{pf}: re-derived w{PROMOTER_W} overlap differs"
        assert int(qc.loc[pf, "Called_Peaks"]) == n_all, pf
        rows.append(dict(factor=f, sample=sample,
                         tss_file=tss[f]["file"], peaks_file=pf,
                         assignment_file=os.path.basename(NET_CSV),
                         n_peaks=len(pk), n_peaks_incl_scaffolds=n_all,
                         n_genes=len(genes),
                         n_tss_rows_total=tss[f]["n_total"], n_tss_rows_kept=tss[f]["n_kept"],
                         tss_flank_level=round(tss[f]["flank"], 4),
                         tss_max_enrichment=round(float(tss[f]["med"].max()), 3)))
    tab = pd.DataFrame(rows)
    assert len(tab) == 21 and set(tab.factor) == set(tss), sorted(set(tss) ^ set(tab.factor))
    return tab


def factor_order(tab, how="peaks"):
    if how == "alpha":
        return sorted(tab.factor, key=str.lower)
    return list(tab.sort_values(["n_peaks", "n_genes", "factor"],
                                ascending=[False, False, True]).factor)


# ===========================================================================
# panel A
# ===========================================================================
def tss_figure(x, tss, order):
    """Panel A (the placed variant fig3_cnr_tss_bg): foreground = the factor's q0.075
    promoter-assigned target genes (line = median, band = IQR), with the all-gene median
    drawn behind it in grey."""
    yrange = A_YRANGE_BG
    pw = A_W - A_MARGIN["l"] - A_MARGIN["r"]
    ph = A_H - A_MARGIN["t"] - A_MARGIN["b"]
    cw = (pw - (A_COLS - 1) * A_HGAP) / A_COLS
    rh = (ph - (A_ROWS - 1) * A_VGAP) / A_ROWS          # title band + plot box
    box_h = rh - A_TITLE_PX
    assert cw >= 45 and box_h >= 40, (cw, box_h)

    fig = go.Figure()
    layout, annos, shapes = {}, [], []
    for k, f in enumerate(order):
        r, c = divmod(k, A_COLS)
        ax = "" if k == 0 else str(k + 1)
        x0 = c * (cw + A_HGAP) / pw
        x1 = x0 + cw / pw
        top = ph - r * (rh + A_VGAP)                     # px from plot-area bottom
        y1 = (top - A_TITLE_PX) / ph
        y0 = (top - rh) / ph
        d = tss[f]
        fig.add_trace(go.Scatter(
            x=x, y=d["med"], mode="lines", line=dict(color=COL_BG, width=1, simplify=False),
            showlegend=False, xaxis=f"x{ax}", yaxis=f"y{ax}",
            hovertemplate=f"{f}, all genes<br>%{{x:.2f}} kb: %{{y:.2f}}x flank<extra></extra>"))
        d = dict(med=d["t_med"], q25=d["t_q25"], q75=d["t_q75"])
        ymax = float(max(np.nanmax(d["q75"]), np.nanmax(d["med"])))
        if ymax > yrange[1]:                             # clip for display, and say so
            d = {k: np.minimum(v, yrange[1]) for k, v in d.items() if k in ("med", "q25", "q75")}
            annos.append(dict(xref=f"x{ax} domain", yref=f"y{ax} domain", x=1, y=1,
                              xanchor="right", yanchor="top", showarrow=False,
                              text=f"\u2191 {ymax:.0f}", bgcolor="rgba(255,255,255,0.85)",
                              borderpad=0,
                              font=dict(size=pt_px(FS_LABEL_PT), color=COL_TEXT_SEC,
                                        family=FONT)))
        fig.add_trace(go.Scatter(
            x=np.r_[x, x[::-1]], y=np.r_[d["q75"], d["q25"][::-1]], fill="toself",
            fillcolor=COL_BAND, line=dict(width=0, simplify=False), hoverinfo="skip", showlegend=False,
            xaxis=f"x{ax}", yaxis=f"y{ax}"))
        fig.add_trace(go.Scatter(
            x=x, y=d["med"], mode="lines", line=dict(color=COL_LINE, width=1, simplify=False),
            showlegend=False, xaxis=f"x{ax}", yaxis=f"y{ax}",
            hovertemplate=f"{f}<br>%{{x:.2f}} kb: %{{y:.2f}}x flank<extra></extra>"))
        bottom_row = r == A_ROWS - 1 or k + A_COLS >= len(order)
        layout[f"xaxis{ax}"] = dict(
            domain=[max(0.0, x0), min(1.0, x1)], anchor=f"y{ax}", range=[-2, 2], tickvals=[-2, -1, 0, 1, 2],
            ticktext=["", "\u22121", "0", "+1", ""], showticklabels=bottom_row, ticks="outside",
            ticklen=2, tickwidth=0.5, tickcolor=COL_AXIS, showline=True, linewidth=0.5,
            linecolor=COL_AXIS, showgrid=False, zeroline=False, fixedrange=True,
            tickfont=dict(size=pt_px(FS_TICK_PT)))
        layout[f"yaxis{ax}"] = dict(
            domain=[max(0.0, y0), min(1.0, y1)], anchor=f"x{ax}", range=list(yrange), tickvals=list(A_YTICKS),
            showticklabels=c == 0, ticks="outside" if c == 0 else "", ticklen=2,
            tickwidth=0.5, tickcolor=COL_AXIS, showline=True, linewidth=0.5,
            linecolor=COL_AXIS, showgrid=False, zeroline=False, fixedrange=True,
            tickfont=dict(size=pt_px(FS_TICK_PT)))
        # guides: flank level (y = 1) and the TSS (x = 0)
        shapes.append(dict(type="line", xref=f"x{ax}", yref=f"y{ax}", x0=-2, x1=2, y0=1, y1=1,
                           line=dict(color=COL_GUIDE, width=0.5, dash="2px,1.5px"), layer="below"))
        shapes.append(dict(type="line", xref=f"x{ax}", yref=f"y{ax} domain", x0=0, x1=0, y0=0,
                           y1=1, line=dict(color="rgba(0,0,0,0.12)", width=0.5), layer="below"))
        annos.append(dict(xref="paper", yref="paper", x=x0, y=y1, xanchor="left",
                          yanchor="bottom", yshift=1.5, showarrow=False, text=f,
                          font=dict(size=pt_px(FS_TITLE_PT), color=COL_TEXT, family=FONT)))
    # shared axis titles, in the margins
    annos.append(dict(xref="paper", yref="paper", x=0.5, y=0, yshift=-12, xanchor="center",
                      yanchor="top", showarrow=False, text="distance to TSS (kb)",
                      font=dict(size=pt_px(FS_LABEL_PT), color=COL_TEXT, family=FONT)))
    annos.append(dict(xref="paper", yref="paper", x=0, xshift=-A_MARGIN["l"] + 1,
                      y=0.5, xanchor="left", yanchor="middle", textangle=-90, showarrow=False,
                      text="CUT&RUN signal / flank",
                      font=dict(size=pt_px(FS_LABEL_PT), color=COL_TEXT, family=FONT)))
    # key, right-aligned on the x-title line of the bottom margin
    fs = pt_px(FS_LABEL_PT)
    items = [(COL_LINE, "q0.075 targets (median, IQR)", None), (COL_BG, "all 8,178 genes (median)", None)]
    key_w, key_gap, item_gap = 9, 3, 16
    xr = 1.0
    for col, txt, style in items[::-1]:
        w_txt = 0.47 * fs * len(txt)
        annos.append(dict(xref="paper", yref="paper", x=xr, y=0, yshift=-12, xanchor="right",
                          yanchor="top", showarrow=False, text=txt,
                          font=dict(size=fs, color=COL_TEXT, family=FONT)))
        xs = xr - (w_txt + key_gap) / pw
        line = dict(color=col, width=1.5)
        if style:
            line.update(style)
        shapes.append(dict(type="line", xref="paper", yref="paper", x0=xs - key_w / pw, x1=xs,
                           y0=-(12 + 5.5) / ph, y1=-(12 + 5.5) / ph, line=line))
        xr = xs - item_gap / pw
    annos[-len(items) - 2]["x"] = 0.0                 # x title -> left, clear of the key
    annos[-len(items) - 2]["xanchor"] = "left"
    fig.update_layout(
        width=A_W, height=A_H, margin=dict(**A_MARGIN, autoexpand=False),
        paper_bgcolor="white", plot_bgcolor="white", showlegend=False,
        font=dict(family=FONT, color=COL_TEXT, size=pt_px(FS_TICK_PT)),
        annotations=annos, shapes=shapes, **layout,
        meta=dict(order=order, flank_kb=FLANK_KB, band="IQR over genes",
                  line="median over genes", rows="chromosome genes only (KE* dropped)"),
    )
    return fig


# ===========================================================================
# panel B
# ===========================================================================
def fmt_n(n):
    return f"{n:,}"


def counts_figure(tab, order):
    t = tab.set_index("factor").loc[order]
    n = len(order)
    pw = B_W - B_MARGIN["l"] - B_MARGIN["r"]
    colw = (pw - B_LABEL_PX - B_GAP_PX) / 2
    ph = B_H - B_MARGIN["t"] - B_MARGIN["b"]
    row_px = ph / n
    assert row_px >= 7.5, row_px
    doms = [(B_LABEL_PX / pw, (B_LABEL_PX + colw) / pw),
            ((B_LABEL_PX + colw + B_GAP_PX) / pw, 1.0)]
    y = np.arange(n)[::-1]                               # first factor on top
    fig = go.Figure()
    annos = []
    fs = pt_px(FS_LABEL_PT)
    for i, (col, colr, head) in enumerate((("n_peaks", COL_PEAKS, "CUT&RUN peaks"),
                                            ("n_genes", COL_GENES, "target genes"))):
        ax = "" if i == 0 else "2"
        v = t[col].to_numpy()
        fig.add_trace(go.Bar(
            x=np.log10(v), y=y, orientation="h", width=B_BAR_FRAC, marker_color=colr,
            marker_line_width=0, constraintext="none", text=["\u2009" + fmt_n(k) for k in v], textposition="outside",
            textfont=dict(size=fs, color=COL_TEXT_SEC, family=FONT), cliponaxis=False,
            customdata=v, xaxis=f"x{ax}", yaxis=f"y{ax}", showlegend=False,
            hovertext=order, hovertemplate="%{hovertext}: %{customdata:,}<extra>" + head + "</extra>"))
        annos.append(dict(xref=f"x{ax} domain", yref="paper", x=0, y=1, yshift=1,
                          xanchor="left", yanchor="bottom", showarrow=False, text=head,
                          font=dict(size=pt_px(FS_TITLE_PT), color=COL_TEXT, family=FONT)))
    for yy, f in zip(y, order):
        annos.append(dict(xref="paper", yref="y", x=doms[0][0], xshift=-3, y=yy, xanchor="right",
                          yanchor="middle", showarrow=False, text=f,
                          font=dict(size=fs, color=COL_TEXT, family=FONT)))
    annos.append(dict(xref="paper", yref="paper", x=0.5 * (doms[0][0] + doms[1][1]), y=0,
                      yshift=-12, xanchor="center", yanchor="top", showarrow=False,
                      text=f"per factor (q < 0.075; promoter = TSS ±{PROMOTER_W // 1000} kb)",
                      font=dict(size=fs, color=COL_TEXT_SEC, family=FONT)))
    xax = dict(range=[0, B_XMAX], tickvals=[0, 1, 2, 3, 4], tickangle=0,
               ticktext=["1", "", "100", "", "10k"], ticks="outside", ticklen=2,
               tickwidth=0.5, tickcolor=COL_AXIS, showline=True, linewidth=0.5,
               linecolor=COL_AXIS, showgrid=True, gridcolor="rgba(0,0,0,0.08)", gridwidth=0.5,
               zeroline=False, fixedrange=True, tickfont=dict(size=pt_px(FS_TICK_PT)))
    yax = dict(range=[-0.6, n - 0.4], visible=False, fixedrange=True)
    fig.update_layout(
        width=B_W, height=B_H, margin=dict(**B_MARGIN, autoexpand=False),
        paper_bgcolor="white", plot_bgcolor="white", showlegend=False, bargap=0,
        font=dict(family=FONT, color=COL_TEXT, size=pt_px(FS_TICK_PT)),
        xaxis=dict(domain=list(doms[0]), anchor="y", **xax),
        xaxis2=dict(domain=list(doms[1]), anchor="y2", **xax),
        yaxis=dict(anchor="x", **yax), yaxis2=dict(anchor="x2", **yax),
        annotations=annos,
        meta=dict(order=order, run=RUN, x="log10 count"),
    )
    return fig, row_px


def build():
    """The data of both panels, as main() of the original script computes them:
    (x, tss, genes, tab, order). tab is the per-factor table of fig3_cnr_counts.csv, in panel order."""
    assert min(FS_TICK_PT, FS_LABEL_PT, FS_TITLE_PT) >= 6.0
    assert A_W + B_W <= 624
    canon = load_canonical()
    x, tss, genes = load_tss(canon, load_targets())
    tab = load_counts(canon, tss)
    order = factor_order(tab, "peaks")
    tab = tab.set_index("factor").loc[order].reset_index()
    return x, tss, genes, tab, order
