"""Stage 18d: the data panels of three Supplementary Methods figures, with their plotted data.

Figures and panels (outputs/18d_figure_panels_methods/):

  supp_window_de        "Differential expression within time windows": panels A, B, C and D
  supp_cutrun_edges     "CUT&RUN processing, peak calling, peak-gene assignment and the edge rule": panels A, C and E
  supp_sweep_consensus  "Parameter sweep and consensus networks": panels A, B, E, F and G

Each panel gives <figure>_<panel>.pdf, <figure>_<panel>.png and one or more TSV files of the plotted
values, with "#" lines that describe the columns. Panels A and G of supp_sweep_consensus have two
parts each (A_grid and A_size, G_vote and G_support). The drawn schematics (supp_window_de B, the
pooling strip; supp_cutrun_edges B and D) and the GO recall example (supp_sweep_consensus C and D)
are not made.

Most panels are a region of a larger figure of the original build. The stage draws that figure at
its full size with the original code, then writes the region of the panel. The page layout (panel
letters, placement, scale) is not in this repository.

Reads data/ and the outputs of stages 11, 17b and 18a. Run them first. The images use matplotlib
only. They do not need Chrome.

Run: uv run python stages/18d_figure_panels_methods/run.py [--panel NAME ...] [--no-images]
"""
from __future__ import annotations

import argparse
import os
import sys
import tempfile
import time
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "matplotlib-tgrn"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import median_abs_deviation, norm  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import de_timecourse_core as D  # noqa: E402
import sm67_common as C  # noqa: E402

from tgrn_paper.figures.mplpanel import save_panel  # noqa: E402

ROOT = HERE.parents[1]
DATA = ROOT / "data"
OUT = ROOT / "outputs" / "18d_figure_panels_methods"
OUT17B = ROOT / "outputs" / "17b_tables_cutrun"
FIGURES = {
    "supp_window_de": "Differential expression within time windows",
    "supp_cutrun_edges": "CUT&RUN processing, peak calling, peak-gene assignment and the edge rule",
    "supp_sweep_consensus": "Parameter sweep and consensus networks",
}
# panel -> (item of the original build, region in mm from the top-left corner or None for the whole
# figure, PNG dpi, PDF dpi of the rasterized layers). The regions are those of the page layout.
PANELS = {
    "supp_window_de_A": ("de-windows-composition", (2.0, 55.6, 77.0, 116.2), 300, 600),
    "supp_window_de_B": ("de-windows-composition", (84.1, 56.4, 162.4, 107.3), 300, 600),
    "supp_window_de_C": ("windowde_deg_counts", None, 600, 600),
    "supp_window_de_D": ("windowde_de_gate", None, 600, 600),
    "supp_cutrun_edges_A": ("cutrun_library_qc", None, 600, 600),
    "supp_cutrun_edges_C": ("peak-gene-assignment-normalization", (96.0, 46.0, 182.9, 120.6), 600, None),
    "supp_cutrun_edges_E": ("cutrun_edges_2x2", None, 600, 600),
    "supp_sweep_consensus_A_grid": ("parameter-grid", (0.0, 0.0, 182.9, 32.5), 600, None),
    "supp_sweep_consensus_A_size": ("threshold-network-size", None, 600, None),
    "supp_sweep_consensus_B": ("parameter-grid", (0.0, 36.5, 64.0, 104.0), 600, None),
    "supp_sweep_consensus_E": ("pareto-front", (45.5, 0.0, 182.9, 59.7), 600, None),
    "supp_sweep_consensus_F": ("front-parameter-space", (0.0, 0.0, 182.9, 46.5), 600, None),
    "supp_sweep_consensus_G_vote": ("consensus-vote", (0.0, 56.0, 182.9, 128.8), 600, None),
    "supp_sweep_consensus_G_support": ("consensus-support-threshold", (0.0, 0.0, 182.9, 55.5), 600, None),
}
# Full-figure files of the original build (only for --items): PNG dpi, PDF dpi.
ITEM_DPI = {"de-windows-composition": (300, 600), "windowde_deg_counts": (600, 600),
            "windowde_de_gate": (600, 600), "cutrun_library_qc": (600, 600), "cutrun_edges_2x2": (600, 600)}
TF = "AP2XII-8"
EX_SPAN = "150–210 min"
RUN: dict = {"names": list(PANELS), "images": True, "items": None, "emitted": set()}


def emit(item: str, fig) -> None:
    """Write the panels of a figure right after it is drawn, while its style is active, then close it.
    With --items, write the full figure as the original build did."""
    import matplotlib.pyplot as plt
    if item in RUN["emitted"]:
        plt.close(fig)
        return
    RUN["emitted"].add(item)
    if RUN["images"] and RUN["items"]:
        png_dpi, pdf_dpi = ITEM_DPI.get(item, (600, None))
        out = Path(RUN["items"])
        out.mkdir(parents=True, exist_ok=True)
        fig.savefig(out / f"{item}.pdf", **({} if pdf_dpi is None else {"dpi": pdf_dpi}), facecolor="white")
        fig.savefig(out / f"{item}.png", dpi=png_dpi, facecolor="white")
    elif RUN["images"]:
        for n in RUN["names"]:
            it, crop, png_dpi, pdf_dpi = PANELS[n]
            if it == item:
                save_panel(fig, OUT, n, crop_mm=crop, png_dpi=png_dpi, pdf_dpi=pdf_dpi)
    plt.close(fig)


def write_tsv(df: pd.DataFrame, name: str, header: list[str]) -> None:
    """The table as TSV, after "#" lines with the header text."""
    with open(OUT / name, "w", newline="") as fh:
        for line in header:
            fh.write(f"# {line}\n")
        df.to_csv(fh, sep="\t", index=False, lineterminator="\n")


def cached(state: dict, key: str, make):
    """state[key], made by make() on first use."""
    if key not in state:
        state[key] = make()
    return state[key]


def factor_of(dataset: str, aliases: dict[str, str]) -> str:
    """Factor name of a sample: the name before "_RH", with the aliases of factors.csv (HP1 is EPL1)."""
    raw = dataset.split("_RH")[0]
    return aliases.get(raw, raw)


def factor_aliases() -> dict[str, str]:
    f = pd.read_csv(DATA / "common" / "factors.csv")
    out = {}
    for name, al in zip(f.factor, f.aliases.fillna("")):
        for a in str(al).split(";"):
            if a.strip():
                out[a.strip()] = name
    return out


# ================================================================ supp_window_de
def window_de_ab(state: dict) -> None:
    import de_windows_composition as W
    c = W.compute()
    t = W.tables(c)
    fig = W.figure(c)
    emit("de-windows-composition", fig)
    print(f"supp_window_de A, B: cells KD {c['n1']:,}, WT {c['n2']:,} (checked against "
          f"{c['check'].relative_to(ROOT)}); window 150-210 min: {c['ex'].n_kd} KD, {c['ex'].n_wt} WT")
    write_tsv(t["segments"], "supp_window_de_A.tsv", [
        "supp_window_de (Differential expression within time windows), panel A, top: cells per 15 min segment of transferred time, AP2XII-8 (KD) and WT.",
        "Cells: singlets with time error < 0.25 h (2,891 KD and 6,924 WT cells). The 150-210 min window is shaded.",
        "segment_start_min, segment_end_min: the segment (min). n_kd, n_wt: KD and WT cells in the segment.",
    ])
    write_tsv(t["windows"], "supp_window_de_A_windows.tsv", [
        "supp_window_de (Differential expression within time windows), panel A, bottom: the 24 windows of 60 min, as four sets of six windows. Set s starts at 15 (s - 1) min.",
        "window_set: set 1 to 4. start_min, end_min: the window (min, wraps at 360). n_kd, n_wt: KD and WT cells in the window.",
        "center_h: window center (h). example: the 150-210 min window of set 3 (highlighted).",
    ])
    write_tsv(t["window_cells_umap"], "supp_window_de_B.tsv", [
        "supp_window_de (Differential expression within time windows), panel B: the cells of WT and of AP2XII-8 in the shared UMAP of Fig 2, with the cells of the 150-210 min window highlighted.",
        "condition: WT or AP2XII-8. barcode: cell barcode. time_h: transferred time (h). in_window: the cell is in the 150-210 min window.",
        "umap1, umap2: UMAP coordinates. Cells with no coordinates in the shared UMAP are not drawn and not listed.",
    ])
    write_tsv(t["counts"], "supp_window_de_B_counts.tsv", [
        "supp_window_de (Differential expression within time windows), panel B: the cell counts of the titles.",
        "n_cells: cells of the DE cell set. n_with_umap: cells with UMAP coordinates (drawn). n_window: cells of the 150-210 min window. n_window_with_umap: those with coordinates (orange).",
    ])


def deg_window_counts() -> pd.DataFrame:
    """DEGs up and down per factor and window, from the 21 pooled time-window tables (as window_counts.csv)."""
    aliases = factor_aliases()
    cols = ["contrast", "gene_ids", "p_adj", "Qbar", "pct_expr_cnd", "pct_expr_ref", "V_between_frac"]
    wins = []
    for f in sorted((DATA / "de" / "pooled20").glob(f"*.{D.ANNOT}.de_pooled_time.csv.gz")):
        dataset = f.name.split(".filtered10")[0]
        t = pd.read_csv(f, comment="#", usecols=cols)
        w = D.window_counts(t)
        w.insert(0, "dataset", dataset)
        w.insert(0, "factor", factor_of(dataset, aliases))
        wins.append(w)
    wins = pd.concat(wins, ignore_index=True)
    assert len(wins) == 21 * 24
    cols = ["factor", "dataset", "window_set", "start_min", "end_min", "center_h", "phase", "n_up", "n_down"]
    return wins[cols].rename(columns={"center_h": "window_center_h", "n_up": "n_deg_up", "n_down": "n_deg_down"})


def window_de_c(state: dict) -> None:
    import render_new as R
    wc = deg_window_counts()
    emit("windowde_deg_counts", R.windowde_deg_counts(wc))
    tot = wc.n_deg_up + wc.n_deg_down
    print(f"supp_window_de C: 21 factors x 24 windows, {tot.min():,} to {tot.max():,} DEGs per window")
    write_tsv(wc, "supp_window_de_C.tsv", [
        "supp_window_de (Differential expression within time windows), panel C: time-course DEGs of each factor in each of the 24 windows, down (blue) and up (red) in the KD.",
        "DEG: p_adj < 0.05, |Qbar| > 1, detection fraction > 0.05, in the pooled time-window table of the factor.",
        "Rows of the panel: the factors in the order of the sample names (as listed here). dataset: the sample. window_set, start_min, end_min, window_center_h: the window. phase: WT phase of the window center.",
        "n_deg_up, n_deg_down: DEGs up and down in the KD.",
    ])


def gene_window_gates() -> tuple[pd.DataFrame, int, int]:
    """The DE gate, the CUT&RUN gate and the edges of AP2XII-8 for each gene and window (as
    gene_window_gates.csv.gz), from grn_tf_de_gated.csv.gz of stage 18a. The bound genes are
    calculated again from the peak-gene table and checked. Returns the table, the genes with a peak
    (assigned) and the bound genes."""
    S = C.REP_SET
    cr = pd.read_csv(C.CNR_TABLE.format(q=S["q"]))
    a = cr[cr.factor_name == TF].set_index("gene_id")
    x = a.signal_value
    z = (x - x.median()) / (1.4826 * median_abs_deviation(x))
    bound = set(a.index[(x > 0) & (z > norm.ppf(1 - S["crci"] / 100))])
    t = pd.read_csv(C.CACHE / "grn_tf_de_gated.csv.gz")
    assert set(t.gene_ids[t.peak_pass]) == bound & set(t.gene_ids) and set(t.gene_ids[t.peak]) <= set(a.index)
    assert (t.edge == (t.DE & t.peak_pass)).all()
    g = pd.DataFrame(dict(factor=TF, window_center_h=t.time, window_span=t.time.map(C.span_of_center),
                          gene_id=t.gene_ids, qbar=t.Qbar, fdr=t.p_adj, detection_fraction_pi=t.pct_expr_high,
                          t_pooled=t.t_pooled, de_gate=t.DE, bound=t.peak_pass, edge=t.edge))
    # the stored AP2XII-8 network: edges per window and sign (grn_rep_tf_per_window.csv of stage 18a)
    ref = pd.read_csv(C.CACHE / "grn_rep_tf_per_window.csv").sort_values("time").reset_index(drop=True)
    e = g[g.edge]
    pos = e[e.qbar < 0].groupby("window_center_h").size().reindex(ref.time, fill_value=0)
    neg = e[e.qbar > 0].groupby("window_center_h").size().reindex(ref.time, fill_value=0)
    assert (pos.to_numpy() == ref.pos.to_numpy()).all() and (neg.to_numpy() == ref.neg.to_numpy()).all()
    return g, len(a), len(bound)


def table_2x2(g: pd.DataFrame, n_assigned: int, n_bound: int) -> pd.Series:
    """The genes of the 150-210 min window: bound or not against DE gate passed or not (as
    example_window_2x2.csv of the original build)."""
    S = C.REP_SET
    w = g[g.window_span == EX_SPAN]
    de, b = w.de_gate, w.bound
    cells = dict(
        tested=len(w), bound=int(b.sum()), not_bound=int((~b).sum()), de=int(de.sum()), not_de=int((~de).sum()),
        edges=int((de & b).sum()), edges_positive=int((de & b & (w.qbar < 0)).sum()),
        edges_negative=int((de & b & (w.qbar > 0)).sum()), bound_no_response=int((b & ~de).sum()),
        de_only=int((de & ~b).sum()), neither=int((~de & ~b).sum()))
    assert cells["edges"] + cells["bound_no_response"] + cells["de_only"] + cells["neither"] == cells["tested"]
    return pd.Series(dict(factor=TF, window_center_h=w.window_center_h.iloc[0], window_span=EX_SPAN, **cells,
                          peak_call_q=float(S["q"]), effect_size_floor_L=S["lfc"], detection_floor_P=S["pct"],
                          low_signal_trim_c=S["crci"], assigned_genes=n_assigned, bound_genes=n_bound))


def window_de_d(state: dict) -> None:
    import render_new as R
    g, n_assigned, n_bound = cached(state, "gates", gene_window_gates)
    tab = table_2x2(g, n_assigned, n_bound)
    emit("windowde_de_gate", R.windowde_de_gate(g, tab))
    w = g[g.window_span == EX_SPAN].reset_index(drop=True)
    L, P, F = tab.effect_size_floor_L, tab.detection_floor_P, 0.05
    fdr_ok, lfc_ok, pi_ok = w.fdr <= F, w.qbar.abs() >= L, w.detection_fraction_pi >= P
    funnel = pd.DataFrame([
        ("tested", len(w)), ("fdr_le_0.05", int(fdr_ok.sum())), ("and_abs_qbar_ge_L", int((fdr_ok & lfc_ok).sum())),
        ("and_pi_ge_P", int((fdr_ok & lfc_ok & pi_ok).sum())), ("passed_down_in_kd", int((w.de_gate & (w.qbar < 0)).sum())),
        ("passed_up_in_kd", int((w.de_gate & (w.qbar > 0)).sum())),
        ("fdr_and_L_passed_pi_below_P", int((fdr_ok & lfc_ok & ~pi_ok).sum()))], columns=["step", "genes"])
    print(f"supp_window_de D: {len(w):,} genes tested, {int(w.de_gate.sum()):,} pass the DE gate")
    write_tsv(w, "supp_window_de_D.tsv", [
        "supp_window_de (Differential expression within time windows), panel D: the DE gate of the edge rule for AP2XII-8 in the 150-210 min window, at the representative setting (q = 0.075, L = 0.25, P = 0.05, c = 95).",
        "One row per gene tested in the window. qbar: pooled log2 FC (KD vs WT). fdr: p_adj. detection_fraction_pi: max of the KD and WT detection fractions. t_pooled: pooled t.",
        "de_gate: fdr <= 0.05, |qbar| >= L, pi >= P and |t_pooled| >= 2 (the |t| cut removes no gene). bound: CUT&RUN gate passed. edge: de_gate and bound.",
        "Volcano: x qbar, y -log10 fdr (capped at 30). Histogram: pi of the genes that pass the FDR and L floors.",
    ])
    write_tsv(funnel, "supp_window_de_D_counts.tsv", [
        "supp_window_de (Differential expression within time windows), panel D: the counts of the gate (right) and of the labels.",
    ])


# ================================================================ supp_cutrun_edges
def library_qc_rows() -> tuple[pd.DataFrame, pd.DataFrame]:
    """One row per CUT&RUN library at q = 0.075 (the library of the network and the other libraries of
    each factor), from the tables of stage 17b. Returns the rows and the network libraries (net) with
    the column names of the original tables."""
    def read(name):
        return pd.read_csv(OUT17B / f"{name}.tsv", sep="\t", comment="#")
    smp, alt, sel = read("cutrun_samples"), read("cutrun_not_selected"), read("cutrun_selection_check")
    sel = sel[sel["q"] == 0.075].set_index("Factor")
    net = smp.set_index("Factor").rename(columns={
        "Library": "Run", "Fragments": "Q0075_Treatment_Total_Allowed_Fragments", "FRiP": "Q0075_Treatment_FRiP",
        "Peaks q0.075": "Q0075_Called_Peaks"})
    assert len(net) == 21 and len(sel) == 21 and (net["Control fragments"] == 772541).all()
    rows = []
    for f, r in net.iterrows():
        rows.append(dict(factor=f, run=r["Run"], kind="chosen", frag=r["Q0075_Treatment_Total_Allowed_Fragments"],
                         frip=r["Q0075_Treatment_FRiP"], snr=sel.loc[f, "SNR ratio"],
                         peaks=r["Q0075_Called_Peaks"], cand=True))
        assert sel.loc[f, "Selected"] == r["Run"]
    for _, r in alt.iterrows():
        rows.append(dict(factor=r["Factor"], run=r["Not selected"], kind=r["Kind"], frag=r["Fragments"],
                         frip=r["FRiP"], snr=r["SNR ratio"], peaks=r["Peaks"], cand=r["In candidate set"] == "yes"))
    return pd.DataFrame(rows), net


def cutrun_a(state: dict) -> None:
    import render_new as R
    d, net = library_qc_rows()
    emit("cutrun_library_qc", R.cutrun_library_qc(d, net))
    order = net.sort_values("Q0075_Called_Peaks", ascending=False).index.tolist()
    t = d.copy()
    t.insert(0, "x", t.factor.map({f: i for i, f in enumerate(order)}))
    t["marker"] = np.where(t.kind == "chosen", "library used in the networks",
                           np.where(t.cand, "other candidate library", "not a candidate"))
    t = t.rename(columns={"run": "library", "frag": "fragments", "snr": "snr_ratio", "cand": "candidate"})
    t = t.sort_values(["x", "kind"], key=lambda s: s if s.name == "x" else s.ne("chosen"), kind="stable")
    print(f"supp_cutrun_edges A: {int((t.kind == 'chosen').sum())} network libraries, "
          f"{int((t.kind != 'chosen').sum())} other libraries")
    write_tsv(t, "supp_cutrun_edges_A.tsv", [
        "supp_cutrun_edges (CUT&RUN processing, peak calling, peak-gene assignment and the edge rule), panel A: QC of each CUT&RUN library at peak-call q = 0.075 against IgG, from the tables cutrun_samples, cutrun_not_selected and cutrun_selection_check (stage 17b).",
        "x: column of the factor (0 at the left; factors by the peaks of the network library, most first). library: library name. kind: chosen (the library of the network) or the kind of the other library.",
        "fragments: unique fragments. frip: fraction of reads in peaks. snr_ratio: SNR of the library divided by the SNR of its control. peaks: peaks called at q = 0.075.",
        "candidate: the library is a candidate for the network. marker: the symbol in the panel. The dotted line is the IgG_CnR control (772,541 fragments).",
    ])


def cutrun_c(state: dict) -> None:
    import peak_gene_assignment as P
    d, n_peaks = P.load()
    t = P.tables(d, n_peaks)
    emit("peak-gene-assignment-normalization", P.figure(d, n_peaks))
    s = t["peak_gene_signal"]
    m = s[s.factor == "MYB3"]
    print(f"supp_cutrun_edges C: MYB3 {len(m)} target genes, {int(m.trimmed.sum())} trimmed")
    write_tsv(m, "supp_cutrun_edges_C.tsv", [
        "supp_cutrun_edges (CUT&RUN processing, peak calling, peak-gene assignment and the edge rule), panel C: MYB3 at peak-call q = 0.075. One row per target gene: the fold enrichment x of the assigned peak (histogram), its robust z and the normalized signal s.",
        "trimmed: z <= -1.645, removed by the low-signal trim c = 95 (dark bars, listed at the right). edges_removed_by_trim: edges of the representative network that the trim removes (c = 95 against c = 100).",
        "gene_name: name in the gene annotation (empty when none). The panel lists the trimmed genes by name, else by gene ID.",
    ])
    write_tsv(t["peak_file_summary"][t["peak_file_summary"].factor == "MYB3"], "supp_cutrun_edges_C_summary.tsv", [
        "supp_cutrun_edges (CUT&RUN processing, peak calling, peak-gene assignment and the edge rule), panel C: the statistics of the MYB3 peak file. median_x: median line. trim_x: dashed line (x at z = -1.645).",
        "robust_sd_x: 1.4826 x MAD of x. cap_u: median + 2 robust SD (not drawn in this panel). genes_trimmed: trimmed target genes.",
    ])


def cutrun_e(state: dict) -> None:
    import render_new as R
    g, n_assigned, n_bound = cached(state, "gates", gene_window_gates)
    tab = table_2x2(g, n_assigned, n_bound)
    emit("cutrun_edges_2x2", R.cutrun_edges_2x2(tab))
    print(f"supp_cutrun_edges E: {tab.tested:,} genes tested, {tab.edges} edges "
          f"({tab.edges_positive} positive, {tab.edges_negative} negative)")
    write_tsv(tab.to_frame().T, "supp_cutrun_edges_E.tsv", [
        "supp_cutrun_edges (CUT&RUN processing, peak calling, peak-gene assignment and the edge rule), panel E: AP2XII-8, the genes tested in the 150-210 min window (center 3.00 h), bound or not (CUT&RUN gate) against passing the DE gate or not, at the representative setting.",
        "edges: bound and DE. edges_positive, edges_negative: edges with a gene down (activation) and up (repression) in the KD. bound_no_response: bound, not DE. de_only: DE, not bound. neither: not bound, not DE.",
        "assigned_genes: genes with an AP2XII-8 peak in their promoter window (q = 0.075). bound_genes: those that pass the low-signal trim.",
    ])


# ================================================================ supp_sweep_consensus
def sweep_a(state: dict) -> None:
    import parameter_grid as PG
    import threshold_network_size as TN
    d = cached(state, "grid", C.load_grid)
    t = PG.tables(d)
    emit("parameter-grid", PG.figure(d))
    lv = t["edges_per_level"][["threshold", "level", "representative_level"]]
    write_tsv(lv, "supp_sweep_consensus_A_grid.tsv", [
        "supp_sweep_consensus (Parameter sweep and consensus networks), panel A, top: the levels of the four thresholds (5 x 7 x 9 x 2 = 630 networks).",
        "threshold: peak-call q, effect-size floor L, detection floor P, low-signal trim c. representative_level: the level of the representative setting (black box).",
    ])
    o, g = TN.load()
    tt = TN.tables(o, g)
    emit("threshold-network-size", TN.figure(o, g))
    write_tsv(tt["one_at_a_time"], "supp_sweep_consensus_A_size.tsv", [
        "supp_sweep_consensus (Parameter sweep and consensus networks), panel A, bottom: edges of the network when one threshold moves and the other three stay at the representative setting (q = 0.075, L = 0.25, P = 0.05, c = 95).",
        "threshold, level: the threshold that moves and its level. representative_setting: the ring. edges, target_genes, factors: size of the network.",
    ])
    a = tt["all_settings"].copy()
    a["x_jitter"] = np.random.default_rng(0).uniform(-0.32, 0.32, len(g))
    write_tsv(a, "supp_sweep_consensus_A_size_all.tsv", [
        "supp_sweep_consensus (Parameter sweep and consensus networks), panel A, bottom right: the edges of all 630 settings of the grid.",
        "x_jitter: horizontal position of the point (uniform, numpy seed 0). representative_setting: the ring.",
    ])
    print(f"supp_sweep_consensus A: {len(lv)} levels, {len(o)} one-at-a-time networks, {len(a)} settings")


def sweep_b(state: dict) -> None:
    import parameter_grid as PG
    d = cached(state, "grid", C.load_grid)
    if "parameter-grid" not in RUN["emitted"]:
        emit("parameter-grid", PG.figure(d))
    t = PG.tables(d)["grid_networks"]
    print(f"supp_sweep_consensus B: {len(t)} networks, {t.edges.min():,} to {t.edges.max():,} edges")
    write_tsv(t, "supp_sweep_consensus_B.tsv", [
        "supp_sweep_consensus (Parameter sweep and consensus networks), panel B: target genes against edges of the 630 networks of the grid, colored by the effect-size floor L.",
        "The dotted line is the union of the target genes over all 630 networks (5,373 genes). representative_setting: the ring.",
    ])


def sweep_e(state: dict) -> None:
    import pareto_front as PF
    d, nd = PF.compute()
    t = PF.tables(d, nd)["front_membership"]
    emit("pareto-front", PF.figure(d))
    print(f"supp_sweep_consensus E: {len(t)} networks, {int(t.on_front.sum())} on the front")
    write_tsv(t, "supp_sweep_consensus_E.tsv", [
        "supp_sweep_consensus (Parameter sweep and consensus networks), panel E: the 630 networks in the three pairwise views of the objectives reach, one-step stability and GO recall.",
        "on_front: front member (orange), else dominated (gray). n_dominating_networks: networks that dominate this one (0 on the front). representative_setting: the ring.",
    ])


def sweep_f(state: dict) -> None:
    import front_parameter_space as FP
    d = C.load_front()
    t = FP.tables(d)["front_members_per_level"]
    emit("front-parameter-space", FP.figure(d))
    print(f"supp_sweep_consensus F: {len(t)} levels")
    write_tsv(t, "supp_sweep_consensus_F.tsv", [
        "supp_sweep_consensus (Parameter sweep and consensus networks), panel F: front members at each level of each threshold (bars).",
        "expected: 61 / number of levels of the threshold (black line). grid_networks: networks of the grid at the level. representative_level: boxed on the axis.",
    ])


def sweep_g(state: dict) -> None:
    import consensus_support_threshold as CS
    import consensus_vote as CV
    c = CV.compute()
    t = CV.tables(c)
    emit("consensus-vote", CV.figure(c))
    write_tsv(t["example_edges"], "supp_sweep_consensus_G_vote.tsv", [
        "supp_sweep_consensus (Parameter sweep and consensus networks), panel G, top: six AP2XII-8 edges in the window 120-180 min (center 2.50 h) against the 61 front members.",
        "support_of_61: front members that carry the edge. verdict: kept when the support is at least 31. consensus_weight: mean weight over the carrying members (kept edges only).",
        "member_weight_min, member_weight_max: range of the weights. present_*: the members that carry the edge are those with q >= present_from_peak_call_q, L <= present_up_to_L, P <= present_up_to_P and c in present_at_c.",
        "qbar, detection_fraction_pi: the DE values of the gene in the window. reason: the text under the gene name.",
    ])
    write_tsv(t["example_edges_by_member"], "supp_sweep_consensus_G_vote_members.tsv", [
        "supp_sweep_consensus (Parameter sweep and consensus networks), panel G, top: the tiles of the six rows. carries_edge: the member carries the edge (filled tile). member_weight: its weight.",
    ])
    write_tsv(t["front_members_order"], "supp_sweep_consensus_G_vote_order.tsv", [
        "supp_sweep_consensus (Parameter sweep and consensus networks), panel G, top: the 61 front members (columns), ordered by q, then L, P and c. The four strips show the thresholds of each member.",
        "representative_setting: the boxed column.",
    ])
    S, hist, curve, m, ws = CS.load()
    ts = CS.tables(S, hist, curve, m, ws)
    emit("consensus-support-threshold", CS.figure(S, hist, curve, m, ws))
    write_tsv(ts["support_histogram"], "supp_sweep_consensus_G_support.tsv", [
        "supp_sweep_consensus (Parameter sweep and consensus networks), panel G, bottom left: support (of 61 front members) of the 442,326 candidate edges.",
        "kept_at_50pct: support >= 31 (orange). The dotted lines are the 33% and 67% thresholds (support 21 and 41).",
    ])
    write_tsv(ts["support_threshold_curve"], "supp_sweep_consensus_G_support_curve.tsv", [
        "supp_sweep_consensus (Parameter sweep and consensus networks), panel G, bottom middle and right: edges and target genes kept against the minimum support. The points mark 33%, 50% and 67% (support 21, 31 and 41).",
    ])
    print(f"supp_sweep_consensus G: {len(t['example_edges'])} example edges; "
          f"{int(hist[hist.support >= 31].edges.sum()):,} edges kept at 50%")


STEPS = {
    "supp_window_de_A": window_de_ab, "supp_window_de_B": window_de_ab, "supp_window_de_C": window_de_c,
    "supp_window_de_D": window_de_d, "supp_cutrun_edges_A": cutrun_a, "supp_cutrun_edges_C": cutrun_c,
    "supp_cutrun_edges_E": cutrun_e, "supp_sweep_consensus_A_grid": sweep_a, "supp_sweep_consensus_A_size": sweep_a,
    "supp_sweep_consensus_B": sweep_b, "supp_sweep_consensus_E": sweep_e, "supp_sweep_consensus_F": sweep_f,
    "supp_sweep_consensus_G_vote": sweep_g, "supp_sweep_consensus_G_support": sweep_g,
}


def expand(names: list[str] | None) -> list[str]:
    """Panel names, from panel names, short panel names (supp_sweep_consensus_A) or figure keys."""
    if not names:
        return list(PANELS)
    out = []
    for n in names:
        hits = [p for p in PANELS if p == n or p.startswith(n + "_")]
        if not hits:
            raise SystemExit(f"unknown panel or figure: {n}. Choose from: {', '.join(list(FIGURES) + list(PANELS))}")
        out += [p for p in hits if p not in out]
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", action="append", metavar="NAME",
                    help="make only this panel or figure (repeat for more), for example supp_window_de_C or "
                         "supp_cutrun_edges")
    ap.add_argument("--no-images", action="store_true", help="write the TSV files only, no PDF or PNG")
    ap.add_argument("--items", metavar="DIR", help=argparse.SUPPRESS)   # maintainers: full figures, see NOTES.md
    args = ap.parse_args(argv)
    names = expand(args.panel)
    RUN.update(names=names, images=not args.no_images, items=args.items)
    OUT.mkdir(parents=True, exist_ok=True)

    import matplotlib

    from tgrn_paper.figures.fonts import mpl_family, ttf_path
    print(f"matplotlib {matplotlib.__version__}; font {mpl_family()} ({ttf_path() or 'not found'})")
    C.LETTERS = D.LETTERS = bool(args.items)
    t0 = time.time()
    state: dict = {}
    done = set()
    for n in names:
        step = STEPS[n]
        if step not in done:
            step(state)
            done.add(step)
    print(f"wrote {OUT.relative_to(ROOT)}/ in {time.time() - t0:.0f} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
