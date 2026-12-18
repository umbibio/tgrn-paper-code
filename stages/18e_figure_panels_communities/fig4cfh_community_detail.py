"""Fig 4C, 4F and 4H (Fig 5D, 5G and 5I before the v8 manuscript): the regulatory detail of communities
rea002, rea009 and rea028.

A copy of the parts of tgrn-figures fig4/scripts/build_community_detail.py that the placed panels
use (build_rop65_narrow for rea002, Fig 4C, and build_onepage for rea009 and rea028, Fig 4F and 4H),
see NOTICE. Each panel: the significant regulator tests (factor x time, fdr < 0.05) of the
community, its mean expression profile as a strip, and a header with the size, the gene and the top
GO or hyperLOPIT term. Changes to the copy:

  * The community tables come from assets.py (made again from data/communities and the GO table).
  * The two colors and the color scale of de_palette.py (tgrn-figures/scripts) are copied here.
  * build_onepage makes only the panels asked for (cids, with the output names base_of), and no IMF
    placeholder image.
  * The figure is written with common.export_plotly.
"""
import json
import re

import pandas as pd
import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from reportlab.pdfbase.pdfmetrics import stringWidth

import assets as A
import fig4_layout as L1  # one-page Figure 5 geometry (detail stack = STACK5_H px)
from common import OUT, export_plotly
from fig_fonts import PLOTLY_FONT, RL_FONT, register_reportlab  # Arial
register_reportlab()                     # stringWidth(..., RL_FONT / "Arial-Bold") = Arial metrics

ARM = "rea"

COMMUNITIES = [
    dict(cluster_id="rea002", gene="TGME49_305270"),
    dict(cluster_id="rea009", gene="TGME49_308010"),
    dict(cluster_id="rea028", gene="TGME49_213950"),
    # candidates below: scanned all rea communities' significant (fdr<0.05) regulation tests for
    # a rich pattern (many significant timepoints) driven by a small, specific set of factors -
    # "specific" = low mean breadth (the factor hits few other communities), not just few factors,
    # since the hub factors (HDAC3/MORC/Cdc5/AP2X-7) are significant almost everywhere and so aren't
    # distinguishing even when only 1-2 of them show up for a given community
    dict(cluster_id="rea100", gene=None),  # single factor AP2XI-4 (hits only 26/108 communities), 14/24 timepoints
    dict(cluster_id="rea061", gene=None),  # AP2X-7 + Cdc5, 19 significant timepoints, has a compartment hit
    dict(cluster_id="rea023", gene=None),  # Cdc5/HDAC3/MORC, richest of the three (25 tests, best fdr ~3e-24), 2 GO hits
]

PRINT_TRIO = [c["cluster_id"] for c in COMMUNITIES[:3]]

# ---------------------------------------------------------------------------
# Physical print geometry (Cell Press figure guidelines)
# ---------------------------------------------------------------------------
PX_PER_IN = 96.0


def pt_px(points):
    """Plotly layout-px value that prints at `points` pt (1 px = 0.75 pt)."""
    return round(points * 4.0 / 3.0, 2)


# B/C/D occupy the right column of the 6.5 x 7.10 in artwork block; the three
# stacked panels plus the two gaps between them add up to STACK_H_PX, which is
# the height of panel A (PANEL_H_PX in build_profiles.py).
PANEL_W_PX = 268             # 2.792 in

MARGIN_L = 48                # factor tick labels ("AP2VIII-7" at 7 pt)
MARGIN_R = 4
MARGIN_T = 40                # legend row + community label line
MARGIN_B = 34                # time tick labels + "time (h)" axis title
HEAT_PX = 16                 # mean-expression heatmap strip
SPACER_PX = 26               # between communities in the multi-community variants
SUBPLOT_GAP_PX = 6           # regulation scatter <-> enrichment column
MAIN_PX = 104                # regulation scatter (0-6 h)
DEFAULT_PITCH = 12.0         # px per factor row, non-print variants
IMG_SCALE = 3.2              # 96 px/in * 3.2 = 307 dpi (>= the 300 dpi minimum)
IMF_SLOT_IN = 1.1            # IMF placeholder: square, side length in inches
FS_TERM_PT = 6.0             # top-term line under the community/gene header (== 6 pt floor: the
                              # longest label, "Gene set: daughter cell budding (endodyogeny)",
                              # only clears the _1page header budget at this size)
LABEL_GAP_PX = 2             # vertical gap between stacked header/term/legend lines

# ---------------------------------------------------------------------------
# "_1page" variant (fig4_layout.py): the three _print_imf-style panels
# (enrichment folded into the title) at DETAIL_W px, stacked to exactly
# STACK5_H px (Figure 5 D/F/H; 460 px = TOP_H on the old Figure 4 page, with
# 3 px / 2 px looser header margins). Decoupled from STACK_H_PX / build_profiles.PANEL_H_PX: only the
# top panel carries the legend, only the bottom one the time axis, so the
# upper two get 4 px bottom margins instead of 34 px and the factor rows get
# the height back.
# ---------------------------------------------------------------------------
ONEPAGE_HEAT_PX = 13
ONEPAGE_MARGIN_T_LEGEND = 42  # legend line + header + term line (top panel only; legend top ~41 px above the plot)
ONEPAGE_MARGIN_T = 30         # header + term line (header top 28 px above the plot)
ONEPAGE_MARGIN_B_INNER = 3    # panels without the time axis
ONEPAGE_MARGIN_B_LAST = 25    # time tick labels + "time (h)"
ONEPAGE_FACTOR_PT = 6.0       # factor tick labels (6.5-7 pt labels touch at the ~7.2 px row pitch)
ONEPAGE_HEADER_X = 22         # header lines start right of the panel letter box, using the left margin
ONEPAGE_MARGIN_L = 40         # y-axis factor labels are set at ONEPAGE_FACTOR_PT (6 pt); the widest
                              # label across rea002/009/028 ("AP2VIII-7") is ~34.2 px there, so 40 px
                              # leaves ~6 px for the tick mark, vs. the default MARGIN_L=48 sized for
                              # the 7 pt labels the non-1page variants use

# ---- type scale, expressed in printed points ----
FS_TITLE_PT = 8.5            # on-screen variants only
FS_FACTOR_PT = 7.0           # densest label class in this panel: per-factor y ticks
FS_TICK_PT = 7.0             # time (h) ticks
FS_AXIS_TITLE_PT = 7.0
FS_COMMUNITY_PT = 8.0        # bold community / gene label above each scatter
FS_GENE_PT = 6.0             # TGME49 id folded into the header, in a smaller span (== 6 pt floor:
                              # needed so the 3-digit "· NNN genes (" prefix + full gene id both
                              # fit the narrow _1page header budget without truncating the id)
FS_LEGEND_PT = 7.0
FS_ENRICH_PT = 6.5           # GO / localization callout labels (wrapped to the column)
COL_GRID = "#e4e0d5"
COL_TEXT = "#0b0b0b"
COL_TEXT_SEC = "#52514e"
# Shared DE palette "P1" (ColorBrewer; chosen 2026-10-01 for all differential-expression
# visuals): activated / high = Blues-7 dark, repressed / low = Reds-7 dark. Set
# LEGACY_REG_COLORS = True to restore the previous violet/red dots and blue strip.
LEGACY_REG_COLORS = False
# de_palette.py (tgrn-figures/scripts): activated / repressed, and the S1 expression scale
P1_ACT = "#2171b5"
P1_REP = "#cb181d"
# expression strip: S1 (lighter RdBu-7 ends), chosen 2026-10-01 to match Fig1B
EXPR_SCALE_S1 = [[i / 6, c] for i, c in enumerate(["#d6604d", "#f4a582", "#fddbc7", "#f7f7f7", "#d1e5f0",
                                                    "#92c5de", "#4393c3"])]
COL_ACT = "#4a3aa7" if LEGACY_REG_COLORS else P1_ACT
COL_REP = "#e34948" if LEGACY_REG_COLORS else P1_REP
COL_ANNEX = "#eb6834"   # localization bars (matches main panel's annex orange)
COL_GO = "#1baf7a"      # GO-term bars (categorical slot 3, aqua - distinct from reg/annex hues)
HEATMAP_SCALE_LEGACY = [[0.0, "#f4f1ea"], [0.08, "#cde2fb"], [0.35, "#6da7ec"],
                        [0.65, "#2a78d6"], [1.0, "#0d366b"]]
HEATMAP_SCALE = HEATMAP_SCALE_LEGACY if LEGACY_REG_COLORS else EXPR_SCALE_S1


def regulation_marker_size(fdr, lo=2.2, hi=6.0):
    # rescaled for the print geometry: the scatter cell is ~4.7 x 11.3 px
    nlog = min(-np.log10(max(fdr, 1e-50)), 50.0)
    return float(np.interp(nlog, [-np.log10(0.05), 50.0], [lo, hi]))


def load_all():
    reg = A.community_regulation_timed()
    reg = reg[reg["clustering"] == ARM]
    prof = A.community_profiles_long()
    prof = prof[(prof["clustering"] == ARM) & (prof["modality"] == "expression")]
    go_df = A.community_go_leaf_terms()
    go_df = go_df[(go_df["clustering"] == ARM) & (go_df["annotation"] == "toxodb")]
    comp = A.community_compartment_enrichment()
    comp = comp[comp["clustering"] == ARM]
    timing = A.community_timing()
    timing = timing[timing["clustering"] == ARM]
    return reg, prof, go_df, comp, timing


def enrichment_marker_size(q, lo=4.0, hi=9.0, q_ref=1e-8):
    nlog = min(-np.log10(max(q, 1e-300)), -np.log10(q_ref))
    return float(np.interp(nlog, [-np.log10(0.05), -np.log10(q_ref)], [lo, hi]))


def wrap_px(text, font_px, max_px):
    """Greedy word wrap to a pixel budget, joined with plotly's <br>."""
    words, lines, cur = text.split(" "), [], ""
    for w in words:
        trial = (cur + " " + w).strip()
        if not cur or stringWidth(trial, RL_FONT, font_px) <= max_px:
            cur = trial
        else:
            lines.append(cur)
            cur = w
    if cur:
        lines.append(cur)
    return "<br>".join(lines)


def clean_term_name(name):
    """Drop trailing curation-status tags (e.g. ', curated') that add no content."""
    return re.sub(r",\s*curated$", "", name)


def pick_top_term(cid, go_df, comp):
    """Single most significant GO or localization term for a community, by
    smallest q-value (both sources use -log10(q) for their circle sizes
    elsewhere in this figure, so smallest q = "top" is the same convention).
    Returns (source, name, q, accession) with source in {"GO", "loc"}
    (accession is None for "loc"), or None. `accession` is the raw id from
    the `GO` column of community_go_leaf_terms.csv: a real GO term id
    ("GO:0020008") or a ToxoDB curated-gene-set id ("TGCUS:0000001") -- the
    latter is not a GO term despite living in the same column/annotation set
    (see fig4/assets/README.md), so callers must branch on the prefix rather
    than assuming every "GO" candidate is a GO accession."""
    g = go_df[go_df["cluster_id"] == cid]
    c = comp[comp["cluster_id"] == cid]
    candidates = [("GO", t, q, acc) for t, q, acc in zip(g["NAME"], g["q_global"], g["GO"])]
    candidates += [("loc", t, q, None) for t, q in zip(c["compartment"], c["q"])]
    if not candidates:
        return None
    return min(candidates, key=lambda item: item[2])


def find_matching_go_term(cid, go_df, name):
    """Look up a significant *real* GO term (accession matching
    ``^GO:\\d+$``, as opposed to a ToxoDB curated-gene-set id living in the
    same column) for `cid` whose name -- after the same curation-tag strip
    and case-fold -- matches `name`: i.e. a GO term naming the same concept
    as a HyperLOPIT compartment call or a curated gene set. `go_df` is
    already restricted upstream to significant (q_global < 0.05) rows (see
    load_all / fig4/assets/README.md), the same threshold `pick_top_term`
    relies on, so no extra significance filter is applied here. Returns
    (accession, name, q_global) for the smallest-q match, or None."""
    target = clean_term_name(name).strip().lower()
    g = go_df[go_df["cluster_id"] == cid]
    matches = [
        (acc, clean_term_name(n), q)
        for n, q, acc in zip(g["NAME"], g["q_global"], g["GO"])
        if re.match(r"^GO:\d+$", str(acc)) and clean_term_name(n).strip().lower() == target
    ]
    return min(matches, key=lambda item: item[2]) if matches else None


def format_term_label(top, go_match=None):
    """Render pick_top_term()'s result as a source-labelled line: the
    annotation source is named explicitly since the three sources (real GO
    terms, ToxoDB curated gene sets, and HyperLOPIT/TAGM localization calls)
    are otherwise indistinguishable in this compact a label.
        "GO: 0020008 rhoptry"                              -- real GO term
        "Gene set: daughter cell budding (endodyogeny)"    -- curated gene set
        "HyperLOPIT: rhoptry"                               -- localization
    When `top` is a HyperLOPIT call or a curated gene set (not already a
    real GO term) and `go_match` (from find_matching_go_term) names a
    significant GO term for that same concept, both are shown on one line:
        "HyperLOPIT: rhoptry · GO:0020008"
    """
    if not top:
        return "no significant GO/loc hits"
    source, name, _q, acc = top
    clean_name = clean_term_name(name)
    if source == "loc":
        label = f"HyperLOPIT: {clean_name}"
    elif acc and re.match(r"^GO:\d+$", acc):
        return f"GO: {acc.split(':', 1)[1]} {clean_name}"
    else:
        label = f"Gene set: {clean_name}"
    if go_match:
        label = f"{label} · {go_match[0]}"
    return label


def truncate_px(text, font_px, max_px, font=RL_FONT):
    """Single-line truncation to a pixel budget, with a trailing ellipsis."""
    if stringWidth(text, font, font_px) <= max_px:
        return text
    ell = "…"
    lo, hi = 0, len(text)
    while lo < hi:
        mid = (lo + hi + 1) // 2
        cand = text[:mid].rstrip() + ell
        if stringWidth(cand, font, font_px) <= max_px:
            lo = mid
        else:
            hi = mid - 1
    return (text[:lo].rstrip() + ell) if lo else ell


def build_header(cid, size, gene, fs_comm_px, fs_gene_px, budget_px=None, font=RL_FONT):
    """"<b>cid</b> · N genes (gene id)" with the gene id in a smaller span.
    With `budget_px` given, the id is fit to it (same pixel-metric convention
    as truncate_px/wrap_px): the fixed "cid · N genes (" / ")" part is never
    shortened, and the id is truncated (with an ellipsis) only if it would
    still overflow. With `budget_px=None` (the wide, enrich=True variants,
    which historically let this header overflow into blank space above the
    enrichment column rather than truncate it) the id is left exactly as-is."""
    prefix = f" · {int(size)} genes" if size is not None else ""
    if not gene:
        return f"<b>{cid}</b>{prefix}"
    gene_fit = gene
    if budget_px is not None:
        fixed_w = (stringWidth(cid, f"{font}-Bold", fs_comm_px) + stringWidth(prefix, font, fs_comm_px)
                   + stringWidth(" (", font, fs_comm_px) + stringWidth(")", font, fs_comm_px))
        gene_fit = truncate_px(gene, fs_gene_px, max(budget_px - fixed_w, 0), font=font)
    return f'<b>{cid}</b>{prefix} (<span style="font-size:{fs_gene_px}px">{gene_fit}</span>)'


def factor_counts(reg, cluster_ids):
    out = {}
    for cid in cluster_ids:
        sub = reg[(reg["cluster_id"] == cid) & (reg["fdr"] < 0.05)]
        out[cid] = int(sub["factor"].nunique())
    return out


def build(communities=COMMUNITIES, base="fig4_community_detail", title="Community regulatory detail — candidates",
          show_title=True, width_px=None, factor_pitch=DEFAULT_PITCH, height_px=None,
          enrich=True, legend=True, margin_t=None, margin_b=None, heat_px=None,
          factor_pt=None, time_axis=True, header_x_px=None, xtitle_standoff=None, margin_l=None,
          gene_pt=None):
    """enrich=False drops the right-hand GO/loc enrichment column and instead
    folds the single top term (smallest q, across GO + loc) into the
    community/gene header, on its own line beneath it. legend=False omits the
    Activation/Repression legend (for stacking print panels that share one).
    margin_t overrides MARGIN_T (needed once the header grows to two lines).
    margin_b / heat_px / factor_pt override MARGIN_B / HEAT_PX / FS_FACTOR_PT;
    margin_l overrides MARGIN_L (tightened for the narrow _1page variant, whose
    factor labels are set in factor_pt rather than the default FS_FACTOR_PT);
    time_axis=False blanks the last heatmap's time tick labels and axis title
    (for stacked panels that share the bottom panel's time axis); gene_pt
    overrides FS_GENE_PT (the gene id span of the header)."""
    margin_l = MARGIN_L if margin_l is None else margin_l
    margin_b = MARGIN_B if margin_b is None else margin_b
    heat_px = HEAT_PX if heat_px is None else heat_px
    reg, prof, go_df, comp, timing = load_all()
    community_sizes = dict(zip(timing["cluster_id"], timing["size"]))
    n = len(communities)

    fs_factor = pt_px(FS_FACTOR_PT if factor_pt is None else factor_pt)
    fs_tick = pt_px(FS_TICK_PT)
    fs_axis_title = pt_px(FS_AXIS_TITLE_PT)
    fs_comm = pt_px(FS_COMMUNITY_PT)
    fs_gene = pt_px(FS_GENE_PT if gene_pt is None else gene_pt)
    fs_legend = pt_px(FS_LEGEND_PT)
    fs_enrich = pt_px(FS_ENRICH_PT)
    fs_term = pt_px(FS_TERM_PT)
    line_h_header = round(fs_comm * 1.3)
    line_h_term = round(fs_term * 1.3)

    margin_t = MARGIN_T if margin_t is None else margin_t

    # ---- geometry in real px (1 px = 1/96 in = 0.75 pt) ---------------------
    width = width_px or (PANEL_W_PX + 180)     # non-print variants get a roomier scatter
    interior = width - margin_l - MARGIN_R
    if enrich:
        main_px = MAIN_PX if width_px else round(interior * 0.55)
        enrich_px = interior - SUBPLOT_GAP_PX - main_px
    else:
        main_px = interior                     # no enrichment column: scatter gets the full width
        enrich_px = 0

    counts = factor_counts(reg, [c["cluster_id"] for c in communities])
    top_margin = margin_t + (round(pt_px(FS_TITLE_PT) * 2.6) if show_title else 0)

    # per community: a scatter row, a (narrow) heatmap row, then a spacer row between communities
    ncols = 2 if enrich else 1
    row_px, specs = [], []
    for k, comm in enumerate(communities):
        specs.append(([{}, {"rowspan": 2}]) if enrich else [{}])   # regulation scatter | enrichment (spans scatter+heatmap)
        row_px.append(max(counts[comm["cluster_id"]], 1) * factor_pitch)
        specs.append(([{}, None]) if enrich else [{}])             # expression heatmap
        row_px.append(heat_px)
        if k < n - 1:
            specs.append(([None, None]) if enrich else [None])     # spacer between communities
            row_px.append(SPACER_PX)
    plot_h = sum(row_px)
    height = height_px or round(top_margin + margin_b + plot_h)

    if enrich:
        # text budget for the enrichment callouts: the x range is [-0.3, 4.2], the
        # marker sits at x=0 and the label starts just to its right
        unit_px = enrich_px / 4.5
        enrich_text_px = enrich_px - 0.3 * unit_px - 9.0 - 4
        column_widths, horizontal_spacing = [main_px, enrich_px], SUBPLOT_GAP_PX / interior
    else:
        column_widths, horizontal_spacing = [main_px], 0.0

    fig = make_subplots(
        rows=len(specs), cols=ncols, specs=specs, column_widths=column_widths,
        row_heights=row_px, horizontal_spacing=horizontal_spacing, vertical_spacing=0.0,
    )

    for k, comm in enumerate(communities):
        cid, gene = comm["cluster_id"], comm["gene"]
        scatter_row = 3 * k + 1
        heat_row = 3 * k + 2

        sub = reg[(reg["cluster_id"] == cid) & (reg["fdr"] < 0.05)].copy()
        factor_rank = sub.groupby("factor")["fdr"].min().sort_values()
        factors = list(factor_rank.index)
        f_index = {f: i for i, f in enumerate(factors)}
        sizes = sub["fdr"].apply(regulation_marker_size)
        hover = [
            f"{cid}<br>factor: {f}<br>t = {t:.2f} h<br>mode: {m}<br>fdr = {fd:.2e}"
            for f, t, m, fd in zip(sub["factor"], sub["time_h"], sub["mode"], sub["fdr"])
        ]
        for mode, color, label in [("activation", COL_ACT, "Activation"), ("repression", COL_REP, "Repression")]:
            m = sub["mode"] == mode
            fig.add_trace(go.Scatter(
                x=sub.loc[m, "time_h"], y=[f_index[f] for f in sub.loc[m, "factor"]],
                mode="markers", name=label, legendgroup=label, showlegend=(enrich and legend and k == 0),
                marker=dict(size=sizes[m], color=color, line=dict(width=0.3, color="white"), opacity=0.85),
                hovertext=[h for h, keep in zip(hover, m) if keep], hoverinfo="text",
            ), row=scatter_row, col=1)

        fig.update_yaxes(
            range=[-0.6, max(len(factors) - 0.4, 0.4)], tickmode="array", tickvals=list(range(len(factors))),
            ticktext=factors, tickfont=dict(size=fs_factor, color=COL_TEXT_SEC), showgrid=False, zeroline=False,
            linecolor=COL_GRID, row=scatter_row, col=1,
        )
        fig.update_xaxes(range=[0, 6], showticklabels=False, showgrid=False, zeroline=False,
                          linecolor=COL_GRID, row=scatter_row, col=1)

        p = prof[prof["cluster_id"] == cid].sort_values("time_h")
        fig.add_trace(go.Heatmap(
            z=[p["mean"].tolist()], x=p["time_h"].tolist(), y=[""], colorscale=HEATMAP_SCALE,
            showscale=False, hovertemplate=f"{cid}<br>t=%{{x:.2f}} h<br>mean expr=%{{z:.2f}}<extra></extra>",
        ), row=heat_row, col=1)
        is_last = k == n - 1 and time_axis
        fig.update_xaxes(range=[0, 6], tickmode="array", tickvals=list(range(7)),
                          ticktext=[str(v) for v in range(7)] if is_last else [""] * 7,
                          tickangle=0, tickfont=dict(size=fs_tick, color=COL_TEXT_SEC),
                          title=dict(text="time (h)", font=dict(size=fs_axis_title, color=COL_TEXT_SEC),
                                     **({} if xtitle_standoff is None else dict(standoff=xtitle_standoff))) if is_last else None,
                          showgrid=False, zeroline=False, linecolor=COL_GRID, row=heat_row, col=1)
        fig.update_yaxes(showticklabels=False, showgrid=False, zeroline=False, linecolor=COL_GRID,
                          row=heat_row, col=1)

        size = community_sizes.get(cid)

        if enrich:
            header = build_header(cid, size, gene, fs_comm, fs_gene)
            g = go_df[go_df["cluster_id"] == cid].sort_values("q_global")
            c = comp[comp["cluster_id"] == cid].sort_values("q")
            items = (
                [("GO", t, q, COL_GO) for t, q in zip(g["NAME"], g["q_global"])]
                + [("loc", t, q, COL_ANNEX) for t, q in zip(c["compartment"], c["q"])]
            )
            if items:
                items = items[::-1]  # most significant ends up at the top after the inverted y-range below
                kinds, names, qs, colors = zip(*items)
                sizes_e = [enrichment_marker_size(q) for q in qs]
                labels = [f"{k_}: {t}" for k_, t in zip(kinds, names)]
                wrapped = [wrap_px(lab, fs_enrich, enrich_text_px) for lab in labels]
                fig.add_trace(go.Scatter(
                    x=[0] * len(items), y=list(range(len(items))), mode="markers+text", showlegend=False,
                    marker=dict(size=sizes_e, color=list(colors), line=dict(width=0.4, color="white")),
                    text=wrapped, textposition="middle right", textfont=dict(size=fs_enrich, color=COL_TEXT),
                    hovertext=[f"{cid}<br>{lab}<br>-log10(q) = {-np.log10(q):.2f}" for lab, q in zip(labels, qs)],
                    hoverinfo="text",
                ), row=scatter_row, col=2)
                fig.update_yaxes(range=[-0.7, len(items) - 0.3], visible=False, row=scatter_row, col=2)
                fig.update_xaxes(range=[-0.3, 4.2], visible=False, row=scatter_row, col=2)
            else:
                fig.add_trace(go.Scatter(
                    x=[0], y=[0], mode="text",
                    text=[wrap_px("no significant GO / localization hits", fs_enrich, enrich_text_px)],
                    textposition="middle right", textfont=dict(size=fs_enrich, color=COL_TEXT_SEC),
                    showlegend=False, hoverinfo="skip",
                ), row=scatter_row, col=2)
                fig.update_xaxes(range=[-0.3, 4.2], visible=False, row=scatter_row, col=2)
                fig.update_yaxes(range=[-1, 1], visible=False, row=scatter_row, col=2)

            fig.add_annotation(
                text=header, showarrow=False, xref="x domain", yref="y domain",
                x=0.0, xanchor="left", y=1.0, yanchor="bottom", yshift=4,
                font=dict(size=fs_comm, color=COL_TEXT), row=scatter_row, col=1,
            )
        else:
            # enrichment column removed: fold the single top GO/loc term
            # (smallest q-value = largest -log10 q, same convention as the
            # circle sizes used when this ran as a full enrichment column)
            # into the header, on its own line just beneath it. Stacked
            # (bottom to top): term line, header line, and -- once, when
            # `legend` is set -- a compact hand-drawn Activation/Repression
            # legend line (plotly's own legend wraps to 2 rows at this width
            # and its auto-expanded margin would eat into the row pitch).
            top = pick_top_term(cid, go_df, comp)
            go_match = None
            if top:
                top_source, top_name, _top_q, top_acc = top
                is_real_go = top_source == "GO" and top_acc and re.match(r"^GO:\d+$", top_acc)
                if not is_real_go:
                    go_match = find_matching_go_term(cid, go_df, top_name)
            budget = interior + MARGIN_R - 6
            head_x = 0.0
            if header_x_px is not None:
                # header/term/legend lines start header_x_px from the panel's left
                # edge (x domain units can go negative, into the left margin)
                head_x = (header_x_px - margin_l) / main_px
                budget = width - header_x_px - 4
            term_text = truncate_px(format_term_label(top, go_match), fs_term, budget)
            header = build_header(cid, size, gene, fs_comm, fs_gene, budget)

            term_yshift = LABEL_GAP_PX
            header_yshift = term_yshift + line_h_term + LABEL_GAP_PX
            fig.add_annotation(
                text=term_text, showarrow=False, xref="x domain", yref="y domain",
                x=head_x, xanchor="left", y=1.0, yanchor="bottom", yshift=term_yshift,
                font=dict(size=fs_term, color=COL_TEXT_SEC), row=scatter_row, col=1,
            )
            fig.add_annotation(
                text=header, showarrow=False, xref="x domain", yref="y domain",
                x=head_x, xanchor="left", y=1.0, yanchor="bottom", yshift=header_yshift,
                font=dict(size=fs_comm, color=COL_TEXT), row=scatter_row, col=1,
            )
            if legend:
                legend_yshift = header_yshift + line_h_header + LABEL_GAP_PX
                legend_text = (
                    f'<span style="color:{COL_ACT}">● Activation</span>'
                    f'    <span style="color:{COL_REP}">● Repression</span>'
                )
                fig.add_annotation(
                    text=legend_text, showarrow=False, xref="x domain", yref="y domain",
                    x=head_x, xanchor="left", y=1.0, yanchor="bottom", yshift=legend_yshift,
                    font=dict(size=fs_legend, color=COL_TEXT_SEC), row=scatter_row, col=1,
                )

    layout_kwargs = dict(
        title=dict(text=title, x=0.01, xanchor="left",
                   font=dict(size=pt_px(FS_TITLE_PT), color=COL_TEXT)) if show_title else None,
        plot_bgcolor="white", paper_bgcolor="white",
        margin=dict(l=margin_l, r=MARGIN_R, t=top_margin, b=margin_b),
        width=width, height=height,
        font=dict(family=PLOTLY_FONT),
        barmode="overlay",
    )
    if enrich and legend:
        # sits above the community label line, which also lives in the top margin
        layout_kwargs["legend"] = dict(
            orientation="h", yanchor="bottom", y=1 + (fs_comm * 1.5) / plot_h,
            xanchor="right", x=1.0,
            font=dict(size=fs_legend, color=COL_TEXT_SEC), bgcolor="rgba(0,0,0,0)")
    else:
        # enrich=False draws its own compact Activation/Repression legend as
        # a plain annotation (see the per-community loop above) instead of
        # relying on plotly's legend, whose 2-row wrap at this narrow width
        # auto-expands the top margin and eats into the factor-row pitch.
        layout_kwargs["showlegend"] = False
    fig.update_layout(**layout_kwargs)

    export_plotly(fig, base)
    real_pitch = (height - top_margin - margin_b) * (plot_h - n * heat_px) / plot_h / max(sum(counts.values()), 1)
    print(f"-> {base}  {width}x{height} px = {width/PX_PER_IN:.2f}x{height/PX_PER_IN:.2f} in, "
          f"factor pitch {factor_pitch:.2f} px (rendered {real_pitch:.2f}), {IMG_SCALE*PX_PER_IN:.0f} dpi")


def onepage_geometry(reg, top_h=None, margin_t_legend=ONEPAGE_MARGIN_T_LEGEND, margin_t=ONEPAGE_MARGIN_T):
    """Per-panel margins and heights for the 1-page stack: factor rows share one
    pitch, and the three panels + 2 gaps add up to exactly fig4_layout.STACK5_H
    (or top_h)."""
    counts = factor_counts(reg, PRINT_TRIO)
    last = len(PRINT_TRIO) - 1
    geo = {}
    for i, cid in enumerate(PRINT_TRIO):
        geo[cid] = dict(
            margin_t=margin_t_legend if i == 0 else margin_t,
            margin_b=ONEPAGE_MARGIN_B_LAST if i == last else ONEPAGE_MARGIN_B_INNER,
            legend=(i == 0), time_axis=(i == last))
    overhead = sum(g["margin_t"] + g["margin_b"] + ONEPAGE_HEAT_PX for g in geo.values())
    stack = (L1.STACK5_H if top_h is None else top_h) - 2 * L1.STACK_GAP
    pitch = (stack - overhead) / sum(counts.values())
    for cid, g in geo.items():
        g["height"] = round(g["margin_t"] + g["margin_b"] + ONEPAGE_HEAT_PX + counts[cid] * pitch)
    geo[PRINT_TRIO[0]]["height"] += stack - sum(g["height"] for g in geo.values())
    return pitch, geo, counts


def build_onepage(reg, cids=("rea002", "rea009", "rea028"), base_of=None):
    pitch, geo, counts = onepage_geometry(reg)
    print(f"1page stack: pitch={pitch:.3f} px/factor, factors={counts}, "
          f"heights={ {c: g['height'] for c, g in geo.items()} } + 2 x {L1.STACK_GAP} px gaps "
          f"(target {L1.STACK5_H})")
    assert pitch >= 0.716 * pt_px(ONEPAGE_FACTOR_PT) + 1.2, "factor labels would touch (cap height + 1.2 px)"
    for comm in COMMUNITIES[:3]:
        cid, gene = comm["cluster_id"], comm["gene"]
        if cid not in cids:
            continue
        g = geo[cid]
        build(communities=[comm], base=(base_of or {}).get(cid, f"fig4_community_detail_{cid}{L1.SUFFIX}"),
              title=f"Community regulatory detail — {cid}", show_title=False,
              width_px=L1.DETAIL_W, factor_pitch=pitch, height_px=g["height"],
              enrich=False, legend=g["legend"], margin_t=g["margin_t"], margin_b=g["margin_b"],
              heat_px=ONEPAGE_HEAT_PX, factor_pt=ONEPAGE_FACTOR_PT, time_axis=g["time_axis"],
              header_x_px=ONEPAGE_HEADER_X, xtitle_standoff=2, margin_l=ONEPAGE_MARGIN_L)
    return pitch, geo


# PROVISIONAL (2026-10-24, build_assembled_pdf.py --rop65-panel): the rea002 panel (D) narrowed
# to ROP65_DETAIL_W px to make room for the ROP65 network panel on its right; same height and
# factor pitch as the _1page stack, gene id in the header at 5 pt (the 6 pt id would be truncated
# at this width).  Written as ROP65_DETAIL_BASE; the _1page files are not touched.
ROP65_DETAIL_W = 184
ROP65_GENE_PT = 5.0
ROP65_DETAIL_BASE = f"fig4_community_detail_rea002{L1.SUFFIX}_narrow_provisional"


def build_rop65_narrow(reg):
    pitch, geo, counts = onepage_geometry(reg)
    comm = COMMUNITIES[0]
    assert comm["cluster_id"] == "rea002"
    g = geo["rea002"]
    build(communities=[comm], base=ROP65_DETAIL_BASE,
          title="Community regulatory detail — rea002", show_title=False,
          width_px=ROP65_DETAIL_W, factor_pitch=pitch, height_px=g["height"],
          enrich=False, legend=g["legend"], margin_t=g["margin_t"], margin_b=g["margin_b"],
          heat_px=ONEPAGE_HEAT_PX, factor_pt=ONEPAGE_FACTOR_PT, time_axis=g["time_axis"],
          header_x_px=ONEPAGE_HEADER_X, xtitle_standoff=2, margin_l=ONEPAGE_MARGIN_L, gene_pt=ROP65_GENE_PT)
    # the header must carry the full gene id (no ellipsis) at this width
    with open(f"{OUT}/{ROP65_DETAIL_BASE}.json") as fh:
        anns = json.load(fh)["layout"]["annotations"]
    assert any(comm["gene"] in a.get("text", "") for a in anns), "gene id truncated in the narrowed header"
