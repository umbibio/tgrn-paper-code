"""Fig 4D (Fig 5E before the v8 manuscript; tgrn-figures folder fig4/, build_rop65_network.py), PROVISIONAL panel E: ROP65's neighborhood in its
community rea002, with the first- and second-layer neighbors' WT expression and
accessibility profiles.  Print rebuild of the ToxoMap_Cell talk panel
penn_talk/talk/schematics/S04_fisher_nlbayes/s04_rop65_network.py (S04.3 left
panel; read only).  Graph, layers, layout and profiles follow that script
line for line; only the styling, the size and the text differ.

Same logic as the talk script
    * members = the 176 genes of rea002 (the talk's "ml002"; its node table is
      checked here to be exactly our rea002 membership);
    * display graph: each member linked to its K = 4 nearest members by REA
      distance (ml002_dREA.csv), edge weight 1 - d; spring layout seed 7,
      k = 0.18, 300 iterations; a radial fisheye (Sarkar-Brown, d = 3) centred
      on ROP65 spreads its neighborhood (display only);
    * first layer = genes linked to ROP65 in that graph (11); second layer =
      genes linked to a first-layer gene, excluding ROP65 and the first layer
      (35); hyperLOPIT class from the Barylyuk 2020 S4b call at >= 0.99, the two
      rhoptry classes merged;
    * profiles: ml002_E_members.csv / ml002_A_members.csv (WT, min-max scaled
      per gene, 256 points over the 6-h cycle): second layer light, first
      layer dark, ROP65 on top.
    The numbers table (`--numbers` file) is written with the talk script's code
    and compared byte for byte with the talk run's
    planning/rop65_neighbors_2026-10-24/out_liberation/S04_rop65_network_numbers.tsv
    (and out_defaultfont/), which must be identical.  `--check-talk` also runs
    the planning copy of the talk script (runpy, output to a temp dir) and
    asserts the same node positions, layers and edges.

Restyled for Fig 5 (2026-10-24)
    * ROP65 = the representative gene = a large, thick (1.1 pt) BLACK OPEN RING
      around its own hyperLOPIT fill dot, on a soft rea002-orange (#e69f00)
      halo, label in bold.  First layer = thin (0.5 pt) mid-gray (#6b6b6b)
      rings, second layer = hairline light-gray rings, the rest small and
      faded.  (The talk drew ROP65 filled with a halo and the first layer as
      black open rings -- the reverse of the Fig 5 rule.)
    * hyperLOPIT fills = the panel C card classes (build_peak_wheel.SEG_COL):
      rhoptry (the community's compartment, C's "Named") #3b4754, other
      compartment #e3d5bb, no call (< 0.99) #cfcfcf, not detected white with a
      #9a9a9a outline.  No activation blue / repression red / Pareto orange;
      the talk's rust (too close to Pareto orange) and slate blue (too close
      to activation blue) are gone.
    * expression #4d4d4d / accessibility #8c510a = panel A's E / A colors
      (build_fingerprint_schematic COL_E / COL_A, = the talk's).
    * no slide title, US spelling, Arial, every text >= 5 pt at print size.

Layout (default 154 x 86 px): two 5 pt legend rows along the top, starting
right of the 18.7 px panel-letter box in the top-left corner; network below the
letter box on the left (72 px wide, layout rescaled per axis to its box as the
talk does), expression / accessibility mini plots stacked on the right
(shared 0-6 h axis, ticks "0 3 6 h").

Size: drawn at its true print size, W x H layout px (1 px = 1/96 in = 0.75 pt),
PNG at IMG_SCALE 3.2 (307 dpi), as the plotly panels; a .json with
layout.width / layout.height is written so build_assembled_pdf.panel() can read
the size.  The default size is the slot of the provisional page
(build_assembled_pdf.py --rop65-panel): right of the rea002 dotplot, above the
ROP65 IMF image.

Outputs (fig4/out/): fig4_rop65_network.{png,pdf,svg,json},
fig4_rop65_network_numbers.tsv (= the talk's numbers table),
fig4_rop65_network_nodes.csv (every node: layer, class, position, peaks).

Changes to this copy (stage 18e, see NOTICE):
    * The talk's data files (ml002_*.csv) are read from data/communities/rea002_neighborhood/,
      the members from data/communities/members_long.csv.gz.
    * The numbers table is compared with the reference copy of the talk's table
      (data/reference/figures/fig5/fig4_rop65_network_numbers.tsv), byte for byte.
    * --check-talk (a rerun of the talk script) is not ported. The node positions are compared
      with the published node table by verify.py.
    * The files are written to the stage output folder: the image (PDF and PNG) only when images are
      asked for, no SVG.
"""
import json

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import networkx as nx  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

from common import DATA, OUT, REF, RUN
from fig_fonts import setup_matplotlib
from tgrn_paper.figures.fonts import mpl_family

RC = DATA / "communities" / "rea002_neighborhood"        # the talk's data/derived/rop_community files
TALK_NUMBERS = [REF / "fig5" / "fig4_rop65_network_numbers.tsv"]   # = the talk run's numbers table
MEMBERS = DATA / "communities" / "members_long.csv.gz"
BASE = "fig4_rop65_network"
COMMUNITY = "rea002"

IMG_SCALE = 3.2
PX_PER_IN = 96.0
W_PX, H_PX = 154.0, 86.0        # default slot (build_assembled_pdf --rop65-panel: E top = D top, 2 px over F)



def setup_fonts():
    """Shared Arial rc (font.family Arial + per-glyph DejaVu fallback, Arial mathtext, pdf/ps
    fonttype 42); registers the font files with the font manager, so a font cache written before
    the font was installed cannot fall back. (Called by main; the original did this on import.
    Liberation Sans stands in for Arial where Arial is not installed.)"""
    from matplotlib import font_manager as fm
    setup_matplotlib({"axes.linewidth": 0.4})
    family = mpl_family()
    for _w in ("normal", "bold"):
        found = fm.findfont(fm.FontProperties(family=family, weight=_w), fallback_to_default=False)
        assert family.replace(" ", "") in found.replace(" ", "") or family == "Arial" and "Arial" in found, found

# ---- palette ----
INK, SEC, RULE = "#0b0b0b", "#52514e", "#d0d0d0"            # Fig 5 COL_TEXT / COL_TEXT_SEC
HL = "#e69f00"                                              # rea002 link color (halo)
FILL = {"rhoptry": "#3b4754", "other compartment": "#e3d5bb", "unknown": "#cfcfcf", "not detected": "#ffffff"}
NOTDET_EDGE = "#9a9a9a"
COL_E, COL_A = "#4d4d4d", "#8c510a"                         # panel A expression / accessibility
L1_RING, L2_RING = "#6b6b6b", "#a6a6a6"
FORBIDDEN = {"#2171b5", "#cb181d", "#c4501a", "#b4532a", "#8fa3b8"}  # act., rep., Pareto, talk rust / slate
FS = 5.0                       # pt, all text except the ROP65 label
FS_LAB = 5.5                   # pt, ROP65 label (bold)
LEG_H = 14.0                   # px, two legend rows along the top
LETTER_PX = 20.5               # px, the assembled page's 18.7 px letter box sits in the top-left corner
NET_W_PX = 72.0                # px, network box width (height = panel height - LETTER_PX + 1)
# node classes: (diameter px, ring color or None = own fill, ring width pt, alpha)
NODE = {"rest": (2.1, None, 0.25, 0.75), "second": (2.9, L2_RING, 0.3, 1.0), "first": (3.8, L1_RING, 0.5, 1.0)}


# ------------------------------------------------------------------ data + graph (talk logic)
def cls(x):
    if x in ("rhoptries 1", "rhoptries 2"):
        return "rhoptry"
    if x in ("unknown", "not detected"):
        return x
    return "other compartment"


def peak(t, r):
    return float(t[int(np.argmax(r))])


def compute():
    nodes = pd.read_csv(RC / "ml002_nodes.csv")
    Dm = pd.read_csv(RC / "ml002_dREA.csv").to_numpy()
    E = pd.read_csv(RC / "ml002_E_members.csv").to_numpy()
    A = pd.read_csv(RC / "ml002_A_members.csv").to_numpy()
    t = np.arange(E.shape[1]) * 6 / E.shape[1]
    assert len(nodes) == 176 and Dm.shape == (176, 176) and E.shape == A.shape == (176, 256)
    # the talk's ml002 = our rea002 (same 176 genes)
    mem = pd.read_csv(MEMBERS, usecols=["cluster_id", "gene_id"])
    assert set(nodes.gene_id) == set(mem.loc[mem.cluster_id == COMMUNITY, "gene_id"]), "ml002 != rea002"

    nodes["cls"] = nodes.lopit.map(cls)
    nodes["label"] = nodes.name.replace({"AP2XII9": "AP2XII-9", "AP2III2": "AP2III-2", "AP2IX4": "AP2IX-4"})
    qi = int(np.where(nodes.name == "ROP65")[0][0])
    assert nodes.gene_id[qi] == "TGME49_305270" and nodes.lopit[qi] == "rhoptries 1"
    assert (nodes.cls == "rhoptry").sum() == 77

    K, SEED, FISH = 4, 7, 3.0
    Gr = nx.Graph()
    Gr.add_nodes_from(range(len(nodes)))
    for i in range(len(nodes)):
        for j in np.argsort(Dm[i])[1:K + 1]:
            Gr.add_edge(i, int(j), weight=1 - Dm[i, j])
    pos = nx.spring_layout(Gr, weight="weight", seed=SEED, k=0.18, iterations=300)
    P = np.array([pos[i] for i in range(len(nodes))])
    _v = P - P[qi]
    _r = np.linalg.norm(_v, axis=1)
    _rr = _r / _r.max()
    P = P[qi] + _v * np.where(_r > 0, (FISH + 1) / (FISH * _rr + 1), 1.0)[:, None]
    L1 = sorted(Gr.neighbors(qi))
    L2 = sorted(set().union(*[set(Gr.neighbors(j)) for j in L1]) - set(L1) - {qi})
    rest = sorted(set(range(len(nodes))) - set(L1) - set(L2) - {qi})
    assert len(L1) == 11 and len(L2) == 35 and Gr.number_of_edges() == 553, (len(L1), len(L2), Gr.number_of_edges())
    nearest4 = [int(j) for j in np.argsort(Dm[qi])[1:K + 1]]
    assert set(nearest4) <= set(L1)

    comp = {lay: nodes.iloc[S].cls.value_counts().to_dict() for lay, S in (("L1", L1), ("L2", L2))}
    assert comp["L1"] == {"not detected": 7, "rhoptry": 2, "other compartment": 1, "unknown": 1}, comp["L1"]
    assert comp["L2"].get("rhoptry") == 13, comp["L2"]
    eL1 = [peak(t, E[j]) for j in L1]
    aL1 = [peak(t, A[j]) for j in L1]
    # identical rows / notes to the talk's S04_rop65_network_numbers.tsv
    num = [("k_nearest_display", K, "each member linked to its 4 nearest members by REA distance (display only)"),
           ("graph_edges", Gr.number_of_edges(), "edges in the displayed 176-gene graph"),
           ("first_layer_n", len(L1), "genes linked to ROP65 in the graph"),
           ("second_layer_n", len(L2), "genes linked to a first-layer gene (excluding ROP65 and first layer)"),
           ("first_layer_names", ", ".join(nodes.label.iloc[L1]), ""),
           ("first_layer_rhoptry", comp["L1"].get("rhoptry", 0), "hyperLOPIT S4b >= 0.99, rhoptries 1 or 2"),
           ("first_layer_not_detected", comp["L1"].get("not detected", 0), "not in hyperLOPIT"),
           ("first_layer_other_compartment", comp["L1"].get("other compartment", 0), "AP2III-2, nucleus - chromatin"),
           ("first_layer_unknown", comp["L1"].get("unknown", 0), "hyperLOPIT call < 0.99"),
           ("second_layer_rhoptry", comp["L2"].get("rhoptry", 0), ""),
           ("second_layer_other_compartment", comp["L2"].get("other compartment", 0), ""),
           ("second_layer_unknown", comp["L2"].get("unknown", 0), ""),
           ("second_layer_not_detected", comp["L2"].get("not detected", 0), ""),
           ("rop65_expression_peak_h", f"{peak(t, E[qi]):.2f}", "WT scRNA, min-max scaled, argmax over 256 points"),
           ("rop65_accessibility_peak_h", f"{peak(t, A[qi]):.2f}", "WT scATAC promoter accessibility, argmax"),
           ("first_layer_expression_peak_min_h", f"{min(eL1):.2f}", ""),
           ("first_layer_expression_peak_max_h", f"{max(eL1):.2f}", ""),
           ("first_layer_accessibility_peak_min_h", f"{min(aL1):.2f}", ""),
           ("first_layer_accessibility_peak_max_h", f"{max(aL1):.2f}", ""),
           ("module_expression_peak_h", f"{peak(t, E.mean(0)):.2f}", "mean of the 176 members"),
           ("module_accessibility_peak_h", f"{peak(t, A.mean(0)):.2f}", "mean of the 176 members")]
    numbers = pd.DataFrame(num, columns=["quantity", "value", "note"])
    assert f"{peak(t, E.mean(0)):.2f}" == "5.16" and f"{peak(t, A.mean(0)):.2f}" == "4.95"
    # the talk rescales the layout to [0, 1] for drawing (after the numbers)
    Pn = (P - P.min(0)) / (P.max(0) - P.min(0))
    return dict(nodes=nodes, E=E, A=A, t=t, qi=qi, Gr=Gr, P=Pn, L1=L1, L2=L2, rest=rest, numbers=numbers)


def check_numbers(d):
    """The numbers table, written as the talk script writes it, must have the bytes of the talk's table."""
    text = d["numbers"].to_csv(sep="\t", index=False)
    for ref in TALK_NUMBERS:
        assert text.encode() == ref.read_bytes(), f"numbers table differs from the talk's {ref.name}"
    print("   numbers table == talk output, byte for byte")
    return text


# ------------------------------------------------------------------ drawing
class PxFig:
    """Figure sized in layout px; axes placed by px rectangles (origin top-left)."""

    def __init__(self, w, h):
        self.w, self.h = w, h
        self.fig = plt.figure(figsize=(w / PX_PER_IN, h / PX_PER_IN))
        self.fig.patch.set_facecolor("white")

    def axes(self, x, y, w, h, **kw):
        return self.fig.add_axes([x / self.w, 1 - (y + h) / self.h, w / self.w, h / self.h], **kw)


def pt2(diam_px):
    """scatter `s` (pt^2) for a marker of diameter diam_px layout px."""
    return (diam_px * 0.75) ** 2


def draw(d, w=W_PX, h=H_PX):
    nodes, P, qi, Gr = d["nodes"], d["P"], d["qi"], d["Gr"]
    L1, L2, rest = d["L1"], d["L2"], d["rest"]
    S1, S2 = set(L1), set(L2)
    pf = PxFig(w, h)
    # legend (2 rows) along the top, right of the panel letter box (LETTER_PX); the network fills the
    # rest of the left side below the letter box, the profiles the right side below the legend
    net_y0 = LETTER_PX - 1.0
    net_h = h - net_y0
    net_w = NET_W_PX
    # ---------------- network (layout rescaled to its box per axis, as the talk script does)
    ax = pf.axes(0, net_y0, net_w, net_h)
    ax.axis("off")
    pad = 0.03
    ax.set_xlim(-pad, 1 + pad)
    ax.set_ylim(-pad, 1 + pad)

    def edge_style(u, v):
        if qi in (u, v):
            return INK, 0.55, 4
        if u in S1 and v in S1:
            return "#4d4d4d", 0.4, 3
        if (u in S1 and v in S2) or (v in S1 and u in S2):
            return "#8c8c8c", 0.32, 2
        return "#d4d4d4", 0.22, 1

    for u, v in Gr.edges():
        c, lw, z = edge_style(u, v)
        ax.plot(*P[[u, v]].T, color=c, lw=lw, solid_capstyle="round", zorder=z)
    for S, (diam, ec, lw, alpha), z in ((rest, NODE["rest"], 5), (L2, NODE["second"], 6), (L1, NODE["first"], 7)):
        S = list(S)
        fc = [FILL[c] for c in nodes.cls.iloc[S]]
        ecs = [(NOTDET_EDGE if f == "#ffffff" else f) if ec is None else ec for f in fc]
        ax.scatter(*P[S].T, s=pt2(diam), c=fc, edgecolors=ecs, linewidths=lw, alpha=alpha, zorder=z)
    rop65_marker(ax, P[qi], FILL[nodes.cls.iloc[qi]])
    ax.annotate("ROP65", P[qi], xytext=(0, -4.6), textcoords="offset points", ha="center", va="top",
                fontsize=FS_LAB, fontweight="bold", color=INK, zorder=11,
                bbox=dict(boxstyle="round,pad=0.05", fc="white", ec="none", alpha=0.85))

    # ---------------- profiles: two stacked mini plots right of the network
    px0 = net_w + 5.0
    pw = w - px0 - 5.0                    # room for the centred "6 h" tick label
    title_h, gap, tick_h = 6.5, 2.0, 9.0          # tick_h: "0 3 6 h" labels fully inside the panel
    y0p = LEG_H + 0.5
    ph = (h - y0p - 2 * title_h - gap - tick_h) / 2.0
    ys = [y0p + title_h, y0p + title_h + ph + gap + title_h]
    for row, (M, col, title) in enumerate(((d["E"], COL_E, "expression"), (d["A"], COL_A, "accessibility"))):
        axp = pf.axes(px0, ys[row], pw, ph)
        for j in L2:
            axp.plot(d["t"], M[j], color=col, lw=0.3, alpha=0.25)
        for j in L1:
            axp.plot(d["t"], M[j], color=col, lw=0.45, alpha=0.8)
        axp.plot(d["t"], M[qi], color=INK, lw=0.95)
        axp.set_xlim(0, 6)
        axp.set_ylim(-0.04, 1.08)
        axp.set_xticks([0, 3, 6])
        axp.set_yticks([])
        axp.tick_params(axis="x", labelsize=FS, colors=SEC, length=1.5, width=0.4, pad=1.0)
        axp.set_xticklabels(["0", "3", "6 h"] if row == 1 else [])
        for s_ in ("top", "right", "left"):
            axp.spines[s_].set_visible(False)
        axp.spines["bottom"].set_color("#9a9a9a")
        axp.text(0.0, 1.0, title, transform=axp.transAxes, fontsize=FS, color=col, ha="left", va="bottom")

    # ---------------- legend: layers (row 1), hyperLOPIT fill (row 2); text at 5 pt
    lg = pf.axes(0, 0, w, LEG_H)
    lg.axis("off")
    lg.set_xlim(0, w)
    lg.set_ylim(LEG_H, 0)                 # px, y down
    r1, r2 = 4.0, 10.6

    rend = pf.fig.canvas.get_renderer()

    def txt(x, y, s, **kw):
        kw.setdefault("color", INK)
        t_ = lg.text(x, y, s, fontsize=FS, ha="left", va="center", **kw)
        return x + t_.get_window_extent(rend).width / pf.fig.dpi * PX_PER_IN     # Arial advance, layout px

    x = LETTER_PX
    rop65_marker(lg, (x + 4.0, r1), FILL["rhoptry"], scale=0.82)
    x = txt(x + 9.5, r1, "ROP65", fontweight="bold") + 6.0
    for key, label in (("first", "first layer"), ("second", "second layer")):
        diam, ec, lw, _ = NODE[key]
        lg.scatter([x + 2.5], [r1], s=pt2(diam), c="white", edgecolors=ec, linewidths=lw)
        x = txt(x + 6.5, r1, label) + 5.5
    x1 = x - 5.5
    x = LETTER_PX               # hyperLOPIT fills (named in the caption)
    for key, label in (("rhoptry", "rhoptry"), ("other compartment", "other"), ("unknown", "no call"),
                       ("not detected", "not detected")):
        f = FILL[key]
        lg.scatter([x + 2.0], [r2], s=pt2(3.6), c=f, edgecolors=NOTDET_EDGE if f == "#ffffff" else f, linewidths=0.3)
        x = txt(x + 5.5, r2, label) + 3.5
    x2 = x - 3.5
    assert max(x1, x2) <= w - 0.5, f"legend {max(x1, x2):.1f} px wider than the panel ({w} px)"
    return pf


def rop65_marker(ax, xy, fill, scale=1.0):
    """Representative gene: soft rea002-orange halo, own hyperLOPIT fill dot, thick black open ring."""
    ax.scatter(*xy, s=pt2(10.0 * scale), c=HL, alpha=0.45, edgecolors="none", zorder=8)
    ax.scatter(*xy, s=pt2(3.6 * scale), c=fill, edgecolors="none", zorder=9)
    ax.scatter(*xy, s=pt2(7.2 * scale), facecolors="none", edgecolors=INK, linewidths=1.1 * scale, zorder=10)


def export(pf, meta):
    OUT.mkdir(parents=True, exist_ok=True)
    if RUN["images"]:
        for ext in ("png", "pdf"):
            pf.fig.savefig(OUT / f"{BASE}.{ext}", dpi=PX_PER_IN * IMG_SCALE, facecolor="white")
    with open(OUT / f"{BASE}.json", "w") as fh:
        json.dump(dict(layout=dict(width=pf.w, height=pf.h, meta=dict(rop65_network=meta))), fh, indent=1)


def write_nodes(d):
    n = d["nodes"]
    layer = np.full(len(n), "rest", dtype=object)
    layer[d["L1"]] = "first"
    layer[d["L2"]] = "second"
    layer[d["qi"]] = "ROP65"
    tab = pd.DataFrame(dict(gene_id=n.gene_id, label=n.label, lopit=n.lopit, lopit_class=n.cls, layer=layer,
                            x=d["P"][:, 0], y=d["P"][:, 1],
                            expr_peak_h=[peak(d["t"], r) for r in d["E"]],
                            accs_peak_h=[peak(d["t"], r) for r in d["A"]],
                            degree=[d["Gr"].degree(i) for i in range(len(n))]))
    return tab


def main(width_px=W_PX, height_px=H_PX):
    setup_fonts()
    d = compute()
    check_numbers(d)
    nodes = write_nodes(d)
    pf = draw(d, width_px, height_px)
    used = {c.lower() for c in list(FILL.values()) + [HL, COL_E, COL_A, L1_RING, L2_RING, INK, SEC]}
    assert not used & FORBIDDEN, used & FORBIDDEN
    export(pf, dict(community=COMMUNITY, query="ROP65 (TGME49_305270)", k_nearest=4, seed=7, fisheye=3.0,
                    first_layer=len(d["L1"]), second_layer=len(d["L2"]), edges=d["Gr"].number_of_edges(),
                    fills=FILL, halo=HL, provisional=True))
    plt.close(pf.fig)
    print(f"-> {BASE} {width_px:g}x{height_px:g} px ({width_px / PX_PER_IN:.2f}x{height_px / PX_PER_IN:.2f} in)")
    return dict(d=d, nodes=nodes)
