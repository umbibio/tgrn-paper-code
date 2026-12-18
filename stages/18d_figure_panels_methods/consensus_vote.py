"""The consensus vote: six AP2XII-8 edges against the 61 front members.

Code from the figure scripts of the paper: supp/scripts/build_consensus_vote.py (see src/tgrn_paper/NOTICE). The
drawing code is unchanged. The support, the members and the edge detail are the grn_s6_* files
of stage 18a. The check of the support counts against a Fig 3 file (proto_f_consensus_freq.csv) is
not done: stage 18a checks the support against the stored consensus networks. main() is split into
compute(), tables() and figure().
"""
from __future__ import annotations

import glob
import json

import numpy as np
import pandas as pd

import sm67_common as C
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import to_rgba  # noqa: E402
from matplotlib.patches import Circle, FancyArrowPatch, Rectangle  # noqa: E402


ID = "consensus-vote"
TF, WIN, T_H = "AP2XII-8", "time_2.50h", 2.5
N, KMIN = C.N_FRONT, 31
W, H = C.FIG_W, 5.07
B_TOP = 2.84                    # top of panel b (in)
COL_ABSENT = "#eef0f1"          # member does not carry the edge
EXAMPLE = [("TGME49_231140", 61), ("TGME49_320180", 49), ("TGME49_200400", 33),
           ("TGME49_200250", 28), ("TGME49_211680", 25), ("TGME49_241880", 22)]

# ---- illustrative toy networks (NOT data), copied from fig3/scripts/build_consensus_panel.py
# (factor idx, gene idx, sign, toy frequency among the members); frequency < 0.5 -> dropped
TOY_EDGES = [
    (0, 0, +1, 1.00), (0, 1, -1, 0.92), (0, 2, +1, 0.30),
    (1, 1, +1, 0.66), (1, 3, -1, 0.85), (1, 2, -1, 0.20),
    (2, 3, +1, 0.56), (2, 4, +1, 0.95), (2, 0, -1, 0.35),
]
TOY_MEMBERS = [{0, 1, 4, 7, 3, 2}, {0, 1, 4, 7, 6, 8}, {0, 1, 4, 7, 3, 6, 5}]
SIGN_COL = {1: C.ACT, -1: C.REP}


# ------------------------------------------------------------------ data
def load():
    hist = pd.read_csv(f"{C.CACHE}/grn_s6_support_hist.csv")
    S = json.load(open(f"{C.CACHE}/grn_s6_summary.json"))
    n = hist.set_index("support").edges.reindex(range(1, N + 1)).fillna(0).astype(int)
    ge = pd.Series({k: int(n[n.index >= k].sum()) for k in range(1, N + 1)})
    assert ge[1] == S["union_edges"] == 442326 and ge[KMIN] == S["thresholds"]["50"]["edges"] == 308098
    assert ge[N] == S["edges_in_all"] == 190376
    m = pd.read_csv(f"{C.CACHE}/grn_s6_members.csv")
    z = np.load(f"{C.CACHE}/grn_s6_tf_window.npz")
    ri = int(z["rep_index"])
    assert len(m) == N and m.loc[ri, "run_id"].find("lfc0.25_pct0.05_t2__q0.075_crci095") > 0
    assert list(m.index) == list(m.sort_values(["q", "lfc", "pct", "crci"]).index)
    return n, ge, m, z, ri


def box_rule(p, m):
    """(q_min, L_max, P_max, c set) such that the edge is present exactly in the members inside that box
    (from the seminar figure script 76_grn_stage6_figures.py)."""
    for qa in sorted(m.q.unique()):
        for lb in sorted(m.lfc.unique()):
            for pc in sorted(m.pct.unique()):
                for cr in ((95, 100), (100,)):
                    pred = (m.q >= qa - 1e-9) & (m.lfc <= lb + 1e-9) & (m.pct <= pc + 1e-9) & m.crci.isin(cr)
                    if (pred.to_numpy() == p).all():
                        return qa, lb, pc, cr
    return None


def de_values():
    f = glob.glob(f"{C.DE_DIR}/{TF}_*nodupsPureCCA.de_pooled_time.csv.gz")
    assert len(f) == 1
    d = pd.read_csv(f[0], comment="#")
    d = d[d.interval.map(C.window_center_h) == T_H].set_index("gene_ids")
    d["pi"] = d[["pct_expr_cnd", "pct_expr_ref"]].max(axis=1)
    return d, C.window_span(d.interval.iloc[0])


def reason(rule, de, gid):
    qa, lb, pc, cr = rule
    out = []
    if qa > 0.025:
        out.append(f"peak called only at $q$ ≥ {qlab(qa)}")
    if lb < 0.5:
        out.append(fr"$|\bar{{Q}}|$ = {abs(de.loc[gid, 'Qbar']):.2f}: absent at $L$ ≥ {lb + 0.25:g}")
    if pc < 0.09:
        out.append(fr"$\pi$ = {de.loc[gid, 'pi']:.3f}: absent at $P$ ≥ {pc + 0.01:.2f}")
    if cr == (100,):
        out.append("peak trimmed at $c$ = 95")
    return "; ".join(out) or "carried by every member"


def examples(m, z, de):
    genes = list(z["genes"])
    names = C.gene_names()
    cons_net = C.load_network_wide(C.CONS50_RUN_DIR)
    crow = cons_net.loc[(WIN, TF)]
    rows, pres = [], []
    for gid, sup_expected in EXAMPLE:
        i = genes.index(gid)
        p, w = z["P"][:, i], z["W"][:, i]
        sup = int(z["support"][i])
        assert sup == sup_expected == int(p.sum()), (gid, sup)
        acc = sup >= KMIN
        cw = float(z["cons"][i]) if acc else np.nan
        stored = crow.get(gid, np.nan)
        assert (np.isfinite(stored) == acc) and (not acc or abs(stored - cw) < 1e-12), gid
        rule = box_rule(p, m)
        assert rule is not None, gid
        ww = w[p]
        rows.append(dict(gene_id=gid, gene_name=C.gene_label(gid, names), support_of_61=sup,
                         verdict="kept" if acc else "dropped", consensus_weight=cw,
                         member_weight_min=float(ww.min()), member_weight_max=float(ww.max()),
                         present_from_peak_call_q=rule[0], present_up_to_L=rule[1], present_up_to_P=rule[2],
                         present_at_c="95, 100" if rule[3] == (95, 100) else "100",
                         qbar=float(de.loc[gid, "Qbar"]), detection_fraction_pi=float(de.loc[gid, "pi"]),
                         reason=reason(rule, de, gid)))
        for j in range(N):
            pres.append(dict(gene_id=gid, member=j + 1, carries_edge=bool(p[j]),
                             member_weight=float(w[j]) if p[j] else np.nan))
    return pd.DataFrame(rows), pd.DataFrame(pres)


# ------------------------------------------------------------------ panel a, schematic
def toy(ax, x0, y0, w, h, ids, pad_x, pad_y, r, sq, consensus=False):
    fx, gx = x0 + pad_x, x0 + w - pad_x
    fy = [y0 + h - pad_y - (h - 2 * pad_y) * (i + 0.5) / 3 for i in range(3)]
    gy = [y0 + h - pad_y - (h - 2 * pad_y) * (j + 0.5) / 5 for j in range(5)]
    for i in sorted(ids, key=lambda i: TOY_EDGES[i][3]):
        f, g, s, fr = TOY_EDGES[i]
        if not consensus:
            ax.plot([fx, gx], [fy[f], gy[g]], color=SIGN_COL[s], lw=0.7, solid_capstyle="butt", zorder=2)
        elif fr >= 0.5:
            ax.plot([fx, gx], [fy[f], gy[g]], color=to_rgba(SIGN_COL[s], 0.45 + 0.55 * fr), lw=0.6 + 2.2 * fr,
                    solid_capstyle="butt", zorder=2)
        else:
            ax.plot([fx, gx], [fy[f], gy[g]], color=C.COL_KEPT_OFF, lw=0.7, ls=(0, (2.5, 1.6)), zorder=1)
    for yy in fy:
        ax.add_patch(Rectangle((fx - sq, yy - sq), 2 * sq, 2 * sq, fc=C.COL_MUTED, ec="none", zorder=3))
    for yy in gy:
        ax.add_patch(Circle((gx, yy), r, fc="white", ec=C.COL_MUTED, lw=0.6, zorder=3))


def panel_schematic(fig):
    x_l, x_r = 0.05, 2.62                      # inches
    ax = fig.add_axes([x_l / W, B_TOP / H + 0.03, (x_r - x_l) / W, (H - B_TOP - 0.05) / H - 0.03])
    ax.set_xlim(x_l, x_r)
    y_lo = B_TOP + 0.03 * H
    ax.set_ylim(y_lo, H - 0.02)
    ax.axis("off")
    top = H - 0.02
    ax.text(0.33, top - 0.02, f"{N} front members (Pareto front)", fontsize=6.6, fontweight="bold", va="top")
    cw, ch, cy = 0.62, 0.46, top - 0.72
    xs = [0.28, 1.04, 1.86]
    for k, x in enumerate(xs):
        ax.add_patch(Rectangle((x, cy), cw, ch, fc="white", ec=C.COL_KEPT_OFF, lw=0.6))
        toy(ax, x, cy, cw, ch, TOY_MEMBERS[k], pad_x=0.09, pad_y=0.04, r=0.026, sq=0.025)
    ax.text(1.75, cy + ch / 2, "…", ha="center", va="center", fontsize=7, color=C.COL_MUTED)
    for x, lab in zip(xs, ["member 1", "member 2", f"member {N}"]):
        ax.text(x + cw / 2, cy - 0.04, lab, ha="center", va="top", fontsize=5.8, color=C.COL_MUTED)
    # funnel
    cen = [x + cw / 2 for x in xs]
    xc = cen[1]
    y_from, y_join, y_to = cy - 0.17, cy - 0.25, cy - 0.40
    for x in cen:
        ax.plot([x, x], [y_from, y_from - 0.03], color=C.COL_MUTED, lw=0.6)
        ax.plot([x, xc], [y_from - 0.03, y_join], color=C.COL_MUTED, lw=0.6)
    ax.add_patch(FancyArrowPatch((xc, y_join), (xc, y_to), arrowstyle="-|>", mutation_scale=6, lw=0.6,
                                 color=C.COL_MUTED, shrinkA=0, shrinkB=0))
    ax.text(xc + 0.07, (y_join + y_to) / 2, f"kept: carried by ≥ {KMIN} of {N} (50%)", fontsize=6,
            fontweight="bold", color=C.COL_KEPT, va="center")
    ax.text(xc - 0.07, (y_join + y_to) / 2, "illustrative", fontsize=5.8, style="italic", color=C.COL_MUTED,
            va="center", ha="right")
    # consensus box
    bx0, bx1, by1 = 0.28, 2.48, y_to
    by0 = by1 - 0.62
    ax.add_patch(Rectangle((bx0, by0), bx1 - bx0, by1 - by0, fc=to_rgba(C.COL_KEPT, 0.07), ec=C.COL_KEPT, lw=0.8))
    ax.text(bx0 + 0.06, by1 - 0.05, "consensus network", fontsize=6.4, fontweight="bold", va="top")
    toy(ax, bx0 + 0.25, by0 + 0.02, bx1 - bx0 - 0.5, by1 - by0 - 0.14, range(len(TOY_EDGES)), pad_x=0.16,
        pad_y=0.04, r=0.032, sq=0.032, consensus=True)
    # legend
    ly = by0 - 0.12
    ax.add_patch(Rectangle((0.30, ly - 0.025), 0.05, 0.05, fc=C.COL_MUTED, ec="none"))
    ax.text(0.39, ly, "factor in one window", fontsize=5.6, va="center", color=C.COL_MUTED)
    ax.add_patch(Circle((1.30, ly), 0.026, fc="white", ec=C.COL_MUTED, lw=0.6))
    ax.text(1.35, ly, "target gene", fontsize=5.6, va="center", color=C.COL_MUTED)
    ax.plot([1.86, 2.00], [ly, ly], color=C.COL_KEPT_OFF, lw=0.7, ls=(0, (2.5, 1.6)))
    ax.text(2.04, ly, "dropped", fontsize=5.6, va="center", color=C.COL_MUTED)
    ax.text(0.30, ly - 0.12, "edge color: activation (blue) or repression (red); width ~ support",
            fontsize=5.4, va="center", color=C.COL_MUTED)


# ------------------------------------------------------------------ panel a, cumulative strip
def panel_cumulative(fig, ge):
    ax = fig.add_axes([3.35 / W, (B_TOP + 0.62) / H, 3.6 / W, 1.35 / H])
    k = np.arange(1, N + 1)
    v = ge.to_numpy()
    drop = k <= KMIN
    keep = k >= KMIN
    ax.fill_between(k[drop], 0, v[drop], step="mid", color=C.COL_KEPT_OFF, alpha=0.35, lw=0)
    ax.fill_between(k[keep], 0, v[keep], step="mid", color=C.COL_KEPT, alpha=0.22, lw=0)
    ax.plot(k, v, color=C.COL_TEXT, lw=0.9, drawstyle="steps-mid")
    ax.axvline(KMIN, color=C.COL_TEXT, lw=0.7, ls=(0, (3, 2)))
    ax.text(KMIN, 470_000, "50%", ha="center", va="bottom", fontsize=6.3, fontweight="bold")
    ax.scatter([KMIN], [ge[KMIN]], s=12, color=C.COL_KEPT, zorder=5, ec="white", lw=0.4)
    ax.text(KMIN + 1.2, ge[KMIN] + 24_000, f"kept: {ge[KMIN]:,} edges", fontsize=6.3, fontweight="bold",
            color=C.COL_KEPT, va="bottom")
    ax.text(1.5, ge[1] + 12_000, f"{ge[1]:,} candidate edges", fontsize=5.8, color=C.COL_MUTED, va="bottom")
    ax.text(N, ge[N] - 22_000, f"{ge[N]:,}\nin all {N}", fontsize=5.8, color=C.COL_MUTED, va="top", ha="right",
            linespacing=1.1)
    ax.set_xlim(1, N)
    ax.set_ylim(0, 470_000)
    ax.set_xticks([1, 11, 21, KMIN, 41, 51, N])
    ax.set_yticks([0, 100_000, 200_000, 300_000, 400_000])
    ax.set_yticklabels(["0", "100k", "200k", "300k", "400k"])
    ax.set_xlabel(f"$k$ (front members, of {N})")
    ax.set_ylabel(f"edges carried by ≥ $k$ members")
    return ax


# ------------------------------------------------------------------ panel b
Q_CM, L_COL, C_COL = plt.get_cmap("Purples"), {0.0: "#f2f2f2", 0.25: "#c4c4c4", 0.5: "#7f7f7f"}, \
    {95: "#dbe3ea", 100: "#4f6475"}


def qlab(q):
    return f"{q:g}" if abs(q - 0.1) > 1e-9 else "0.10"


def q_col(q):
    return Q_CM(0.18 + 0.72 * C.Q_LEVELS.index(qlab(q)) / 4)


def p_col(p):
    return plt.get_cmap("Greens")(0.12 + 0.83 * (p - 0.01) / 0.08)


def panel_example(fig, m, ex, pres, ri, span):
    x_lab, x0, cw = 1.62, 1.68, 0.0505               # inches; 61 columns
    x1 = x0 + N * cw
    y_top = B_TOP - 0.20
    sh, sg = 0.10, 0.02                               # strip height / gap
    rh = 0.255                                        # edge row height
    ax = fig.add_axes([0, 0, 1, B_TOP / H])
    ax.set_xlim(0, W)
    ax.set_ylim(0, B_TOP)
    ax.axis("off")
    ax.text(x0 + N * cw / 2, B_TOP - 0.03, f"the {N} front members (columns), ordered by $q$, then $L$, $P$ and $c$",
            ha="center", va="top", fontsize=6.0, color=C.COL_MUTED)
    strips = [("q", "peak-call $q$", q_col), ("lfc", "effect-size floor $L$", lambda v: L_COL[v]),
              ("pct", "detection floor $P$", p_col), ("crci", "low-signal trim $c$", lambda v: C_COL[int(v)])]
    for s_i, (col, lab, cf) in enumerate(strips):
        yy = y_top - s_i * (sh + sg) - sh
        for j, r in m.iterrows():
            ax.add_patch(Rectangle((x0 + j * cw, yy), cw, sh, fc=cf(r[col]), ec="white", lw=0.25))
        ax.text(x0 - 0.05, yy + sh / 2, lab, ha="right", va="center", fontsize=5.8, color=C.COL_MUTED)
        if col == "q":
            for q, g in m.groupby("q"):
                ax.text(x0 + (g.index.min() + len(g) / 2) * cw, yy + sh / 2, qlab(q), ha="center", va="center",
                        fontsize=5.0, color="white" if q >= 0.1 else C.COL_TEXT)
        if col == "lfc":
            for (q, lf), g in m.groupby(["q", "lfc"]):
                if len(g) >= 4 and g.index.max() - g.index.min() + 1 == len(g):
                    ax.text(x0 + (g.index.min() + len(g) / 2) * cw, yy + sh / 2, f"{lf:g}", ha="center",
                            va="center", fontsize=5.0, color="white" if lf >= 0.5 else C.COL_TEXT)
    # strip keys (P ramp and c) at the right of the first two strips
    kx = x1 + 0.12
    y_p = y_top - sh
    ax.text(kx, y_p + sh / 2, "$P$:", ha="left", va="center", fontsize=5.6, color=C.COL_MUTED)
    ax.text(kx + 0.17, y_p + sh / 2, "0.01", ha="left", va="center", fontsize=5.2, color=C.COL_MUTED)
    for i, p in enumerate(C.P_LEVELS):
        ax.add_patch(Rectangle((kx + 0.40 + i * 0.07, y_p), 0.07, sh, fc=p_col(p), ec="none"))
    ax.text(kx + 0.40 + 9 * 0.07 + 0.03, y_p + sh / 2, "0.09", ha="left", va="center", fontsize=5.2,
            color=C.COL_MUTED)
    y_c = y_top - (sh + sg) - sh
    ax.text(kx, y_c + sh / 2, "$c$:", ha="left", va="center", fontsize=5.6, color=C.COL_MUTED)
    for i, c in enumerate((95, 100)):
        ax.add_patch(Rectangle((kx + 0.17 + i * 0.40, y_c), 0.12, sh, fc=C_COL[c], ec="none"))
        ax.text(kx + 0.32 + i * 0.40, y_c + sh / 2, str(c), ha="left", va="center", fontsize=5.2,
                color=C.COL_MUTED)
    # representative marker
    y_rows_top = y_top - 4 * (sh + sg) - 0.12
    ax.scatter([x0 + (ri + 0.5) * cw], [y_rows_top + 0.06], marker="v", s=9, color=C.COL_RING, zorder=6, lw=0)
    # right-hand column headers
    cols_x = dict(support=x1 + 0.27, verdict=x1 + 0.70, weight=x1 + 1.18, range=x1 + 1.82)
    hy = y_rows_top + 0.05
    for key, lab in (("support", f"support\n(of {N})"), ("verdict", f"verdict\n(≥ {KMIN})"),
                     ("weight", "consensus\nweight"), ("range", "member-weight\nrange")):
        ax.text(cols_x[key], hy, lab, ha="center", va="bottom", fontsize=5.8, fontweight="bold", linespacing=1.1)
    # rows
    for k, r in ex.reset_index(drop=True).iterrows():
        yb = y_rows_top - (k + 1) * rh
        acc = r.verdict == "kept"
        pr = pres[pres.gene_id == r.gene_id].sort_values("member").carries_edge.to_numpy()
        for j in range(N):
            fc = (C.COL_KEPT if acc else C.COL_KEPT_OFF) if pr[j] else COL_ABSENT
            ax.add_patch(Rectangle((x0 + j * cw + 0.004, yb + 0.03), cw - 0.008, rh - 0.06, fc=fc, ec="none"))
        ax.text(x_lab, yb + rh * 0.66, r.gene_name, ha="right", va="center", fontsize=6.3, fontweight="bold")
        ax.text(x_lab, yb + rh * 0.26, r.reason, ha="right", va="center", fontsize=5.4, color=C.COL_MUTED)
        ax.text(cols_x["support"], yb + rh / 2, f"{r.support_of_61}", ha="center", va="center", fontsize=6.3,
                fontweight="bold")
        ax.text(cols_x["verdict"], yb + rh / 2, r.verdict, ha="center", va="center", fontsize=6.2,
                color=C.COL_KEPT if acc else C.COL_MUTED, fontweight="bold" if acc else "normal")
        if acc:
            ax.text(cols_x["weight"], yb + rh / 2, f"{r.consensus_weight:+.2f}".replace("-", "−"), ha="center", va="center",
                    fontsize=6.3, fontweight="bold", color=C.ACT if r.consensus_weight > 0 else C.REP)
        else:
            ax.text(cols_x["weight"], yb + rh / 2, "–", ha="center", va="center", fontsize=6.3, color=C.COL_MUTED)
        ax.text(cols_x["range"], yb + rh / 2, f"{r.member_weight_min:+.2f} to {r.member_weight_max:+.2f}".replace("-", "−"),
                ha="center", va="center", fontsize=5.9, color=C.COL_MUTED)
    y_end = y_rows_top - len(ex) * rh
    ax.add_patch(Rectangle((x0 + ri * cw, y_end + 0.01), cw, y_rows_top - y_end - 0.01, fill=False, ec=C.COL_RING,
                           lw=1.0, zorder=5))
    # cell legend + footnote
    fy = y_end - 0.11
    lx = x0
    for fc, lab in ((C.COL_KEPT, "carried, edge kept"), (C.COL_KEPT_OFF, "carried, edge dropped"),
                    (COL_ABSENT, "not carried")):
        ax.add_patch(Rectangle((lx, fy - 0.035), 0.09, 0.07, fc=fc, ec="#c8cdd0" if fc == COL_ABSENT else "none",
                               lw=0.3))
        ax.text(lx + 0.13, fy, lab, fontsize=5.7, va="center")
        lx += 1.12
    ax.scatter([lx + 0.04], [fy], marker="s", s=14, facecolor="none", edgecolor=C.COL_RING, lw=0.9)
    ax.text(lx + 0.13, fy, "representative setting", fontsize=5.7, va="center")
    ax.text(0.22, fy - 0.16, f"{TF}, window {span} (center {T_H:.2f} h): 969 target genes carry an edge in at "
            "least one front member; six shown.\nEach edge is carried by exactly the members that are at least as "
            "permissive as its own threshold values.", fontsize=5.6, color=C.COL_MUTED, va="top", linespacing=1.2)



def compute():
    n, ge, m, z, ri = load()
    de, span = de_values()
    ex, pres = examples(m, z, de)
    assert len(z["genes"]) == 969
    return dict(n=n, ge=ge, m=m, ri=ri, span=span, ex=ex, pres=pres)


def tables(c):
    """cumulative_support, front_members_order, example_edges and example_edges_by_member, as in the original."""
    n, ge, m, ri, ex, pres = c["n"], c["ge"], c["m"], c["ri"], c["ex"], c["pres"]
    cum = pd.DataFrame(dict(k=ge.index, edges_carried_by_at_least_k=ge.to_numpy(),
                            edges_carried_by_exactly_k=n.to_numpy(), kept_at_50pct=ge.index >= KMIN))
    mm = C.grid_params_table(m.assign(q=m.q.astype(str)))
    mm.insert(0, "member", np.arange(1, N + 1))
    mm["low_signal_trim_c"] = m.crci.astype(int)
    mm["member_edges"] = m.edges
    mm["representative_setting"] = np.arange(N) == ri
    exr = ex.assign(reason=ex.reason.str.replace("$", "", regex=False).str.replace(r"\bar{Q}", "Qbar", regex=False)
              .str.replace(r"\pi", "pi", regex=False))

    return dict(cumulative_support=cum, front_members_order=mm, example_edges=exr,
                example_edges_by_member=pres)


def figure(c):
    C.setup()
    fig = plt.figure(figsize=(W, H))
    panel_schematic(fig)
    panel_cumulative(fig, c["ge"])
    panel_example(fig, c["m"], c["ex"], c["pres"], c["ri"], c["span"])
    C.letter(fig, 0.02, H - 0.02, "A", H)
    C.letter(fig, 0.02, B_TOP + 0.02, "B", H)
    return fig
