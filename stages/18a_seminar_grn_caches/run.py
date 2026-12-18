"""Stage 18a: the network caches of the SM6 and SM7 panels.

The stage reads stored networks and tables. It runs no network step again. It also checks some
numbers against the stored results: the edge rule applied by hand gives the stored AP2XII-8 network,
the one-step stability of the representative setting gives the stored nb_stability, and the
consensus support and weights give the stored consensus networks.

Reads data/grid5/, data/consensus/, data/cnr/, data/de/pooled20/, data/common/, data/fronts/ and
outputs/11_pareto_front/fig3c_pareto_points.csv (run stage 11 first). Writes
outputs/18a_seminar_grn_caches/:

  SM6  grn_oat_sweep.csv            network size when one threshold moves away from the representative setting
       grn_rep_tf_per_window.csv    AP2XII-8 edges (positive, negative) in each window of the representative network
       grn_rep_factor_window.csv    edges of each factor in each window of the representative network
       grn_tf_de_gated.csv.gz       AP2XII-8 DE and CUT&RUN gates, and the edge rule applied by hand
       grn_tf_cnr_q0.075.csv.gz     AP2XII-8 peak-gene table at q = 0.075
       grn_tf_peaks_q0.075.csv.gz   AP2XII-8 peaks at q = 0.075
       grn_trim_MYB3_q0.075.csv     MYB3 peak-gene table with the c = 95 trim and the edges that it removes
  SM7  grn_s3_grid5.csv             the 630 grid networks: thresholds, size, objectives, front flag
       grn_s4_nb_rep.csv            AMI of the representative partition against each grid neighbour
       grn_s6_*                     support, weights and summary of the front_rea consensus (7 files)

Run: uv run python stages/18a_seminar_grn_caches/run.py
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import median_abs_deviation, norm

from tgrn_paper.agreement import compare_committed

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
OUT = ROOT / "outputs" / "18a_seminar_grn_caches"
RUNS = DATA / "grid5" / "runs"
CONS = DATA / "consensus"
CNR = DATA / "cnr"
FRONT = DATA / "fronts" / "front_rea.txt"
FIG3C = ROOT / "outputs" / "11_pareto_front" / "fig3c_pareto_points.csv"
DE_TABLE = DATA / "de/pooled20/AP2XII-8_RH.KD.2h.filtered10.annotations.nodupsPureCCA.de_pooled_time.csv.gz"
GENES = DATA / "common" / "genes.tsv.gz"

TF = "AP2XII-8"
WIN = "time_2.50h"
ARM, SEED, COMMIT = "ml_rea_dtc_eunone_lkaverage_cons", 0, "native"
REP = dict(q="0.075", lfc=0.25, pct=0.05, crci=95)          # representative setting (a front_rea member)
LEVELS = dict(q=["0.025", "0.05", "0.075", "0.10", "0.125"], lfc=[0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5],
              pct=[0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09], crci=[95, 100])
N_GENES = 5373                                              # gene union of the 630 grid networks
RX = re.compile(r"_lfc(?P<lfc>[\d.]+)_pct(?P<pct>[\d.]+)_.*__q(?P<q>[\d.]+)_crci(?P<crci>\d+)_")


def run_id(q, lfc, pct, crci) -> str:
    f = lambda x: ("%g" % x)  # noqa: E731
    return (f"de-pooled20-nodupsPureCCA__fdr0.05_lfc{f(lfc)}_pct{f(pct)}_t2__q{q}_crci{int(crci):03d}"
            "_as-promoter_overlap-w1000__w-logfc__ca-off")


def read_wide(path: Path) -> pd.DataFrame:
    return pd.read_csv(path).set_index(["time", "source_ids"])


def robust_z(x):
    return (x - x.median()) / (1.4826 * median_abs_deviation(x))


def norm_sv(x):
    ub = x.median() + 2 * 1.4826 * median_abs_deviation(x)
    return np.minimum(x, ub) / ub


def load_cnr(q: str) -> pd.DataFrame:
    cr = pd.read_csv(CNR / f"network_CnR_2026-08-11_nodups_q{q}_fe1.0.csv.gz")
    g = cr.groupby("peaks_file").signal_value
    cr["rZ"] = g.transform(robust_z)
    cr["sv_norm"] = g.transform(norm_sv)
    return cr


def load_de() -> pd.DataFrame:
    d = pd.read_csv(DE_TABLE, comment="#")
    start = d.interval.str.extract(r"(\d{3})m_to")[0].astype(int)
    d["time"] = ((start + 30) / 60 % 6).round(2)                 # window centre, h
    d["pct_expr_high"] = d[["pct_expr_cnd", "pct_expr_ref"]].max(axis=1)
    return d[["time", "gene_ids", "Qbar", "t_pooled", "p_adj", "pct_expr_high"]]


# ------------------------------------------------------------------ SM6 (seminar script 70, and 72 for one table)
def part_sm6() -> None:
    # 1. One-at-a-time sweep around REP, read from the stored networks
    rows = []
    for axis, levels in LEVELS.items():
        for v in levels:
            p = dict(REP)
            p[axis] = v
            d = RUNS / run_id(p["q"], p["lfc"], p["pct"], p["crci"])
            prm = json.load(open(d / "params.json"))["params"]
            assert prm["lfc"] == p["lfc"] and prm["pct"] == p["pct"] and prm["crci_pct"] == p["crci"] \
                and f"q{p['q']}_" in prm["cr_version"]
            nw = read_wide(d / "network_wide.csv.gz")
            tf = nw.xs(TF, level="source_ids")
            rows.append(dict(axis=axis, level=str(v), is_rep=(p == REP), edges_all=int(nw.notna().sum().sum()),
                             genes_all=int(nw.notna().any(axis=0).sum()), factors=int(nw.index.get_level_values(1).nunique()),
                             edges_tf=int(tf.notna().sum().sum()), genes_tf=int(tf.notna().any(axis=0).sum()),
                             pos_tf=int((tf > 0).sum().sum()), neg_tf=int((tf < 0).sum().sum())))
    pd.DataFrame(rows).to_csv(OUT / "grn_oat_sweep.csv", index=False)

    # 2. Representative network: AP2XII-8 in each window, and each factor in each window
    nw = read_wide(RUNS / run_id(**REP) / "network_wide.csv.gz")
    tf = nw.xs(TF, level="source_ids")
    per = pd.DataFrame({"pos": (tf > 0).sum(axis=1), "neg": (tf < 0).sum(axis=1)})
    per.index = [float(s.replace("time_", "").replace("h", "")) for s in per.index]
    per.to_csv(OUT / "grn_rep_tf_per_window.csv", index_label="time")
    nw.notna().sum(axis=1).unstack("time").to_csv(OUT / "grn_rep_factor_window.csv")

    # 3. AP2XII-8 inputs and the edge rule applied by hand, checked against the stored network
    de = load_de()
    cr = load_cnr(REP["q"])
    a = cr[cr.factor_name == TF].set_index("gene_id")
    thr = norm.ppf(1 - REP["crci"] / 100)
    de["DE"] = (de.p_adj <= 0.05) & (de.Qbar.abs() >= REP["lfc"]) & (de.pct_expr_high >= REP["pct"]) & (de.t_pooled.abs() >= 2)
    de["peak"] = de.gene_ids.isin(a.index)
    de["peak_pass"] = de.gene_ids.map((a.signal_value > 0) & (a.rZ > thr)).fillna(False).astype(bool)
    de["signal_value"] = de.gene_ids.map(a.signal_value)
    de["rZ"] = de.gene_ids.map(a.rZ)
    de["sv_norm"] = de.gene_ids.map(a.sv_norm)
    de["edge"] = de.DE & de.peak_pass
    de["score"] = np.where(de.edge, -de.Qbar * de.sv_norm, np.nan)
    st = tf.stack().rename("w").reset_index()
    st.columns = ["time", "gene_ids", "w"]
    st["time"] = st.time.str.replace("time_", "").str.replace("h", "").astype(float)
    m = de[de.edge].merge(st.dropna(), on=["time", "gene_ids"], how="outer", indicator=True)
    assert (m._merge == "both").all(), m._merge.value_counts()
    assert np.allclose(m.score, m.w)
    print(f"network construction: the edge rule applied by hand gives the stored {TF} network ({len(m)} edges)")
    de.to_csv(OUT / "grn_tf_de_gated.csv.gz", index=False)
    a.reset_index().to_csv(OUT / f"grn_tf_cnr_q{REP['q']}.csv.gz", index=False)
    pk = CNR / f"peakcalls/2026-08-11_nodups_q{REP['q']}_fe1.0/{a.peaks_file.iloc[0]}"
    peaks = pd.read_csv(pk, sep="\t", header=None, usecols=[0, 1, 2, 6, 9], names=["chrom", "start", "end", "fe", "summit"])
    peaks.to_csv(OUT / f"grn_tf_peaks_q{REP['q']}.csv.gz", index=False)

    # 4. A factor where the c = 95 trim removes genes: its peak-gene table and the edges each gene loses
    factor, q = "MYB3", REP["q"]
    t = cr[cr.factor_name == factor].copy()
    names = pd.read_csv(GENES, sep="\t", usecols=["gene_id", "name"]).set_index("gene_id")["name"]
    t["name"] = t.gene_id.map(names)
    t["trimmed"] = t.rZ <= thr
    full = read_wide(RUNS / run_id(q, REP["lfc"], REP["pct"], 100) / "network_wide.csv.gz")
    trim = read_wide(RUNS / run_id(q, REP["lfc"], REP["pct"], 95) / "network_wide.csv.gz").reindex(index=full.index, columns=full.columns)
    lost = (full.notna() & trim.isna()).xs(factor, level="source_ids").sum(axis=0)
    t["edges_lost"] = t.gene_id.map(lost).fillna(0).astype(int)
    t.to_csv(OUT / f"grn_trim_{factor}_q{q}.csv", index=False)


# ------------------------------------------------------------------ SM7 grid (seminar script 73a, part grid)
def sel(df: pd.DataFrame) -> pd.DataFrame:
    return df[(df.arm == ARM) & (df.seed.astype(int) == SEED) & (df.commitment == COMMIT)]


def part_grid() -> None:
    g = sel(pd.read_csv(DATA / "grid5/scores_grid.tsv", sep="\t", low_memory=False))
    s = sel(pd.read_csv(DATA / "grid5/scores.tsv", sep="\t", low_memory=False))
    gc = ["run_id", "grid_n_genes", "cl_reach", "nb_stability", "nb_stability_min_axis", "nb_stability_n_compared",
          "nb_stability_n_below_floor", "nb_n_neighbours", "nbs_lfc_min", "nbs_pct_min", "nbs_cr_version_min",
          "nbs_lfc_n", "nbs_pct_n", "nbs_cr_version_n", "nbx_crci_pct_ami"]
    sc = ["run_id", "edges", "n_targets", "n_sources", "cl_universe", "cl_committed", "cl_k", "cl_by_support_floor",
          "cl_by_size_floor", "mlr_rnative_pooled", "mlr_rnative_pairs_pooled", "mlr_rnative_classes",
          "p_lfc", "p_pct", "p_crci_pct", "p_cr_version"]
    d = g[gc].merge(s[sc], on="run_id", validate="1:1")
    assert len(d) == 630, len(d)
    par = d.run_id.str.extract(RX)
    d["q"] = par.q
    d["lfc"] = par.lfc.astype(float)
    d["pct"] = par.pct.astype(float)
    d["crci"] = par.crci.astype(int)
    assert d[["q", "lfc", "pct", "crci"]].drop_duplicates().shape[0] == 630
    # Thresholds of the run ID against the recorded run parameters
    assert np.allclose(d.lfc, d.p_lfc) and np.allclose(d.pct, d.p_pct) and (d.crci == d.p_crci_pct).all()
    assert all(f"_q{q}_" in v for q, v in zip(d.q, d.p_cr_version))
    assert all(rid == run_id(q, lfc, pct, crci) for rid, q, lfc, pct, crci in d[["run_id", "q", "lfc", "pct", "crci"]].itertuples(index=False))
    assert (d.grid_n_genes == N_GENES).all()
    assert np.allclose(d.cl_reach, d.cl_committed / N_GENES, atol=1e-6)
    f3 = pd.read_csv(FIG3C).set_index("run_id").loc[d.run_id]
    for c in ("cl_reach", "nb_stability", "mlr_rnative_pooled"):
        assert np.allclose(f3[c].to_numpy(), d[c].to_numpy()), c
    d["on_front"] = f3.on_front.to_numpy()
    d.drop(columns=["p_lfc", "p_pct", "p_crci_pct", "p_cr_version"]).to_csv(OUT / "grn_s3_grid5.csv", index=False)


# ------------------------------------------------------------------ SM7 one-step stability (73a, part nb)
def labels(rid: str) -> pd.Series:
    lab = pd.read_csv(RUNS / rid / "clusters" / ARM / "labels.csv.gz", index_col=0)
    return lab.cluster_ids.astype(str)


def part_nb() -> None:
    rep = run_id(**REP)
    L0 = labels(rep)
    rows = []
    for axis, levels in LEVELS.items():
        i = levels.index(REP[axis])
        for j in (i - 1, i + 1):
            if not 0 <= j < len(levels):
                continue
            p = dict(REP)
            p[axis] = levels[j]
            c = compare_committed(L0, labels(run_id(**p)))
            rows.append(dict(axis=axis, level=str(levels[j]), ami=c["ami_committed"], n_shared=c["n_common_committed"],
                             eligible=axis != "crci"))
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "grn_s4_nb_rep.csv", index=False)
    g = pd.read_csv(OUT / "grn_s3_grid5.csv").set_index("run_id").loc[rep]
    got = r[r.eligible].ami.min()
    assert abs(got - g.nb_stability) < 1e-6, (got, g.nb_stability)
    print(f"parameter sweep: minimum AMI over the eligible neighbors {got:.12f}, stored nb_stability {g.nb_stability}")


# ------------------------------------------------------------------ SM7 consensus (seminar script 76a)
def part_consensus() -> None:
    ids = [ln.strip() for ln in open(FRONT) if ln.strip()]
    assert len(ids) == len(set(ids)) == 61
    par = pd.DataFrame([{**{k: float(v) for k, v in RX.search(i).groupdict().items()}, "run_id": i} for i in ids])
    par = par.sort_values(["q", "lfc", "pct", "crci"]).reset_index(drop=True)
    ids = list(par.run_id)
    nets = {i: read_wide(RUNS / i / "network_wide.csv.gz") for i in ids}
    rows = sorted(set().union(*[set(n.index) for n in nets.values()]))
    cols = sorted(set().union(*[set(n.columns) for n in nets.values()]))
    index = pd.MultiIndex.from_tuples(rows)
    R, C, N = len(rows), len(cols), len(ids)
    cnt = np.zeros((R, C), np.int16)
    tot = np.zeros((R, C))
    npos = np.zeros((R, C), np.int16)
    wmin = np.full((R, C), np.inf)
    wmax = np.full((R, C), -np.inf)
    qspread = np.zeros((R, C))                    # max within-q-group spread of the weight of a cell
    qmin, qmax = {}, {}
    edges_m, masks = [], []
    for i, rid in enumerate(ids):
        V = nets[rid].reindex(index=index, columns=cols).to_numpy(float)
        m = np.isfinite(V)
        cnt += m
        tot += np.where(m, V, 0)
        npos += (V > 0)
        wmin = np.where(m, np.minimum(wmin, V), wmin)
        wmax = np.where(m, np.maximum(wmax, V), wmax)
        q = par.q[i]
        if q not in qmin:
            qmin[q] = np.full((R, C), np.inf)
            qmax[q] = np.full((R, C), -np.inf)
        qmin[q] = np.where(m, np.minimum(qmin[q], V), qmin[q])
        qmax[q] = np.where(m, np.maximum(qmax[q], V), qmax[q])
        masks.append(m)
        edges_m.append(dict(run_id=rid, edges=int(m.sum()), genes=int(m.any(0).sum()),
                            factors=int(len({rows[r][1] for r in np.flatnonzero(m.any(1))}))))
    for q in qmin:
        sp = np.where(np.isfinite(qmin[q]), qmax[q] - qmin[q], 0)
        qspread = np.maximum(qspread, sp)
    par = par.merge(pd.DataFrame(edges_m), on="run_id")
    present = cnt > 0
    nneg = cnt - npos
    mixed = present & (npos > 0) & (nneg > 0)
    rel = np.where(present, (wmax - wmin) / np.maximum(np.abs(wmin), np.abs(wmax)), np.nan)

    # Cross-check against the stored support table and consensus networks
    sup = read_wide(CONS / "front_rea__cons50/consensus/support.csv.gz").reindex(index=index, columns=cols).fillna(0).to_numpy(int)
    assert (sup == cnt).all(), "support mismatch"
    checks = {}
    for pct in (33, 50, 67):
        cw = read_wide(CONS / f"front_rea__cons{pct}/network_wide.csv.gz")
        meta = json.load(open(CONS / f"front_rea__cons{pct}/consensus/meta.json"))
        kmin = int(np.ceil(pct * N / 100 - 1e-9))
        acc = cnt >= kmin
        mine = np.where(acc, tot / np.maximum(cnt, 1), np.nan)
        stored = cw.reindex(index=index, columns=cols).to_numpy(float)
        assert (np.isfinite(stored) == acc).all()
        assert np.allclose(stored[acc], mine[acc], rtol=0, atol=1e-12)
        assert meta["accepted_edges"] == int(acc.sum()) and meta["kept"]["genes"] == int(acc.any(0).sum())
        checks[pct] = dict(kmin=kmin, edges=int(acc.sum()), genes=int(acc.any(0).sum()),
                           factors=meta["kept"]["factors"], factor_names=meta["kept"]["factor_names"])
    print("consensus: support and weights give the stored front_rea consensus networks (33, 50, 67)")

    # Support curve k = 1..N
    fac = np.array([r[1] for r in rows])
    curve = []
    for k in range(1, N + 1):
        acc = cnt >= k
        curve.append(dict(k=k, edges=int(acc.sum()), genes=int(acc.any(0).sum()), factors=len(set(fac[acc.any(1)]))))
    pd.DataFrame(curve).to_csv(OUT / "grn_s6_support_curve.csv", index=False)
    hist = np.bincount(cnt[present], minlength=N + 1)
    pd.DataFrame(dict(support=np.arange(N + 1), edges=hist)).to_csv(OUT / "grn_s6_support_hist.csv", index=False)

    # Consensus (50 %) against the members and the representative member
    acc = cnt >= checks[50]["kmin"]
    par["in_cons50"] = [int((mk & acc).sum()) for mk in masks]
    par.to_csv(OUT / "grn_s6_members.csv", index=False)
    cons = np.where(acc, tot / np.maximum(cnt, 1), np.nan)
    rep_id = run_id(**REP)
    ri = ids.index(rep_id)
    Vrep = nets[rep_id].reindex(index=index, columns=cols).to_numpy(float)
    rep_m = np.isfinite(Vrep)
    times = sorted({r[0] for r in rows})
    factors = sorted(set(fac))
    fw = pd.DataFrame(0, index=factors, columns=times)
    for r, (t, f) in enumerate(rows):
        fw.loc[f, t] += int(acc[r].sum())
    fw.to_csv(OUT / "grn_s6_cons50_factor_window.csv")
    both = acc & rep_m
    rng = np.random.default_rng(0)
    bi = np.flatnonzero(both.ravel())
    samp = rng.choice(bi, 20000, replace=False)
    pd.DataFrame(dict(cons=cons.ravel()[samp], rep=Vrep.ravel()[samp], support=cnt.ravel()[samp],
                      wmin=wmin.ravel()[samp], wmax=wmax.ravel()[samp])).to_csv(OUT / "grn_s6_weight_sample.csv.gz", index=False)
    summ = dict(
        n_members=N, union_edges=int(present.sum()), union_genes=int(present.any(0).sum()),
        union_factors=len(set(fac[present.any(1)])), edges_in_all=int((cnt == N).sum()), edges_in_one=int((cnt == 1).sum()),
        median_support_union=float(np.median(cnt[present])), largest_member=par.loc[par.edges.idxmax(), "run_id"],
        largest_member_edges=int(par.edges.max()), largest_member_equals_union=bool(par.edges.max() == present.sum()),
        member_edges_min=int(par.edges.min()), member_edges_median=float(par.edges.median()), member_edges_max=int(par.edges.max()),
        member_genes_min=int(par.genes.min()), member_genes_max=int(par.genes.max()),
        mixed_sign_edges=int(mixed.sum()), max_within_q_spread=float(qspread.max()),
        rel_spread_median_kept=float(np.nanmedian(rel[acc])), rel_spread_p90_kept=float(np.nanpercentile(rel[acc], 90)),
        rel_spread_zero_frac_kept=float(np.mean(rel[acc] < 1e-12)),
        thresholds=checks,
        cons50_pos=int((cons[acc] > 0).sum()), cons50_neg=int((cons[acc] < 0).sum()),
        hdac5_cons50_edges=int(acc[fac == "HDAC5"].sum()), hdac5_cons50_genes=int(acc[fac == "HDAC5"].any(0).sum()),
        hdac5_union_edges=int(present[fac == "HDAC5"].sum()), hdac5_max_support=int(cnt[fac == "HDAC5"].max()),
        hdac5_members_with=int(par.factors.eq(21).sum()),
        rep=dict(edges=int(rep_m.sum()), in_cons=int(both.sum()), not_in_cons=int((rep_m & ~acc).sum()),
                 cons_not_in_rep=int((acc & ~rep_m).sum()), genes=int(rep_m.any(0).sum()),
                 genes_both=int((rep_m.any(0) & acc.any(0)).sum()),
                 weight_corr=float(np.corrcoef(cons[both], Vrep[both])[0, 1]),
                 support_of_rep_edges_median=float(np.median(cnt[rep_m]))),
        cons_tf_edges=int(acc[fac == TF].sum()), cons_tf_genes=int(acc[fac == TF].any(0).sum()),
        cons_tf_pos=int((cons[fac == TF][acc[fac == TF]] > 0).sum()),
    )
    json.dump(summ, open(OUT / "grn_s6_summary.json", "w"), indent=1, default=str)

    # AP2XII-8 in the 2-3 h window: presence and weight in each member, for each union gene of that row
    r = rows.index((WIN, TF))
    g = np.flatnonzero(present[r])
    P = np.zeros((N, len(g)), bool)
    W = np.full((N, len(g)), np.nan)
    for i, rid in enumerate(ids):
        n = nets[rid]
        if (WIN, TF) in n.index:
            v = n.loc[(WIN, TF)].reindex([cols[j] for j in g]).to_numpy(float)
            P[i] = np.isfinite(v)
            W[i] = v
    np.savez_compressed(OUT / "grn_s6_tf_window.npz", genes=np.array([cols[j] for j in g]), P=P, W=W,
                        support=cnt[r, g], cons=cons[r, g], rep_index=ri)


def main() -> None:
    if not FIG3C.is_file():
        raise SystemExit(f"{FIG3C.relative_to(ROOT)} is missing: run stage 11 first")
    OUT.mkdir(parents=True, exist_ok=True)
    part_sm6()
    part_grid()
    part_nb()
    part_consensus()
    print(f"wrote the source data of the network-construction, parameter-sweep and consensus panels to {OUT.relative_to(ROOT)}/")


if __name__ == "__main__":
    main()
