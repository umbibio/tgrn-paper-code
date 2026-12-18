"""Fig 4B (Fig 5C before the v8 manuscript) card numbers: the functional-annotation (FA) imputation of
each card's term.

A copy of tgrn-figures planning/fig5c_annotation_cards_2026-10-28_fa4619/fa_imputation_counts.py
(FA "final" variant), with the GO part of card_terms_check.py from the same folder (go_row), see
NOTICE. For each of the 8 Fig 4B cards (community, card term) it counts the members whose FA calls
include the term ("imputed"), splits them by prior curated annotation ("known"), and gives three
"test passed" flags:

    hl  hyperLOPIT compartment enrichment q (communities_localization.csv). rea028 (curated
        budding set) has no hyperLOPIT analog: "na".
    go  curated GO / gene-set enrichment (toxodb annotation, q_global < 0.05 on an
        over-represented row), from the GO enrichment table of the REA communities.
    fa  one-sided hypergeometric test of the FA calls: P(X >= k), k = members with the term
        imputed, n = community size, K = genes with the term imputed, N = 4,619 clustered genes.
        BH over 108 communities x the 7 card terms (6 GO terms + BUD) = 756 tests.

FA calls: gene_functional_assignments.csv.gz (model REA; curated GO, top 3 labels per gene) and
the BUD calls of dual_gene_calls.csv.gz (model REA, statistic raw_global, catalog mj_manual).
A gene has the term imputed if one of its calls is the term or a catalog descendant of it.
Known: the gene is a member of the term's curated set (propagated memberships of the annotator
catalog), or of the curated BUD set (gene_sets.tsv) for rea028.

Changes to the copy:
  * The catalog (set names, memberships, descendants) comes from the annotator foundation tables
    (final variant) and not from the sqrt v5_payload.json. Within the 4,619 analysis genes the
    memberships are the same as in the payload, and the descendants of the card terms are the same
    (checked on 2026-12-17, see NOTES.md).
  * The cross-check of the memberships against the raw ToxoDB GAF and go.obo is not made (these
    files are not in the repository). The check against the membership flag of the dual calls is
    kept. The check of the analysis universe against model_universe.csv.gz is not made.
  * Only the GO columns of card_terms_check.csv that the cards use are computed (go_row).
  * The two tables are returned, not written.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

import assets as A
from common import DATA
from legacy_csv import legacy_float, read_csv, roundtrip

ANN = DATA / "annotation"
TIGHT = ANN / "community_functional_tightness"
ASG = TIGHT / "gene_functional_assignments.csv.gz"
STATES = TIGHT / "gene_functional_states.csv.gz"
TSUM = TIGHT / "community_tightness_summary.csv"
DUAL = ANN / "community_composition_v2_11" / "dual_gene_calls.csv.gz"
FOUND = ANN / "foundation"
MEMBERS = DATA / "communities" / "members_long.csv.gz"
LOC_FULL = DATA / "communities" / "communities_localization.csv"
GENE_SETS = DATA / "common" / "gene_sets.tsv"
GO_ENRICH = DATA / "consensus" / "front_rea__cons50" / "go" / "ml_rea_dtc_eunone_lkaverage_cons" / "enrichment.csv.gz"

ALPHA = 0.05
MODEL = "REA"
# card order = Fig 5C (peak time); term per card = the GO test's anchor
CARDS = [
    ("a", "rea012", "dense granule", "GO:0020026", "dense granule"),
    ("b", "rea007", "ribosome", "GO:0005840", "ribosome"),
    ("3", "rea028", "daughter cell budding", "BUD", None),            # hyperLOPIT: n/a
    ("2", "rea009", "rhoptry", "GO:0020008", "rhoptry"),
    ("1", "rea002", "rhoptry", "GO:0020008", "rhoptry"),
    ("c", "rea005", "apical complex", "GO:0020007", "apical complex"),
    ("d", "rea018", "IMC", "GO:0070258", "IMC"),
    ("e", "rea006", "microneme", "GO:0020009", "microneme"),
]
GENE = {"rea002": "ROP65", "rea009": "ROP67", "rea028": "ACM1"}
REA028_ER = "ER"            # the current card's (non-significant) compartment, CSV only
# the catalog descendants of the card terms (fixed values of the original docstring: only apical
# complex has catalog descendants)
CARD_DESC = {"GO:0020007": {"GO:0020008", "GO:0020009", "GO:0020010"}}


def bh(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1.0)
    return out


def go_row(enr: pd.DataFrame, cid: str, term: str, ann: str) -> dict:
    """card_terms_check.go_row: the GO enrichment row of (community, term, annotation)."""
    r = enr[(enr.cluster_id == cid) & (enr.GO == term) & (enr.annotation == ann)]
    if r.empty:
        return dict(k=np.nan, n=np.nan, K=np.nan, U=np.nan, fold=np.nan, p=np.nan,
                    q=np.nan, q_cluster=np.nan, direction="not tested", sig=False)
    r = r.iloc[0]
    if r.e == "e":
        q, qc = float(r.q_global), float(r.q_cluster)
    else:
        # under-represented row: the stored q is for depletion. Our pairs all have
        # k == 0 here (asserted below), so the one-sided enrichment P(X >= 0) = 1.
        assert int(r.k) == 0, (cid, term, ann, r.k)
        q, qc = 1.0, 1.0
    return dict(k=int(r.k), n=int(r.cluster_size), K=int(r.term_size), U=int(r.universe),
                fold=float(r.fold), p=float(r.PVAL) if r.e == "e" else 1.0,
                q=q, q_cluster=qc, direction=r.e, sig=bool(r.e == "e" and r.q_global < ALPHA))


def go_card_check() -> pd.DataFrame:
    """The toxodb GO columns of card_terms_check.csv for the 8 cards (index cluster_id)."""
    # the 8 rows only, with the numbers parsed as pandas 3.0 parsed them (legacy_float)
    enr = pd.read_csv(GO_ENRICH, dtype=str, keep_default_na=False,
                      usecols=["annotation", "CID", "GO", "e", "k", "cluster_size", "term_size", "universe",
                               "fold", "PVAL", "q_global", "q_cluster"])
    enr["cluster_id"] = enr["CID"].str.replace(r"^ml", "rea", regex=True)
    want = {(cid, "TGCUS:0000001" if term == "BUD" else term) for _, cid, _, term, _ in CARDS}
    enr = enr[[(c, g) in want for c, g in zip(enr["cluster_id"], enr["GO"])]].copy()
    for c in ("k", "cluster_size", "term_size", "universe"):
        enr[c] = enr[c].astype(int)
    for c in ("fold", "PVAL", "q_global", "q_cluster"):
        enr[c] = [legacy_float(v) for v in enr[c]]
    rows = []
    for badge, cid, card_term, term, hl_comp in CARDS:
        anchor = "TGCUS:0000001" if term == "BUD" else term
        g = go_row(enr, cid, anchor, "toxodb")
        rows.append(dict(cluster_id=cid, go_term_id=anchor, **{f"go_toxodb_{k}": v for k, v in g.items()}))
    return pd.DataFrame(rows).set_index("cluster_id")


MIN_SET, MAX_SET, N_FAMILY = 5, 500, 696    # the annotator's curated family (sizes on the 4,619 genes)


def catalog(universe: set[str]):
    """(names, known, descendants) of the curated catalog of the annotator: set name, members among
    the analysis genes (propagated memberships), and descendants of each set inside the tested
    family (the 696 sets with 5 to 500 analysis genes, same namespace: is_a and part_of). These are
    the catalog fields of the v5 payload that the original script read."""
    sets = pd.read_parquet(FOUND / "catalog_curated_sets.parquet")
    mem = pd.read_parquet(FOUND / "catalog_curated_memberships.parquet")
    clo = pd.read_parquet(FOUND / "ontology_closure.parquet")
    assert sets["propagated"].all()
    cname = dict(zip(sets["set_id"], sets["set_name"]))
    ns = dict(zip(sets["set_id"], sets["namespace"]))
    mem = mem[mem["gene_id"].isin(universe)]
    known_of = {s: set(g) for s, g in mem.groupby("set_id")["gene_id"]}
    size = pd.Series({s: len(g) for s, g in known_of.items()})
    family = set(size[(size >= MIN_SET) & (size <= MAX_SET)].index)
    assert len(family) == N_FAMILY, len(family)
    clo = clo[clo["ancestor_id"].isin(family) & clo["descendant_id"].isin(family)]
    clo = clo[clo["ancestor_id"].map(ns) == clo["descendant_id"].map(ns)]
    desc = {s: set(d) for s, d in clo.groupby("ancestor_id")["descendant_id"]}
    return cname, known_of, desc


def fa_imputation_counts() -> tuple[pd.DataFrame, pd.DataFrame]:
    """(fa_imputation_counts, fa_imputation_test_all108): the 8 card rows and the 756 FA tests."""
    # ---------------------------------------------------------------- inputs
    mem = pd.read_csv(MEMBERS, usecols=["cluster_id", "gene_id", "gene_name", "product_description"])
    assert mem["cluster_id"].nunique() == 108
    hypo = set(mem.loc[mem["product_description"].fillna("").str.lower()
                       .str.startswith("hypothetical protein"), "gene_id"])

    st = pd.read_csv(STATES)
    st = st[st["model"] == MODEL]
    analysis = set(st["gene_id"])                # all 4,619 clustered genes
    assert len(analysis) == 4619
    assert set(mem["gene_id"]) <= analysis

    asg = pd.read_csv(ASG)
    asg = asg[asg["model"] == MODEL]
    assert asg["gene_id"].isin(analysis).all()
    assert (asg["auc"] > 0.5).all() and (asg["q_analytic_BH"] < ALPHA).all() and asg["label_rank"].max() == 3

    dual = pd.read_csv(DUAL)
    dual = dual[(dual["model"] == MODEL) & (dual["statistic"] == "raw_global")]
    assert (dual["auc"] > 0.5).all() and (dual["q"] < ALPHA).all()
    dual_mj = dual[dual["catalog"] == "mj_manual"]
    assert set(dual_mj["set_id"]) == {"BUD"} and (dual_mj["q"] == dual_mj["p"]).all()   # BUD alone: q = p
    gating_fields_dual = [c for c in ("rank", "auc", "p", "q", "weight", "membership", "p_spec")
                          if c in dual.columns]

    # curated-GO calls: the tightness assignments (all 4,619 genes), for display and test alike
    go_calls = asg.groupby("gene_id")["set_id"].apply(set).to_dict()
    go_calls_test = go_calls
    bud_called = set(dual_mj.loc[dual_mj["set_id"] == "BUD", "gene_id"])
    mj_any = set(dual_mj["gene_id"])

    cname, known_of, desc = catalog(analysis)
    gs = pd.read_csv(GENE_SETS, sep="\t")
    bud_set = set(gs.loc[gs["gene_set"] == "BUD", "gene_id"])
    mj = pd.read_parquet(FOUND / "catalog_mj_manual_memberships.parquet")
    assert set(mj.loc[mj["set_id"] == "BUD", "gene_id"]) == bud_set     # the annotator's BUD set = gene_sets.tsv

    # known cross-check: catalog members vs the dual membership flag
    card_terms = sorted({c[3] for c in CARDS if c[3].startswith("GO:")} | {"GO:0020010"})
    for t in card_terms:
        assert desc.get(t, set()) == CARD_DESC.get(t, set()), (t, desc.get(t))
        flag = dual[(dual["catalog"] == "curated_go") & (dual["set_id"] == t)]
        assert (flag["membership"].gt(0) == flag["gene_id"].isin(known_of[t])).all(), t
    flag = dual_mj[dual_mj["set_id"] == "BUD"]
    assert (flag["membership"].gt(0) == flag["gene_id"].isin(bud_set)).all()

    def term_ids(term: str, mode: str = "desc") -> set[str]:
        return {term} | (desc.get(term, set()) if mode == "desc" else set())

    def imputed_genes(term: str, genes, calls, mode="desc") -> set[str]:
        if term == "BUD":
            return {g for g in genes if g in bud_called}
        tset = term_ids(term, mode)
        return {g for g in genes if calls.get(g, set()) & tset}

    def known_genes(term: str) -> set[str]:
        return bud_set if term == "BUD" else known_of[term]

    # ---------------------------------------------------------------- FA test, all 108 x 7 terms
    test_terms = list(dict.fromkeys(c[3] for c in CARDS))
    assert len(test_terms) == 7
    comm = mem.groupby("cluster_id")["gene_id"].apply(set)
    N = len(analysis)
    rows_t = []
    for term in test_terms:
        K = len(imputed_genes(term, analysis, go_calls_test))
        for cid, genes in comm.items():
            ga = genes & analysis
            assert ga == genes
            k = len(imputed_genes(term, ga, go_calls_test))
            rows_t.append(dict(cluster_id=cid, term=term, k=k, n=len(ga), K=K, N=N,
                               fold=(k / len(ga)) / (K / N) if len(ga) and K else np.nan,
                               p=float(hypergeom.sf(k - 1, N, K, len(ga)))))
    tt = pd.DataFrame(rows_t)
    tt["q"] = bh(tt["p"].values)
    assert len(tt) == 108 * 7
    # conoid sensitivity: added to the family as an 8th term
    con = []
    Kc = len(imputed_genes("GO:0020010", analysis, go_calls_test))
    for cid, genes in comm.items():
        ga = genes & analysis
        k = len(imputed_genes("GO:0020010", ga, go_calls_test))
        con.append(dict(cluster_id=cid, term="GO:0020010", k=k, n=len(ga), K=Kc, N=N,
                        p=float(hypergeom.sf(k - 1, N, Kc, len(ga)))))
    con = pd.DataFrame(con)
    q8 = bh(np.r_[tt["p"].values, con["p"].values])
    con["q_family8"] = q8[len(tt):]

    # ---------------------------------------------------------------- hyperLOPIT + GO flags
    loc = read_csv(LOC_FULL)
    loc = loc[loc["level"] == "compartment"]
    hla = A.community_compartment_enrichment()
    chk = roundtrip(go_card_check().reset_index()).set_index("cluster_id")   # as card_terms_check.csv was read
    tsum = read_csv(TSUM)
    tsum = tsum[tsum["geometry"] == MODEL].copy()
    tsum["cluster_id"] = tsum["community_id"].str.replace(r"^ml", "rea", regex=True)
    tsum = tsum.set_index("cluster_id")

    out = []
    for badge, cid, card_term, term, hl_comp in CARDS:
        genes = comm[cid]
        n_all = len(genes)
        imp = imputed_genes(term, genes, go_calls)
        kn = known_genes(term) & genes
        if term == "BUD":
            any_call = {g for g in genes if g in go_calls or g in mj_any}
        else:
            any_call = {g for g in genes if g in go_calls}
        seg = dict(known_imputed=len(imp & kn), new_imputed=len(imp - kn),
                   known_not_imputed=len(kn - imp),
                   other_call=len((genes - imp - kn) & any_call),
                   no_call=len(genes - imp - kn - any_call))
        assert sum(seg.values()) == n_all
        new = imp - kn
        r = dict(badge=badge, cluster_id=cid, gene=GENE.get(cid, ""), card_term=card_term, term_id=term,
                 term_name=("daughter cell budding (curated BUD set)" if term == "BUD" else cname[term]),
                 match_rule=("dual REA raw_global mj_manual BUD call (gated)" if term == "BUD" else
                             "call == term or catalog descendant" + (
                                 f" ({', '.join(sorted(cname[d] for d in desc[term]))})" if desc.get(term) else "")),
                 members=n_all,
                 imputed=len(imp), imputed_frac=len(imp) / n_all,
                 known=len(kn), known_imputed=seg["known_imputed"], new_imputed=seg["new_imputed"],
                 new_hypothetical=len(new & hypo), new_named=len(new - hypo),
                 known_not_imputed=seg["known_not_imputed"], other_call=seg["other_call"],
                 no_call_segment=seg["no_call"], no_fa_call_total=len(genes - any_call),
                 members_hypothetical=len(genes & hypo))
        if term.startswith("GO:"):
            r["any_rank1"] = int(asg[asg["gene_id"].isin(genes) & asg["set_id"].isin(term_ids(term))
                                     & (asg["label_rank"] == 1)]["gene_id"].nunique())
        # apical complex vs conoid
        if term == "GO:0020007":
            ex = imputed_genes(term, genes, go_calls, mode="exact")
            co = imputed_genes("GO:0020010", genes, go_calls)
            by = {cname[d]: len(imputed_genes(d, genes, go_calls, mode="exact")) for d in sorted(desc[term])}
            kn_c = known_of["GO:0020010"] & genes
            r["apical_alt"] = (f"exact GO:0020007: {len(ex)} imputed; conoid GO:0020010: {len(co)} imputed "
                               f"({len(co & kn_c)} known, {len(co - kn_c)} new, {len(co - kn_c & hypo)} hypothetical; "
                               f"{len(kn_c)} conoid-annotated members); term-or-descendant {len(imp)} = union of "
                               + ", ".join(f"{k} {v}" for k, v in by.items()))
            crow = con[con["cluster_id"] == cid].iloc[0]
            r["apical_alt_conoid_test"] = (f"k={crow.k}/{crow.n}, K={crow.K}/{crow.N}, p={crow.p:.3g}, "
                                           f"q(8-term family)={crow.q_family8:.3g}")
        # 1. hyperLOPIT
        if hl_comp is None:
            er = loc[(loc["cluster_id"] == cid) & (loc["category"] == REA028_ER)].iloc[0]
            r.update(hl_compartment="n/a (no hyperLOPIT analog of the budding set)", hl_k=np.nan, hl_n=np.nan,
                     hl_fold=np.nan, hl_q=np.nan, hl_flag="na",
                     hl_note=f"current card's ER row for continuity: k={er.k}/{er.subset_size}, "
                             f"fold={er.fold:.2f}, q={er.q_level:.3g} (not significant)")
        else:
            lr = loc[(loc["cluster_id"] == cid) & (loc["category"] == hl_comp)]
            assert len(lr) == 1
            lr = lr.iloc[0]
            a = hla[(hla["cluster_id"] == cid) & (hla["compartment"] == hl_comp)]
            if len(a):
                assert np.isclose(float(a["q"].iloc[0]), float(lr.q_level))
            r.update(hl_compartment=hl_comp, hl_k=int(lr.k), hl_n=int(lr.subset_size), hl_fold=float(lr.fold),
                     hl_q=float(lr.q_level), hl_flag="pass" if lr.q_level < ALPHA else "fail", hl_note="")
        # 2. GO (toxodb)
        c = chk.loc[cid]
        go_term_expected = "TGCUS:0000001" if term == "BUD" else term
        assert c["go_term_id"] == go_term_expected
        r.update(go_term=go_term_expected, go_k=c["go_toxodb_k"], go_n=c["go_toxodb_n"],
                 go_fold=c["go_toxodb_fold"], go_direction=c["go_toxodb_direction"], go_q=c["go_toxodb_q"],
                 go_flag="pass" if bool(c["go_toxodb_sig"]) else "fail")
        # 3. FA
        f = tt[(tt["cluster_id"] == cid) & (tt["term"] == term)].iloc[0]
        r.update(fa_k=int(f.k), fa_n=int(f.n), fa_K=int(f.K), fa_N=int(f.N), fa_fold=float(f.fold),
                 fa_p=float(f.p), fa_q=float(f.q), fa_flag="pass" if f.q < ALPHA else "fail",
                 fa_tightness_null_p=float(tsum.loc[cid, "p_plus1"]))
        r["dual_gating_fields"] = ";".join(gating_fields_dual)
        out.append(r)
    return pd.DataFrame(out), tt
