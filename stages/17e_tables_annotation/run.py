"""Stage 17e: three supplementary tables on the functional annotation of the gene communities.

Writes outputs/17e_tables_annotation/<key>.xlsx and one TSV for each data sheet:

  annotator_calls         the retained calls of the Functional Annotator (FA) for each gene (REA geometry):
                          all calls of the dual-statistic run, and the gene-level top-three calls
  community_compositions  the functional composition of each community, and the enrichment of the FA calls
                          in the nine annotation columns of Fig 5B
  community_summaries     the functional tightness of each community with its matched null, the leading
                          terms, and the GO and cluster-quality summaries

Reads the outputs of the FA Suite (variant "final") in data/annotation/, the REA clustering, the GO tests
and the curated gene sets that stage 17d also reads. The hand decisions come from decisions/ and the Info
text from text/.

Run: uv run python stages/17e_tables_annotation/run.py [--key KEY ...]
"""
from __future__ import annotations

import argparse
import csv
import datetime
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

from tgrn_paper.supp_table import InfoStyle, Sheet, read_info, write_tsvs, write_xlsx

ROOT = Path(__file__).resolve().parents[2]
STAGE = Path(__file__).resolve().parent
TEXT = STAGE / "text"
DECISIONS = STAGE / "decisions"
OUT = ROOT / "outputs" / "17e_tables_annotation"
DATA = ROOT / "data"
FA = DATA / "annotation"
DUAL = FA / "community_composition_v2_11" / "dual_gene_calls.csv.gz"
CFT = FA / "community_functional_tightness"
ASSIGN = CFT / "gene_functional_assignments.csv.gz"
CLOSURE = FA / "foundation" / "ontology_closure.parquet"
PARAMS = [FA / "community_composition_v2_11" / "params.json", CFT / "params.json"]
RUN = DATA / "consensus" / "front_rea__cons50"           # the consensus network of the paper
ARM = "ml_rea_dtc_eunone_lkaverage_cons"                   # its REA clustering
GENE_SETS = DATA / "common" / "gene_sets.tsv"
KEYS = ["annotator_calls", "community_compositions", "community_summaries"]
NA_LABEL = "ml-NA"                                         # the label of a clustered gene in no community
SOURCES = {"dual_gene_calls": DUAL, "gene_functional_assignments": ASSIGN,
           "gene_functional_states": CFT / "gene_functional_states.csv.gz",
           "community_composition": CFT / "community_composition.csv",
           "community_tightness_summary": CFT / "community_tightness_summary.csv"}

# ---------------------------------------------------------------- layout of the published workbooks
CREATED = {
    "annotator_calls": datetime.datetime(2026, 10, 28, 22, 33, 51),
    "community_compositions": datetime.datetime(2026, 10, 28, 22, 33, 16),
    "community_summaries": datetime.datetime(2026, 10, 28, 23, 35, 39),
}
STYLE = {
    "annotator_calls": InfoStyle(header="wrap", wrap_all=True, rows_format="#,##0"),
    "community_compositions": InfoStyle(),
    "community_summaries": InfoStyle(),
}
WIDTHS = {
    ("annotator_calls", "Calls"): [14, 10, 21, 11, 11, 60, 33, 8, 9, 12, 12, 9, 8],
    ("annotator_calls", "Gene level"): [14, 10, 11, 60, 19, 9, 12, 8, 8, 9],
    ("community_compositions", "Composition"): [11, 8, 11, 60, 19, 9, 9, 12],
    ("community_compositions", "FA enrichment"): [11, 21, 11, 8, 8, 8, 8, 10, 13, 13, 13],
    ("community_summaries", "Data"): [11, 8, 10, 14, 16, 11, 20, 10, 19, 8, 8, 8, 15, 11, 11, 11, 12, 12, 10, 12, 11,
                                      60, 8, 11, 60, 8, 11, 60, 8, 8, 13, 14, 46, 18, 14, 25, 9, 10, 13, 16, 17, 13],
}
#: Sort orders of the published rows (the other fields sort as text or numbers).
STATISTIC_ORDER = {"raw_global": 0, "opportunity_balanced": 1}     # the primary statistic first
CATALOG_ORDER = {"curated_go": 0, "mj_manual": 1}                   # curated GO before the BUD set


# ---------------------------------------------------------------- decisions and helpers
def read_tsv(path: Path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader((ln for ln in f if not ln.startswith("#")), delimiter="\t"))


def source(name: str, key: str) -> pd.DataFrame:
    """A source table with the rows that pass the filters of decisions/filters.tsv for this key."""
    frame = pd.read_csv(SOURCES[name])
    rules = [r for r in read_tsv(DECISIONS / "filters.tsv") if r["key"] == key and r["source"] == name]
    if not rules:
        raise ValueError(f"filters.tsv has no filter for {key} {name}")
    for r in rules:
        if r["op"] != "==":
            raise ValueError(f"filters.tsv: unknown operator {r['op']!r}")
        frame = frame[frame[r["field"]].astype(str) == r["value"]]
    if frame.empty:
        raise ValueError(f"{key} {name}: no rows pass the filters")
    return frame.reset_index(drop=True)


def drop_constant(key: str, name: str, frame: pd.DataFrame) -> None:
    """The source columns that the table drops (decisions/dropped.tsv) must have one value only."""
    for r in read_tsv(DECISIONS / "dropped.tsv"):
        if r["key"] == key and r["source"] == name:
            values = set(frame[r["field"]].astype(str))
            if values != {r["value"]}:
                raise ValueError(f"{key} {name}: dropped column {r['field']} has the values {sorted(values)[:5]}, "
                                 f"not only {r['value']}")


def significance(key: str, frame: pd.DataFrame) -> pd.Series:
    (r,) = [r for r in read_tsv(DECISIONS / "significance.tsv") if r["key"] == key]
    if r["op"] != "<":
        raise ValueError(f"significance.tsv: unknown operator {r['op']!r}")
    return frame[r["field"]] < float(r["value"])


def value_maps(key: str) -> dict[str, dict[str, str]]:
    out: dict[str, dict[str, str]] = {}
    for r in read_tsv(DECISIONS / "value_maps.tsv"):
        if r["key"] == key:
            out.setdefault(r["field"], {})[r["stored"]] = r["published"]
    return out


def columns(key: str, sheet: str) -> list[dict]:
    rows = [r for r in read_tsv(DECISIONS / "columns.tsv") if r["key"] == key and r["sheet"] == sheet]
    if not rows:
        raise ValueError(f"columns.tsv has no columns for {key} {sheet}")
    return rows


def significant6(v: float) -> float:
    """Six significant digits of the value rounded first to 15 significant digits (as in stage 17d).

    The published values of these three tables are the same with one rounding step or two.
    """
    return float(f"{float(f'{v:.15g}'):.6g}")


def publish(key: str, sheet: str, records: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, str]]:
    """Keep, order, rename, map and round the fields as columns.tsv and value_maps.tsv say."""
    maps = value_maps(key)
    out, formats = {}, {}
    for c in columns(key, sheet):
        v = records[c["field"]]
        if c["field"] in maps:
            m = maps[c["field"]]
            stored = v.map(lambda x: x if pd.isna(x) else str(x))
            if not stored.dropna().isin(list(m)).all():
                bad = sorted(set(stored.dropna()) - set(m))[:5]
                raise ValueError(f"{key} {c['field']}: values {bad} are not in value_maps.tsv")
            v = stored.map(lambda x: m.get(x) if isinstance(x, str) else None)
        if c["round"] == "6g":
            v = v.astype(float).map(lambda x: x if pd.isna(x) else significant6(x))
        elif c["round"]:
            v = v.astype(float).round(int(c["round"]))
        out[c["column"]] = v.astype(object).where(v.notna(), None)
        if c["format"]:
            formats[c["column"]] = c["format"]
    return pd.DataFrame(out).reset_index(drop=True), formats


def sheet(key: str, name: str, records: pd.DataFrame) -> Sheet:
    t, formats = publish(key, name, records)
    return Sheet(name, t, WIDTHS[(key, name)], formats)


def rea_id(label: str) -> str:
    """ml042 -> rea042: the community name of the figures and tables."""
    if not (label.startswith("ml") and label[2:].isdigit()):
        raise ValueError(f"not a community label: {label}")
    return "rea" + label[2:]


def check_variant() -> dict:
    """The FA Suite outputs must be the variant "final" (decisions/fa_variant.tsv). Returns the run
    parameters of both runs."""
    params = {}
    for path in PARAMS:
        p = json.loads(path.read_text())
        for r in read_tsv(DECISIONS / "fa_variant.tsv"):
            got = p.get(r["param"])
            got = ",".join(got) if isinstance(got, list) else got
            if got != r["value"]:
                raise ValueError(f"{path.relative_to(ROOT)}: {r['param']} is {got!r}, not {r['value']!r} "
                                 "(decisions/fa_variant.tsv)")
        params |= p
    return params


def communities() -> pd.Series:
    """The genes of each REA community (ml###) of the consensus network of the paper."""
    lab = pd.read_csv(RUN / "clusters" / ARM / "labels.csv.gz")
    lab = lab[lab["cluster_ids"] != NA_LABEL]
    return lab.groupby("cluster_ids")["target_ids"].apply(frozenset)


# ---------------------------------------------------------------- annotator_calls
def annotator_calls(params: dict) -> tuple[list[Sheet], dict]:
    d = source("dual_gene_calls", "annotator_calls")
    if not ((d["auc"] > 0.5) & (d["q"] < params["alpha"]) & d["rank"].between(1, params["max_labels"])).all():
        raise ValueError("dual_gene_calls: a call is not retained (AUC > 0.5, q < alpha, rank up to max_labels)")
    d = d.assign(so=d["statistic"].map(STATISTIC_ORDER), co=d["catalog"].map(CATALOG_ORDER))
    if d[["so", "co"]].isna().any().any():
        raise ValueError("dual_gene_calls: an unknown statistic or catalog")
    d = d.sort_values(["gene_id", "so", "co", "rank"], kind="stable")

    g = source("gene_functional_assignments", "annotator_calls").sort_values(["gene_id", "label_rank"], kind="stable")
    if not ((g["auc"] > 0.5) & (g["q_analytic_BH"] < params["alpha"])).all():
        raise ValueError("gene_functional_assignments: a call is not retained (AUC > 0.5, q < alpha)")
    if not np.allclose(g["allocation_weight"], 1 / g["n_labels"], rtol=1e-12, atol=0):
        raise ValueError("gene_functional_assignments: the weight is not 1 / labels")
    # The Gene level sheet and the raw_global curated GO calls: shared (gene, term) pairs and their AUC.
    rg = d[(d["statistic"] == "raw_global") & (d["catalog"] == "curated_go")]
    both = g.merge(rg, on=["gene_id", "set_id"], suffixes=("", "_dual"))
    facts = dict(shared=len(both), auc_same=bool((both["auc"] == both["auc_dual"]).all()), raw_go=len(rg))
    return [sheet("annotator_calls", "Calls", d), sheet("annotator_calls", "Gene level", g)], facts


# ---------------------------------------------------------------- community_compositions
def bh(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted P values (the bh of fa_enrichment_test.py)."""
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1.0)
    return out


def fa_enrichment(comm: pd.Series) -> pd.DataFrame:
    """One-sided hypergeometric enrichment of the FA calls in each community, for the nine annotation
    columns of decisions/fa_columns.tsv. BH over all tests."""
    key = "community_compositions"
    universe = set(source("gene_functional_states", key)["gene_id"])
    if not all(genes <= universe for genes in comm):
        raise ValueError("a community member is not an analysis gene")
    asg = source("gene_functional_assignments", key)
    calls = asg.groupby("gene_id")["set_id"].apply(set).to_dict()
    bud = source("dual_gene_calls", key)
    if set(bud["set_id"]) != {"BUD"} or not (bud["q"] == bud["p"]).all():
        raise ValueError("dual_gene_calls: the BUD calls are not one set with q = P (BUD tested alone)")
    bud_genes = set(bud["gene_id"])
    closure = pd.read_parquet(CLOSURE, columns=["descendant_id", "ancestor_id"])
    descendants = closure.groupby("ancestor_id")["descendant_id"].apply(set).to_dict()

    rows, n_univ = [], len(universe)
    for col in read_tsv(DECISIONS / "fa_columns.tsv"):
        if col["calls"] == "bud":
            imputed = bud_genes & universe
        elif col["calls"] == "gene_level":
            terms = {col["term_id"]} | descendants.get(col["term_id"], set())
            imputed = {g for g in universe if calls.get(g, set()) & terms}
        else:
            raise ValueError(f"fa_columns.tsv: unknown calls {col['calls']!r}")
        big_k = len(imputed)
        for cid, genes in comm.sort_index().items():
            n, k = len(genes), len(genes & imputed)
            rows.append(dict(community=rea_id(cid), label=col["label"], term_id=col["term_id"], k=k, n=n, K=big_k,
                             N=n_univ, fold=k / (n * big_k / n_univ), p=float(hypergeom.sf(k - 1, n_univ, big_k, n))))
    t = pd.DataFrame(rows)
    t["q"] = bh(t["p"].to_numpy())
    t["significant"] = significance(key, t)
    return t


def community_compositions(params: dict) -> tuple[list[Sheet], dict]:
    key = "community_compositions"
    comm = communities()
    c = source("community_composition", key)
    drop_constant(key, "community_composition", c)
    c["community"] = c["community_id"].map(rea_id)
    c = c.sort_values(["community", "composition_rank"], kind="stable")

    # The masses are the gene-level calls of the members, each gene split equally across its calls.
    asg = source("gene_functional_assignments", key)
    member = {g: cid for cid, genes in comm.items() for g in genes}
    asg = asg[asg["gene_id"].isin(member)].assign(community_id=lambda x: x["gene_id"].map(member))
    mass = asg.groupby(["community_id", "set_id"])["allocation_weight"].sum()
    resolved = asg.groupby("community_id")["gene_id"].nunique()
    got = c.set_index(["community_id", "set_id"])
    if set(got.index) != set(mass.index) or not np.allclose(
            got["fractional_gene_equivalents"], mass.loc[got.index], rtol=1e-12, atol=1e-9):
        raise ValueError("community_composition.csv does not agree with the gene-level calls of the members")
    size = c["community_id"].map(comm.map(len))
    pct = 100 * c["fractional_gene_equivalents"]
    if not (np.allclose(c["percent_all_members"], pct / size, rtol=1e-12)
            and np.allclose(c["percent_resolved"], pct / c["community_id"].map(resolved), rtol=1e-12)):
        raise ValueError("community_composition.csv: the percentages do not agree with the mass")

    t = fa_enrichment(comm)
    facts = dict(communities=c["community"].nunique(), sizes=dict(zip(map(rea_id, comm.index), comm.map(len))))
    return [sheet(key, "Composition", c), sheet(key, "FA enrichment", t)], facts


# ---------------------------------------------------------------- community_summaries
def go_summary() -> pd.DataFrame:
    """The curated GO summary of each REA community with curated GO tests: the number of significant
    enriched terms (q global < 0.05), of leaf terms, and the leaf term with the smallest P (then GO ID)."""
    e = pd.read_csv(RUN / "go" / ARM / "enrichment.csv.gz",
                    usecols=["annotation", "CID", "GO", "NAME", "e", "PVAL", "q_global", "fold", "leaf"])
    e = e[e["annotation"] == "toxodb"]
    tested = sorted(e["CID"].unique())
    e = e[(e["e"] == "e") & (e["q_global"] < 0.05)]
    leaf = e[e["leaf"]].sort_values(["CID", "PVAL", "GO"], kind="stable").groupby("CID").head(1).set_index("CID")
    counts = pd.DataFrame({"n_sig": e.groupby("CID").size(), "n_leaf": e[e["leaf"]].groupby("CID").size()})
    return counts.reindex(tested).fillna(0).join(leaf[["GO", "NAME", "q_global", "fold"]])


def community_summaries(params: dict) -> tuple[list[Sheet], dict]:
    key = "community_summaries"
    s = source("community_tightness_summary", key)
    drop_constant(key, "community_tightness_summary", s)
    s["community"] = s["community_id"].map(rea_id)
    s = s.sort_values("community", kind="stable").reset_index(drop=True)
    s["significant"] = significance(key, s)
    idx = s.set_index("community_id")
    bad = []

    # Members, support and resolved genes from the REA labels and the functional states.
    lab = pd.read_csv(RUN / "clusters" / ARM / "labels.csv.gz")
    lab = lab[lab["cluster_ids"] != NA_LABEL]
    sup = lab.groupby("cluster_ids")["support"]
    st = source("gene_functional_states", key).set_index("gene_id")
    st = lab.join(st, on="target_ids").groupby("cluster_ids")
    want = pd.DataFrame({"n_members_delivered": sup.size(), "mean_membership_support": sup.mean(),
                         "median_membership_support": sup.median(), "n_scoreable": st["scoreable"].sum(),
                         "n_resolved": st["resolved"].sum(), "n_single": st["n_labels"].apply(lambda x: (x == 1).sum()),
                         "n_mixed": st["n_labels"].apply(lambda x: (x >= 2).sum()),
                         "n_unresolved": st["n_labels"].apply(lambda x: (x == 0).sum())})
    if set(idx.index) != set(want.index):
        raise ValueError("community_tightness_summary.csv: the communities are not those of the REA labels")
    for c in want.columns:
        if not np.allclose(idx.loc[want.index, c].astype(float), want[c].astype(float), rtol=1e-12, atol=1e-12):
            bad.append(f"{c} does not agree with the labels and the functional states")

    # The null columns are those of the null summary.
    null = pd.read_csv(CFT / "community_tightness_null_summary.csv")
    null = null[null["geometry"] == "REA"].set_index("community_id").loc[idx.index]
    for a, b in [("observed_raw_tightness", "raw_tightness"), ("null_mean", "null_mean"), ("null_sd", "null_sd"),
                 ("null_percentile", "null_percentile"), ("p_plus1", "p_plus1"), ("null_z", "null_z"),
                 ("null_draws", "null_draws")]:
        if not (null[a] == idx[b]).all():
            bad.append(f"{b} differs from the null summary")
    if set(null["seed"]) != {params["seeds"]["REA"]}:
        bad.append("the null summary does not have the REA seed of params.json")

    # The GO columns are those of the curated GO tests, and the cluster-quality columns those of clusters.csv.
    go = go_summary()
    has_go = idx["delivered_go_n_sig"].notna()
    if set(idx.index[has_go]) != set(go.index):
        bad.append("the GO columns are not empty exactly for the communities without curated GO tests")
    go = go.reindex(idx.index)
    for a, b in [("n_sig", "delivered_go_n_sig"), ("n_leaf", "delivered_go_n_sig_leaf"),
                 ("q_global", "delivered_go_best_q_global"), ("fold", "delivered_go_best_fold")]:
        x, y = go.loc[has_go, a], idx.loc[has_go, b]
        if not np.allclose(x.astype(float), y.astype(float), rtol=1e-12, atol=0, equal_nan=True):
            bad.append(f"{b} differs from the curated GO tests")
    for a, b in [("GO", "delivered_go_best_id"), ("NAME", "delivered_go_best_name")]:
        if not go.loc[has_go, a].fillna("").equals(idx.loc[has_go, b].fillna("")):
            bad.append(f"{b} differs from the curated GO tests")
    cl = pd.read_csv(RUN / "clusters" / ARM / "clusters.csv").set_index("cluster_id").loc[idx.index]
    for a, b in [("within_dist", "delivered_within_dist"), ("sep_norm", "delivered_sep_norm"),
                 ("silhouette", "delivered_silhouette")]:
        if not np.allclose(cl[a], idx[b], rtol=1e-12, atol=1e-15):
            bad.append(f"{b} differs from clusters.csv of the clustering run")

    # The ranks: 1 is the tightest (highest percentile), ties share the minimum rank.
    for a, b in [("raw_tightness", "rank_raw_tightness"), ("null_percentile", "rank_null_percentile")]:
        if not (s[a].rank(method="min", ascending=False).astype(int) == s[b]).all():
            bad.append(f"{b} is not the rank of {a}")
    if bad:
        raise ValueError(f"community_tightness_summary.csv: {bad}")
    return [sheet(key, "Data", s)], {}


# ---------------------------------------------------------------- checks of the Info text
def check_claims(key: str, sheets: list[Sheet], facts: dict, params: dict) -> None:
    """The Info text states some facts about the data. Stop if the data no longer agree."""
    d = {s.name: s.frame for s in sheets}
    bad = []
    if params["max_labels"] != 3 or params["alpha"] != 0.05:
        bad.append("the calls are not the top three at q < 0.05")
    if key == "annotator_calls":
        c, g = d["Calls"], d["Gene level"]
        if params["curated_go_family_n"] != 696:
            bad.append("the curated GO family is not 696 terms")
        bud = pd.read_csv(GENE_SETS, sep="\t")
        if (bud["gene_set"] == "BUD").sum() != 45:
            bad.append("the BUD set is not 45 genes")
        b = c[c["Catalog"] == "curated_bud"]
        if len(b) != 3376 or set(b["Term ID"]) != {"BUD"} or (b["Rank"] != 1).any() or (b["Weight"] != 1).any() \
                or (b["q"] != b["P"]).any():
            bad.append("the BUD rows are not 3,376 with rank 1, weight 1 and q equal to P")
        if set(c["Member"]) - {0, 1, 2} or c["Rank"].max() > 3:
            bad.append("Member is not 0, 1 or 2, or Rank is above 3")
        if g["Gene ID"].nunique() != 4605 or g["Labels"].max() > 3:
            bad.append("the Gene level sheet does not have 4,605 genes with up to three labels")
        if (facts["shared"], facts["raw_go"], facts["auc_same"]) != (13391, 13681, True):
            bad.append("Calls (raw_global, curated GO) and Gene level do not share 13,391 of 13,681 pairs "
                       "with identical AUC")
    if key == "community_compositions":
        f = d["FA enrichment"]
        if len(f) != 108 * 9 or (f["Significant"] == "yes").sum() != 105:
            bad.append("the FA enrichment is not 972 tests with 105 significant")
        if (f["N"] != 4619).any() or not (f["n"] == f["Community"].map(facts["sizes"])).all():
            bad.append("N is not 4,619 or n is not the community size")
        if facts["communities"] != 108:
            bad.append("the Composition sheet does not cover the 108 communities")
    if key == "community_summaries":
        t = d["Data"]
        if (t["Significant"] == "yes").sum() != 96 or len(t) != 108:
            bad.append("the significant communities are not 96 of 108")
        if not ((t["Analyzed"] == t["Size"]).all() and (t["Scoreable"] == t["Analyzed"]).all()):
            bad.append("Analyzed is not Size, or Scoreable is not Analyzed")
        if (t["Null draws"] != params["null_draws"]).any() or params["null_draws"] != 1000:
            bad.append("the null draws are not 1,000")
        if t["P"].min() != significant6(1 / 1001):
            bad.append("the smallest P is not 1 / 1,001")
        if not (t["Single"] + t["Mixed"] == t["Resolved"]).all():
            bad.append("Single and Mixed do not sum to Resolved")
        empty = t["Best GO ID"].isna()
        if not (t.loc[empty, "GO sig"].fillna(0) == 0).all() or (t.loc[~empty, "GO sig"] == 0).any():
            bad.append("Best GO ID is not empty exactly when the community has no significant term")
    if bad:
        raise ValueError(f"{key}: the Info text does not agree with the data: {bad}")


# ---------------------------------------------------------------- main
BUILDERS = {"annotator_calls": annotator_calls, "community_compositions": community_compositions,
            "community_summaries": community_summaries}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--key", action="append", choices=KEYS, help="make only this table (repeatable)")
    keys = ap.parse_args().key or KEYS
    params = check_variant()
    OUT.mkdir(parents=True, exist_ok=True)
    for key in keys:
        sheets, facts = BUILDERS[key](params)
        check_claims(key, sheets, facts, params)
        info = read_info(TEXT / f"{key}.info.json")
        write_xlsx(OUT / f"{key}.xlsx", info, sheets, CREATED[key], STYLE[key])
        tsvs = write_tsvs(OUT, key, info, sheets)
        size = ", ".join(f"{s.name} {len(s.frame)} x {len(s.frame.columns)}" for s in sheets)
        print(f"{key}: {size}; wrote {key}.xlsx, {', '.join(tsvs)}", flush=True)


if __name__ == "__main__":
    main()
