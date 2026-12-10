"""Stage 17d: six supplementary tables on the consensus networks and the gene communities.

Writes outputs/17d_tables_communities/<key>.xlsx and one TSV for each data sheet:

  consensus_sensitivity  the consensus networks of five fronts at 33%, 50% and 67% support, and the REA
                         support curve
  gene_communities       the 108 REA communities, and the community and status of the 4,619 clustered genes
  community_go           GO terms enriched or depleted in the communities (q global < 0.05)
  community_hyperlopit   hyperLOPIT classes and compartments enriched in the communities (q < 0.05)
  community_regulators   regulator tests with q < 0.05, and the activators and repressors of each community
  budding_gene_set       the curated budding gene set (BUD, 45 genes) and its communities

Reads data/fronts/, data/consensus/, data/communities/, data/common/ and the support curve of stage 18a
(outputs/18a_seminar_grn_caches/grn_s6_support_curve.csv). Run stages 11 and 18a first. The hand
decisions come from decisions/ and the Info text from text/.

Run: uv run python stages/17d_tables_communities/run.py [--key KEY ...]
"""
from __future__ import annotations

import argparse
import csv
import datetime
import math
from pathlib import Path

import numpy as np
import pandas as pd

from tgrn_paper.supp_table import InfoStyle, Sheet, read_info, write_tsvs, write_xlsx

ROOT = Path(__file__).resolve().parents[2]
STAGE = Path(__file__).resolve().parent
TEXT = STAGE / "text"
DECISIONS = STAGE / "decisions"
OUT = ROOT / "outputs" / "17d_tables_communities"
DATA = ROOT / "data"
CONS = DATA / "consensus"
COMM = DATA / "communities"
GENES = DATA / "common" / "genes.tsv.gz"
GENE_SETS = DATA / "common" / "gene_sets.tsv"
CURVE = ROOT / "outputs" / "18a_seminar_grn_caches" / "grn_s6_support_curve.csv"
KEYS = ["consensus_sensitivity", "gene_communities", "community_go", "community_hyperlopit", "community_regulators",
        "budding_gene_set"]

ARMS = ["r", "re", "rea"]                    # the R, RE and REA consensus clusterings of each network
ARM = "ml_{}_dtc_eunone_lkaverage_cons"
PAPER = CONS / "front_rea__cons50"          # the consensus network of the paper
CLUSTERS = PAPER / "clusters" / ARM.format("rea")
NA_LABEL = "ml-NA"                           # the label of a clustered gene in no community

# ---------------------------------------------------------------- layout of the published workbooks
CREATED = {
    "consensus_sensitivity": datetime.datetime(2026, 10, 28, 22, 33, 9),
    "gene_communities": datetime.datetime(2026, 10, 28, 22, 33, 10),
    "community_go": datetime.datetime(2026, 10, 28, 22, 57, 1),
    "community_hyperlopit": datetime.datetime(2026, 10, 28, 18, 43, 22),
    "community_regulators": datetime.datetime(2026, 10, 28, 22, 33, 35),
    "budding_gene_set": datetime.datetime(2026, 10, 28, 22, 54, 55),
}
STYLE = {key: InfoStyle() for key in KEYS} | {
    "community_hyperlopit": InfoStyle(plain_name_columns=True),
    "budding_gene_set": InfoStyle(header="bold", wrap_all=True),
}
WIDTHS = {
    ("consensus_sensitivity", "Fronts"): [14.71, 11.71, 13.71, 15.71, 10.71, 10.71, 11.71, 17.71, 18.71, 19.71, 19.71,
                                          19.71],
    ("consensus_sensitivity", "REA support curve"): [15.71, 13.71, 10.71, 10.71, 11.71],
    ("gene_communities", "Per community"): [11, 8, 8, 9, 8, 9, 8, 8, 10, 8, 8, 8, 8, 8, 8, 10, 8, 8, 8, 8, 8],
    ("gene_communities", "Per gene"): [14, 11, 60, 11, 8, 9, 9],
    ("community_go", "Data"): [11, 12, 8, 14, 60, 11, 8, 8, 8, 8, 8, 8, 10, 9, 12, 12, 12, 12, 12, 8, 13],
    ("community_hyperlopit", "Data"): [11, 12, 26, 8, 8, 8, 8, 10, 10, 11, 13, 12],
    ("community_regulators", "Tests"): [11, 10, 10, 11, 8, 8, 8, 8, 10, 10, 12, 12, 16, 14, 12, 12, 17, 12, 12, 14],
    ("community_regulators", "Summary"): [11, 8, 60, 8, 60, 15, 15],
    ("budding_gene_set", "Data"): [15, 11, 56, 18, 12],
}


# ---------------------------------------------------------------- decisions and helpers
def read_tsv(path: Path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader((ln for ln in f if not ln.startswith("#")), delimiter="\t"))


def filters(key: str) -> list[dict]:
    return [r for r in read_tsv(DECISIONS / "filters.tsv") if r["key"] == key]


def keep(frame: pd.DataFrame, key: str) -> pd.DataFrame:
    """The rows that pass the filters of decisions/filters.tsv."""
    for r in filters(key):
        if r["op"] == "<":
            frame = frame[frame[r["field"]] < float(r["value"])]
        elif r["op"] == "==":
            frame = frame[frame[r["field"]].astype(str) == r["value"]]
        else:
            raise ValueError(f"filters.tsv: unknown operator {r['op']!r}")
    return frame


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
    """Six significant digits of the value rounded first to 15 significant digits.

    The published values are rounded in these two steps. The first step decides one tie:
    2.9456249999999997 gives 2.94563, not 2.94562 (one Fold value of community_regulators). The
    other published values are the same with one step or two.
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


def read_wide(path: Path) -> pd.DataFrame:
    return pd.read_csv(path).set_index(["time", "source_ids"])


def read_labels(run: Path) -> pd.DataFrame:
    """Community label and support of each clustered gene of the REA clustering of a consensus run."""
    return pd.read_csv(run / "clusters" / ARM.format("rea") / "labels.csv.gz").set_index("target_ids")


def gene_annotation() -> pd.DataFrame:
    """Name and description of each gene. An empty name or description is None."""
    g = pd.read_csv(GENES, sep="\t", dtype=str, keep_default_na=False, usecols=["gene_id", "name", "description"])
    return g.set_index("gene_id").replace("", None)


# ---------------------------------------------------------------- consensus_sensitivity
def front_members(path: Path) -> list[str]:
    members = [ln.strip() for ln in path.read_text().splitlines() if ln.strip()]
    if len(set(members)) != len(members):
        raise ValueError(f"{path}: a network occurs twice")
    return members


def consensus_sensitivity() -> tuple[list[Sheet], dict]:
    fronts = read_tsv(DECISIONS / "fronts.tsv")
    members = {f["front"]: front_members(DATA / f["members_file"]) for f in fronts}
    sets = [set(members[a]) for a in ARMS]
    if set(members["inter"]) != set.intersection(*sets) or set(members["union"]) != set.union(*sets):
        raise ValueError("the intersection and union fronts do not agree with the R, RE and REA fronts")
    thresholds = [int(r["support_pct"]) for r in read_tsv(DECISIONS / "thresholds.tsv")]
    rows = []
    for f in fronts:
        name, n = f["front"], len(members[f["front"]])
        # The support of an edge is the number of front members that carry it. It does not depend on
        # the threshold, so one support table of each front serves all three thresholds.
        sup = read_wide(CONS / f"front_{name}__cons50" / "consensus" / "support.csv.gz")
        counts, factor = sup.to_numpy(), sup.index.get_level_values("source_ids")
        if counts.max() > n:
            raise ValueError(f"front_{name}: a support above the {n} members")
        for pct in thresholds:
            k = math.ceil(pct * n / 100 - 1e-9)          # the rule of the consensus: support / n >= pct / 100
            acc = counts >= k
            run = CONS / f"front_{name}__cons{pct}"
            n_comm = {a: len(pd.read_csv(run / "clusters" / ARM.format(a) / "clusters.csv")) for a in ARMS}
            lab = read_labels(run)
            committed = lab["cluster_ids"] != NA_LABEL
            if lab.loc[committed, "cluster_ids"].nunique() != n_comm["rea"]:
                raise ValueError(f"{run.name}: the REA labels and clusters.csv give other community numbers")
            rows.append(dict(front=name, front_label=f["label"], members=n, support_pct=pct, min_support=k,
                             edges=int(acc.sum()), genes=int(acc.any(axis=0).sum()),
                             factors=factor[acc.any(axis=1)].nunique(), communities_r=n_comm["r"],
                             communities_re=n_comm["re"], communities_rea=n_comm["rea"], clustered=len(lab),
                             committed=int(committed.sum())))
    fr = pd.DataFrame(rows)

    curve = pd.read_csv(CURVE)
    n_rea = len(members["rea"])
    if list(curve["k"]) != list(range(1, n_rea + 1)):
        raise ValueError(f"{CURVE.name}: expected one row per minimum support from 1 to {n_rea}")
    # The curve of stage 18a counts the edges of the 61 member networks. The REA rows of the Fronts
    # sheet count them in the support table. Both must agree.
    rea = fr[fr.front == "rea"].set_index("min_support")[["edges", "genes", "factors"]]
    if not curve.set_index("k").loc[rea.index, ["edges", "genes", "factors"]].equals(rea):
        raise ValueError(f"{CURVE.name} does not agree with the REA support table")
    curve["support_pct"] = 100 * curve["k"] / n_rea
    return [sheet("consensus_sensitivity", "Fronts", fr), sheet("consensus_sensitivity", "REA support curve", curve)], {}


# ---------------------------------------------------------------- gene_communities
def gene_communities() -> tuple[list[Sheet], dict]:
    ca = pd.read_csv(COMM / "clusters_annotated.csv")
    ca = ca[~ca["is_unassigned"]].copy()              # the row rea-NA pools the unassigned genes
    ca["community"] = ca["cluster_id"]
    ca["ml_id"] = "ml" + ca["cluster_id"].str.removeprefix("rea")
    # The values of clusters_annotated.csv must be those of the clustering run.
    cl = pd.read_csv(CLUSTERS / "clusters.csv").set_index("cluster_id").loc[ca["ml_id"]]
    for c in ["size", "mean_coassoc", "within_dist", "between_dist", "silhouette"]:
        if not np.allclose(ca[c].to_numpy(float), cl[c].to_numpy(float), rtol=0, atol=1e-12):
            raise ValueError(f"clusters_annotated.csv: {c} differs from the clustering run")
    ca = ca.sort_values("community", kind="stable")   # rea001 to rea108, in decreasing order of size
    if not ca["size"].is_monotonic_decreasing:
        raise ValueError("clusters_annotated.csv: the communities are not numbered in decreasing order of size")

    lab = read_labels(PAPER)
    gs = pd.read_csv(COMM / "gene_support.csv").set_index("gene_id")
    if set(gs.index) != set(lab.index) or not (gs.loc[lab.index, "cluster_id"] == lab["cluster_ids"]).all():
        raise ValueError("gene_support.csv does not have the genes and labels of the clustering run")
    committed = lab["cluster_ids"] != NA_LABEL
    if not ((gs.loc[lab.index, "outcome"] == "committed") == committed).all() or not np.allclose(
            gs.loc[lab.index[committed], "support"], lab.loc[committed, "support"], rtol=0, atol=1e-6):
        raise ValueError("gene_support.csv does not agree with the support of the committed genes")
    ann = gene_annotation()
    g = lab.rename_axis("gene_id").reset_index().join(ann, on="gene_id").join(gs["outcome"], on="gene_id")
    na = value_maps("gene_communities")["unassigned_label"][NA_LABEL]
    g["community"] = g["cluster_ids"].map(lambda x: na if x == NA_LABEL else rea_id(x))
    g.loc[g["cluster_ids"] == NA_LABEL, "support"] = np.nan     # Support is empty for an unassigned gene
    # The assigned genes by community, then the unassigned genes, each by gene ID.
    g["unassigned"] = g["cluster_ids"] == NA_LABEL
    g = g.sort_values(["unassigned", "community", "gene_id"], kind="stable")
    return [sheet("gene_communities", "Per community", ca), sheet("gene_communities", "Per gene", g)], {}


# ---------------------------------------------------------------- community_go
def community_go() -> tuple[list[Sheet], dict]:
    e = pd.read_csv(PAPER / "go" / ARM.format("rea") / "enrichment.csv.gz")
    t = keep(e, "community_go").copy()
    t["community"] = t["CID"].map(rea_id)
    t["annotation_label"] = t["annotation"].map(value_maps("community_go")["annotation"])
    # Curated before Full, then by community, P and term.
    t = t.sort_values(["annotation_label", "community", "PVAL", "GO", "e"], kind="stable")
    return [sheet("community_go", "Data", t)], {"tests": e["annotation"].value_counts().to_dict()}


# ---------------------------------------------------------------- community_hyperlopit
def community_hyperlopit() -> tuple[list[Sheet], dict]:
    e = pd.read_csv(COMM / "communities_localization.csv")
    if not (e["significant"] == (e["q_level"] < 0.05)).all():
        raise ValueError("communities_localization.csv: the significant flag is not q < 0.05")
    t = keep(e, "community_hyperlopit").copy()
    # Compartments before classes, then by community and P.
    t["level_order"] = t["level"].map({"compartment": 0, "class": 1})
    t = t.sort_values(["level_order", "cluster_id", "pvalue", "category"], kind="stable")
    return [sheet("community_hyperlopit", "Data", t)], {"tests": e["level"].value_counts().to_dict()}


# ---------------------------------------------------------------- community_regulators
def windows_text(timed) -> str | None:
    """'HDAC3@1.50-5.50h;AP2IX-5@2.50,3.00-3.50h' -> 'HDAC3 (1.50-5.50 h); AP2IX-5 (2.50,3.00-3.50 h)'."""
    if pd.isna(timed):
        return None
    parts = []
    for item in timed.split(";"):
        factor, _, windows = item.partition("@")
        if not windows.endswith("h"):
            raise ValueError(f"cluster_regulators.csv: not a factor with windows: {item}")
        parts.append(f"{factor} ({windows[:-1]} h)")
    return "; ".join(parts)


def community_regulators() -> tuple[list[Sheet], dict]:
    e = pd.read_csv(COMM / "regulation_long.csv.gz")
    if not (e["significant"] == (e["fdr"] < 0.05)).all():
        raise ValueError("regulation_long.csv.gz: the significant flag is not q < 0.05")
    t = keep(e, "community_regulators").sort_values(["cluster_id", "factor", "mode", "time_h"], kind="stable")
    for c in ["log2_fold", "log_odds", "fold"]:
        if np.isinf(t[c]).any():
            raise ValueError(f"regulation_long.csv.gz: an infinite {c} in a test with q < 0.05")

    s = pd.read_csv(COMM / "cluster_regulators.csv").sort_values("cluster_id", kind="stable")
    for side in ("activators", "repressors"):
        n = s[side].map(lambda v: 0 if pd.isna(v) else len(v.split(";")))
        if not (n == s[f"n_{side}"]).all():
            raise ValueError(f"cluster_regulators.csv: n_{side} does not count the {side}")
        s[f"{side}_text"] = s[f"{side}_timed"].map(windows_text)
    sig = t.groupby(["cluster_id", "mode"]).size().unstack(fill_value=0).reindex(s["cluster_id"], fill_value=0)
    s["sig_act"], s["sig_rep"] = sig["activation"].to_numpy(), sig["repression"].to_numpy()
    # A factor is an activator (repressor) of a community when it has a significant activation
    # (repression) test there. The Summary sheet must agree with the Tests sheet.
    pairs = t.groupby(["cluster_id", "mode"])["factor"].nunique().unstack(fill_value=0).reindex(s["cluster_id"],
                                                                                                 fill_value=0)
    if not ((pairs["activation"].to_numpy() == s["n_activators"]).all()
            and (pairs["repression"].to_numpy() == s["n_repressors"]).all()):
        raise ValueError("cluster_regulators.csv does not agree with the tests with q < 0.05")
    return [sheet("community_regulators", "Tests", t), sheet("community_regulators", "Summary", s)], {"tests": len(e)}


# ---------------------------------------------------------------- budding_gene_set
def budding_gene_set() -> tuple[list[Sheet], dict]:
    gs = pd.read_csv(GENE_SETS, sep="\t", dtype=str)
    b = keep(gs, "budding_gene_set")
    if b["gene_id"].duplicated().any():
        raise ValueError(f"{GENE_SETS.name}: a gene occurs twice in the set")
    lab = read_labels(PAPER)
    ann = gene_annotation()
    t = b[["gene_id"]].join(ann, on="gene_id").sort_values("gene_id", kind="stable")
    t["clustered"] = t["gene_id"].isin(lab.index)
    na = value_maps("budding_gene_set")["unassigned_label"][NA_LABEL]
    t["community"] = t["gene_id"].map(
        lambda g: None if g not in lab.index else (na if lab.at[g, "cluster_ids"] == NA_LABEL
                                                   else rea_id(lab.at[g, "cluster_ids"])))
    return [sheet("budding_gene_set", "Data", t)], {}


# ---------------------------------------------------------------- checks of the Info text
def check_claims(key: str, sheets: list[Sheet], facts: dict) -> None:
    """The Info text states some facts about the data. Stop if the data no longer agree. facts holds
    the numbers of tests that the builders read."""
    d = {s.name: s.frame for s in sheets}
    bad = []
    if key == "consensus_sensitivity":
        f = d["Fronts"].set_index(["Front", "Support %"])
        if [f.loc[("REA", p), ["Members", "Min support"]].tolist() for p in (33, 50, 67)] != [[61, 21], [61, 31], [61, 41]]:
            bad.append("the REA front is not 61 members with minimum support 21, 31 and 41")
    if key == "gene_communities":
        c, g = d["Per community"], d["Per gene"]
        if (len(c), c["Genes"].sum(), c["Genes"].min(), c["Genes"].max(), c["Genes"].median()) != (108, 3838, 10, 181, 19):
            bad.append("the communities are not 108 with 10 to 181 genes, median 19, 3,838 in total")
        if g["Status"].value_counts().to_dict() != {"assigned": 3838, "unassigned, size floor": 624,
                                                   "unassigned, support floor": 157}:
            bad.append("the status counts are not 3,838 assigned, 624 size floor and 157 support floor")
    if key == "community_go":
        t = d["Data"]
        if facts["tests"] != {"all": 142020, "toxodb": 91592}:
            bad.append("the tests are not 91,592 Curated and 142,020 Full")
        if t["Annotation"].value_counts().to_dict() != {"Full": 521, "Curated": 229} or t["Community"].nunique() != 50:
            bad.append("the rows are not 229 Curated and 521 Full in 50 communities")
    if key == "community_hyperlopit":
        t = d["Data"]
        if facts["tests"] != {"class": 2808, "compartment": 1836}:
            bad.append("the tests are not 1,836 compartment and 2,808 class")
        if t["Level"].value_counts().to_dict() != {"class": 44, "compartment": 38} or t["Community"].nunique() != 29:
            bad.append("the rows are not 38 compartment and 44 class in 29 communities")
        if (t["N"] != 4713).any():
            bad.append("the universe is not 4,713 genes")
    if key == "community_regulators":
        t = d["Tests"]
        if t["Mode"].value_counts().to_dict() != {"activation": 3748, "repression": 2919} or t["Community"].nunique() != 106:
            bad.append("the tests are not 3,748 activation and 2,919 repression in 106 communities")
        if facts["tests"] != 108 * 21 * 24 * 2:
            bad.append("the tests run are not 108,864")
    if key == "budding_gene_set":
        t = d["Data"]
        if (len(t), (t["In clustered set"] == "yes").sum(), (t["Community"] == "unassigned").sum()) != (45, 42, 5):
            bad.append("the set is not 45 genes, 42 clustered and 5 unassigned")
    if bad:
        raise ValueError(f"{key}: the Info text does not agree with the data: {bad}")


# ---------------------------------------------------------------- main
BUILDERS = {"consensus_sensitivity": consensus_sensitivity, "gene_communities": gene_communities,
            "community_go": community_go, "community_hyperlopit": community_hyperlopit,
            "community_regulators": community_regulators, "budding_gene_set": budding_gene_set}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--key", action="append", choices=KEYS, help="make only this table (repeatable)")
    keys = ap.parse_args().key or KEYS
    if "consensus_sensitivity" in keys and not CURVE.is_file():
        raise SystemExit(f"missing {CURVE.relative_to(ROOT)}: run stages 11 and 18a first")
    OUT.mkdir(parents=True, exist_ok=True)
    for key in keys:
        sheets, facts = BUILDERS[key]()
        check_claims(key, sheets, facts)
        info = read_info(TEXT / f"{key}.info.json")
        write_xlsx(OUT / f"{key}.xlsx", info, sheets, CREATED[key], STYLE[key])
        tsvs = write_tsvs(OUT, key, info, sheets)
        size = ", ".join(f"{s.name} {len(s.frame)} x {len(s.frame.columns)}" for s in sheets)
        print(f"{key}: {size}; wrote {key}.xlsx, {', '.join(tsvs)}", flush=True)


if __name__ == "__main__":
    main()
