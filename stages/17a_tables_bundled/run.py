"""Stage 17a: five supplementary tables from the bundled DE, CUT&RUN and consensus files.

Writes outputs/17a_tables_bundled/<key>.xlsx and one TSV for each data sheet:

  de_windows        the 24 time windows of the DE contrasts
  pooled_de_files   the 42 pooled DE tables of the 21 factors, with the SRA accessions
  de_summary        DE counts of each factor, bulk and along the cycle, direct and indirect
  consensus_edges   the edges of the front_rea consensus network (support >= 31 of 61), and a summary
  binding_response  overlap of the CUT&RUN targets of each factor with the DEGs of each knockdown

Reads data/de/pooled20/, data/de/pooled20_runs/, data/cnr/, data/consensus/front_rea__cons50/ and
data/sra/. The Info text comes from text/. data/de/pooled20_runs/ holds the <stem>.run.json records of
stage 05, so this stage does not need a run of stage 05. verify.py checks that the records of a new run
of stage 05 (outputs/05_pooled_de/) agree with them in the fields that this stage uses.

Run: uv run python stages/17a_tables_bundled/run.py [--key KEY ...]
"""
from __future__ import annotations

import argparse
import datetime
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

from tgrn_paper import de_criteria as DE
from tgrn_paper.supp_table import InfoStyle, Sheet, read_info, write_tsvs, write_xlsx

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
TEXT = Path(__file__).resolve().parent / "text"
OUT = ROOT / "outputs" / "17a_tables_bundled"
STAGE05 = ROOT / "outputs" / "05_pooled_de"
POOLED = DATA / "de" / "pooled20"
RUNS = DATA / "de" / "pooled20_runs"
VERSION = "nodupsPureCCA"
CNR = DATA / "cnr" / "network_CnR_2026-08-11_nodups_q0.075_fe1.0.csv.gz"
TSS = DATA / "cnr" / "TSS_1000bpUp_1000bpDown.bed"
CONSENSUS = DATA / "consensus" / "front_rea__cons50"
SRA = DATA / "sra" / "sra_accessions_PRJNA1573244.tsv"

#: Factor name in the file names -> canonical factor name.
CANONICAL = {"HP1": "EPL1", "MYBX": "Cdc5", "MYBY": "DMAP1"}
#: AP2XII-8 is not in BioProject PRJNA1573244. Its raw data are run SRR25532658 of PRJNA1002574.
SRA_AP2XII_8 = (None, "SRR25532658", None)
#: WT phases. A window is in the phase that contains its center.
PHASES = [("G1a", 0.0, 1.6), ("G1b", 1.6, 3.7), ("S", 3.7, 4.9), ("M/C", 4.9, 6.0)]
WINDOW = re.compile(r"^interval_(\d):(\d{3})m_to_(\d{3})m\|KD_vs_WT$")
N_WINDOWS = 24
SMALL_SET = 25                  # binding_response: fewer bound genes than this is a small set
PSEUDO = 0.5                    # binding_response: log2((Overlap + 0.5) / (Expected + 0.5))
SUPPORT_MIN = 31                # consensus_edges: support of at least 31 of the 61 front members

# ---------------------------------------------------------------- layout of the published workbooks
CREATED = {
    "de_windows": datetime.datetime(2026, 10, 28, 21, 44, 40),
    "pooled_de_files": datetime.datetime(2026, 12, 5, 18, 39, 6),
    "de_summary": datetime.datetime(2026, 10, 28, 22, 33, 6),
    "consensus_edges": datetime.datetime(2026, 10, 28, 21, 47, 2),
    "binding_response": datetime.datetime(2026, 10, 28, 22, 33, 8),
}
STYLE = {
    "de_windows": InfoStyle(header="bold", wrap_names=True),
    "pooled_de_files": InfoStyle(header="bold", wrap_names=True),
    "de_summary": InfoStyle(),
    "consensus_edges": InfoStyle(),
    "binding_response": InfoStyle(),
}
WIDTHS = {
    "de_windows": [8, 13, 11, 12, 8],
    "pooled_de_files": [27, 24, 14, 14, 11, 8, 12, 14, 10, 10, 13, 11],
    "de_summary": [11, 10, 10, 14, 18, 9, 11, 11, 24, 24, 20, 22, 22, 10, 12, 13, 18, 24, 24, 13, 11, 13, 13,
                   15, 16, 22, 19],
    "consensus_edges": [11.71, 12.71, 16.71, 10.71, 12.71, 9.71],
    "consensus_summary": [14.71, 10.71, 14.71, 14.71, 10.71, 11.71, 18.71, 24.71],
    "binding_response": [16.71, 12.71, 8.71, 11.71, 10.71, 10.71, 11.71, 11.71, 23.71, 12.71, 19.71, 10.71,
                         11.71, 13.71, 12.71, 15.71, 13.71],
}


# ---------------------------------------------------------------- inputs
def libraries() -> list[str]:
    """The 21 knockdown libraries, in file name order."""
    libs = sorted(p.name.split(".filtered10.")[0] for p in POOLED.glob(f"*.{VERSION}.de_pooled_time.csv.gz"))
    if len(libs) != 21:
        raise ValueError(f"expected 21 pooled time tables in {POOLED}, found {len(libs)}")
    return libs


def factor_of(library: str) -> str:
    raw = library.split("_RH.KD.")[0]
    return CANONICAL.get(raw, raw)


def stem(library: str) -> str:
    return f"{library}.filtered10.annotations.{VERSION}"


def pooled(library: str, kind: str, columns: list[str]) -> pd.DataFrame:
    return pd.read_csv(POOLED / f"{stem(library)}.de_pooled_{kind}.csv.gz", comment="#", usecols=columns)


def run_record(library: str, folder: Path = RUNS) -> dict:
    """The run record of stage 05 of one library: the bundled copy, or the one in another folder."""
    return json.loads((folder / f"{stem(library)}.run.json").read_text())


def record_fields(r: dict) -> dict:
    """The fields of a run record that this stage uses."""
    return {"m": r["m"], "seeds": sorted({int(s) for fits in r["per_seed_fit"].values() for s in fits}),
            "audits": {c: (a["m_min"], a["m_expected"]) for c, a in r["audits"].items()},
            **{k: r[k] for k in ("n_cells_wt", "n_cells_kd", "rows_time", "rows_bulk")}}


def window(contrast: str) -> dict:
    """Set, start, end (min) and center (h) of a window contrast."""
    m = WINDOW.match(contrast)
    if m is None:
        raise ValueError(f"not a window contrast: {contrast}")
    s, a, b = int(m.group(1)), int(m.group(2)), int(m.group(3))
    if (b - a) % 360 != 60:
        raise ValueError(f"window is not 60 min wide: {contrast}")
    return dict(set=s, start=a, end=b, center=((a + 30) % 360) / 60)


def phase(center: float) -> str:
    for name, lo, hi in PHASES:
        if lo <= center < hi:
            return name
    raise ValueError(f"window center {center} h is in no phase")


def windows_of(time: pd.DataFrame) -> pd.DataFrame:
    """One row for each window contrast of a time table, ordered by center."""
    w = pd.DataFrame([dict(contrast=c, **window(c)) for c in time["contrast"].unique()])
    w["phase"] = w["center"].map(phase)
    if len(w) != N_WINDOWS or w["center"].duplicated().any():
        raise ValueError("expected 24 windows with distinct centers")
    return w.sort_values("center").reset_index(drop=True)


def bound_genes() -> dict[str, set[str]]:
    """Genes with a q < 0.075 CUT&RUN peak in the promoter, for each factor."""
    c = pd.read_csv(CNR, usecols=["factor_name", "gene_id"])
    return {f: set(g) for f, g in c.groupby("factor_name")["gene_id"]}


# ---------------------------------------------------------------- de_windows
def de_windows() -> list[Sheet]:
    ref = None
    for lib in libraries():
        w = windows_of(pooled(lib, "time", ["contrast"]))[["set", "start", "end", "center", "phase"]]
        if ref is None:
            ref = w
        elif not w.equals(ref):
            raise ValueError(f"{lib}: the windows differ from those of {libraries()[0]}")
    t = ref.set_axis(["Set", "Start (min)", "End (min)", "Center (h)", "Phase"], axis=1)
    return [Sheet("Data", t, WIDTHS["de_windows"], {"Center (h)": "0.00"})]


# ---------------------------------------------------------------- pooled_de_files
def sra_accessions(factor: str) -> tuple:
    if factor == "AP2XII-8":
        return SRA_AP2XII_8
    acc = pd.read_csv(SRA, sep="\t", comment="#", dtype=str).set_index("library_ID")
    name = f"{factor}_2hIAA_scRNA"
    return name, acc.loc[name, "SRR"], acc.loc[name, "BioSample"]


def pooled_de_files() -> list[Sheet]:
    rows = []
    for lib in libraries():
        r = run_record(lib)
        seeds = sorted({int(s) for fits in r["per_seed_fit"].values() for s in fits})
        if seeds != list(range(len(seeds))) or len(seeds) != r["m"]:
            raise ValueError(f"{lib}: seeds {seeds}, m = {r['m']}")
        # Each contrast keeps only the genes tested under all m seeds: the intersection variant.
        if any(a["m_min"] != r["m"] or a["m_expected"] != r["m"] for a in r["audits"].values()):
            raise ValueError(f"{lib}: not the intersection variant")
        factor = factor_of(lib)
        rows.append([lib, *sra_accessions(factor), factor, f"{seeds[0]}–{seeds[-1]}", r["m"], "intersection",
                     r["n_cells_wt"], r["n_cells_kd"], r["rows_time"], r["rows_bulk"]])
    t = pd.DataFrame(rows, columns=["Library", "SRA library_ID", "SRA run", "BioSample", "Factor", "Seeds",
                                    "Partitions", "Variant", "WT cells", "KD cells", "Window rows", "Bulk rows"])
    return [Sheet("Data", t, WIDTHS["pooled_de_files"])]


# ---------------------------------------------------------------- de_summary
def pct(n: int, d: int) -> float:
    return round(100 * n / d, 1) if d > 0 else np.nan


def de_summary() -> list[Sheet]:
    bound = bound_genes()
    cols = ["contrast", "gene_ids", "Qbar", "p_adj", "pct_expr_cnd", "pct_expr_ref", "V_between_frac"]
    rows = []
    for lib in libraries():
        factor, r = factor_of(lib), run_record(lib)
        b = pooled(lib, "bulk", cols)
        t = pooled(lib, "time", cols)
        bdeg = DE.de_mask(b)
        up, down = set(b.gene_ids[bdeg & (b.Qbar > 0)]), set(b.gene_ids[bdeg & (b.Qbar < 0)])
        t["deg"] = DE.de_mask(t)
        g = t.groupby("contrast")
        per_window = pd.DataFrame(dict(tested=g.size(), degs=g["deg"].sum(),
                                       bt=g["V_between_frac"].median()))
        if len(per_window) != N_WINDOWS:
            raise ValueError(f"{lib}: {len(per_window)} windows")
        d = t[t.deg]
        bf = bound[factor]
        rows.append([
            factor, r["n_cells_wt"], r["n_cells_kd"], len(b), int((b.p_adj < DE.FDR_MAX).sum()),
            len(up), len(down), len(up) + len(down),
            int(per_window.tested.min()), int(per_window.tested.max()), t.gene_ids.nunique(),
            int(per_window.degs.min()), int(per_window.degs.max()),
            d.gene_ids[d.Qbar > 0].nunique(), d.gene_ids[d.Qbar < 0].nunique(), d.gene_ids.nunique(),
            round(float(b.V_between_frac.median()), 4), round(float(per_window.bt.min()), 3),
            round(float(per_window.bt.max()), 3),
            len(bf), len(up & bf), len(down & bf), len(up - bf), len(down - bf), len((up | down) & bf),
            pct(len(down & bf), len((up | down) & bf)), pct(len(down), len(up) + len(down)),
        ])
    t = pd.DataFrame(rows, columns=[
        "Factor", "WT cells", "KD cells", "Tested, bulk", "FDR < 0.05, bulk", "Bulk up", "Bulk down", "Bulk DEGs",
        "Tested per window, min", "Tested per window, max", "Tested, any window", "DEGs per window, min",
        "DEGs per window, max", "Union up", "Union down", "Union genes", "Median B/T, bulk",
        "Median B/T, window min", "Median B/T, window max", "Bound genes", "Direct up", "Direct down",
        "Indirect up", "Indirect down", "Direct targets", "Direct activated (%)", "All activated (%)"])
    formats = {"Median B/T, bulk": "0.0000", "Median B/T, window min": "0.000", "Median B/T, window max": "0.000",
               "Direct activated (%)": "0.0", "All activated (%)": "0.0"}
    return [Sheet("Data", t, WIDTHS["de_summary"], formats)]


# ---------------------------------------------------------------- consensus_edges
def read_wide(path: Path) -> pd.DataFrame:
    return pd.read_csv(path).set_index(["time", "source_ids"])


def consensus_edges() -> list[Sheet]:
    net = read_wide(CONSENSUS / "network_wide.csv.gz").stack().dropna().rename("weight")
    sup = read_wide(CONSENSUS / "consensus" / "support.csv.gz").stack().rename("support")
    e = net.to_frame().join(sup, how="left").reset_index()
    e.columns = ["time", "factor", "gene", "weight", "support"]
    if e["support"].isna().any() or (e["support"] < SUPPORT_MIN).any() or (e["weight"] == 0).any():
        raise ValueError("an edge has no support, a support below 31 or a zero weight")
    e["window_h"] = e["time"].str.extract(r"^time_([\d.]+)h$")[0].astype(float)
    e["support"] = e["support"].astype(int)
    e = e.sort_values(["window_h", "factor", "gene"], kind="stable").reset_index(drop=True)
    edges = pd.DataFrame({"window_h": e.window_h, "factor": e.factor, "gene": e.gene,
                          "weight": e.weight.round(5),
                          "effect": np.where(e.weight > 0, "activation", "repression"), "support": e.support})

    def summary(d: pd.DataFrame, name: str) -> list:
        return [name, len(d), int((d.weight > 0).sum()), int((d.weight < 0).sum()), d.gene.nunique(),
                d.window_h.nunique(), _number(np.median(d.support)), round(float(np.median(d.weight.abs())), 3)]

    rows = [summary(d, f) for f, d in edges.groupby("factor")]
    rows.sort(key=lambda r: -r[1])
    rows.append(summary(edges, "All factors"))
    s = pd.DataFrame(rows, columns=["Factor", "Edges", "Activation", "Repression", "Genes", "Windows",
                                    "Median support", "Median absolute weight"])
    return [Sheet("Edges", edges, WIDTHS["consensus_edges"], {"window_h": "0.00", "weight": "0.00000"}),
            Sheet("Summary", s, WIDTHS["consensus_summary"], {"Median absolute weight": "0.000"})]


def _number(x: float):
    """A whole number as int."""
    return int(x) if float(x).is_integer() else float(x)


# ---------------------------------------------------------------- binding_response
def phase_degs(library: str) -> dict[tuple[str, str], set[str]]:
    """DEG sets of one knockdown for each (phase, direction). A gene gets one direction in a phase:
    the sign of Qbar in its DE window of that phase with the largest |Qbar|."""
    t = pooled(library, "time", ["contrast", "gene_ids", "Qbar", "p_adj", "pct_expr_cnd", "pct_expr_ref"])
    w = windows_of(t).set_index("contrast")["phase"]
    d = t[DE.de_mask(t)].copy()
    d["phase"] = d["contrast"].map(w)
    top = d.loc[d["Qbar"].abs().groupby([d["phase"], d["gene_ids"]]).idxmax()]
    sets = {}
    for ph, _, _ in PHASES:
        p = top[top["phase"] == ph]
        sets[(ph, "down")] = set(p.gene_ids[p.Qbar < 0])
        sets[(ph, "up")] = set(p.gene_ids[p.Qbar > 0])
        sets[(ph, "any")] = sets[(ph, "down")] | sets[(ph, "up")]
    return sets


def binding_response() -> list[Sheet]:
    universe = set(pd.read_csv(TSS, sep="\t", header=None, usecols=[3])[3])
    n = len(universe)
    # Only genes with a promoter window are kept. The others are on unplaced KE scaffolds.
    bound = {f: g & universe for f, g in bound_genes().items()}
    degs = {factor_of(lib): {k: v & universe for k, v in phase_degs(lib).items()} for lib in libraries()}
    if set(degs) != set(bound):
        raise ValueError(f"factors differ between CUT&RUN and DE: {set(degs) ^ set(bound)}")
    factors = sorted(bound, key=str.lower)
    n_tests = len(factors) * len(PHASES) * 2
    rows = []
    for cf in factors:
        a = bound[cf]
        for df in factors:
            for ph, _, _ in PHASES:
                for direction in ("down", "up", "any"):
                    b = degs[df][(ph, direction)]
                    k = len(a & b)
                    union, smaller = len(a | b), min(len(a), len(b))
                    expected = len(a) * len(b) / n
                    # The published values went through a CSV with six significant digits first.
                    jaccard = _sig6(k / union if union else 0.0)
                    overlap = _sig6(k / smaller if smaller else 0.0)
                    log2e = _sig6(float(np.log2((k + PSEUDO) / (expected + PSEUDO))))
                    p = _sig6(float(hypergeom.sf(k - 1, n, len(a), len(b))))
                    tested = cf == df and direction != "any"
                    adj = _sig3(min(1.0, n_tests * p)) if tested else None
                    rows.append([
                        cf, df, ph, direction, len(a), len(b), k, round(jaccard, 4), round(overlap, 4),
                        round(_sig6(expected), 2), round(log2e, 2) + 0.0, _sig3(p), adj,  # + 0.0: no -0
                        ("yes" if adj < 0.05 else "no") if tested else None, n,
                        "yes" if cf == df else "no", "yes" if len(a) < SMALL_SET else "no"])
    t = pd.DataFrame(rows, columns=[
        "CUT&RUN factor", "DE factor", "Phase", "Direction", "Bound", "DEGs", "Overlap", "Jaccard",
        "Overlap coefficient", "Expected", "log2 enrichment", "P", "Adj. P", "Significant", "Universe",
        "Same factor", "Small set"])
    formats = {"Jaccard": "0.0000", "Overlap coefficient": "0.0000", "Expected": "0.00", "log2 enrichment": "0.00"}
    return [Sheet("Data", t, WIDTHS["binding_response"], formats)]


def _sig3(x: float) -> float:
    """Three significant digits."""
    return float(f"{x:.3g}")


def _sig6(x: float) -> float:
    """The value as the original run wrote it to its CSV (float_format %.6g) and read it back.

    The reader of the original run gave digits / 10**k, for example 1405 / 1e70 for "1.405e-67".
    This can be one unit in the last place away from float("1.405e-67"). The difference decides
    the rounding of a tie to three significant digits (P is 1.4e-67, not 1.41e-67), so it is kept.
    """
    mantissa, _, exp = f"{abs(x):.5e}".partition("e")
    digits = mantissa.replace(".", "").rstrip("0") or "0"
    k = int(exp) - (len(digits) - 1)
    n = int(digits)
    v = n / float(f"1e{-k}") if k < 0 else n * float(f"1e{k}")
    return -v if x < 0 else v


# ---------------------------------------------------------------- main
BUILDERS = {"de_windows": de_windows, "pooled_de_files": pooled_de_files, "de_summary": de_summary,
            "consensus_edges": consensus_edges, "binding_response": binding_response}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--key", action="append", choices=list(BUILDERS), help="build only this table (repeatable)")
    keys = ap.parse_args().key or list(BUILDERS)
    OUT.mkdir(parents=True, exist_ok=True)
    for key in keys:
        sheets = BUILDERS[key]()
        info = read_info(TEXT / f"{key}.info.json")
        write_xlsx(OUT / f"{key}.xlsx", info, sheets, CREATED[key], STYLE[key])
        tsvs = write_tsvs(OUT, key, info, sheets)
        size = ", ".join(f"{s.name} {len(s.frame)} x {len(s.frame.columns)}" for s in sheets)
        print(f"{key}: {size}; wrote {key}.xlsx, {', '.join(tsvs)}")


if __name__ == "__main__":
    main()
