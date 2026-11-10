"""Stage 11: the REA Pareto front of the 630-network parameter grid.

Reads data/grid5/scores_grid.tsv and data/grid5/scores.tsv. Writes outputs/11_pareto_front/:

  front_rea.txt            the 61 front members (run IDs, one per line)
  rea_pareto_front.xlsx    the supplementary table rea_pareto_front (sheets Info and Data)
  rea_pareto_front.tsv     the Data sheet as TSV, with the Info text as "#" comment lines
  fig3c_pareto_points.csv  the points of Fig 3C (630 networks, three objectives, front flag)

Run: uv run python stages/11_pareto_front/run.py
"""
from __future__ import annotations

import datetime
import re
from pathlib import Path

import numpy as np
import pandas as pd
import xlsxwriter

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
OUT = ROOT / "outputs" / "11_pareto_front"

# Rows of the score tables that define the front: the REA clustering arm, seed 0 (the only
# seed), native commitment. nb_stability and mlr_rnative_pooled are the same at every
# commitment level. Only cl_reach changes.
ARM = "ml_rea_dtc_eunone_lkaverage_cons"
SEED = 0
COMMITMENT = "native"
OBJECTIVES = ["cl_reach", "nb_stability", "mlr_rnative_pooled"]
N_RUNS, N_FRONT = 630, 61

LEVELS = dict(q=[0.025, 0.05, 0.075, 0.10, 0.125], lfc=[0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5],
              pct=[0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09], crci=[95, 100])
REPRESENTATIVE = dict(q=0.075, lfc=0.25, pct=0.05, crci=95)
RUN_ID = re.compile(r"_lfc(?P<lfc>[\d.]+)_pct(?P<pct>[\d.]+)_.*__q(?P<q>[\d.]+)_crci(?P<crci>\d+)_")

# ---------------------------------------------------------------- table text (as published)
TITLE = ("The 630 networks of the parameter grid, with the four thresholds, the three objectives, "
         "the network size and a flag for the 61 Pareto-optimal networks (Front = yes).")
SHEET_DESCRIPTION = (
    "One row per network of the 630-network parameter grid (thresholds q, L, P and c), with the three "
    "maximized objectives, the Front flag (yes for the 61 Pareto-optimal networks, no for the 569 "
    "dominated ones), the number of grid networks that dominate it, its size (edges, genes, factors), "
    "the Representative flag and the run ID.")
# column name, definition, xlsx number format
COLUMNS = [
    ("q", "Peak-call q-value threshold.", "0.000"),
    ("L", "Effect-size floor (0, 0.25, or 0.5).", "0.00"),
    ("P", "Detection floor (fraction of cells).", "0.00"),
    ("c", "Low-signal trim level (percent).", None),
    ("Reach", "First maximized objective, given to six decimals so that the front can be reproduced "
     "with exact comparisons.", "0.000000"),
    ("One-step stability", "Second maximized objective.", "0.000000"),
    ("GO recall", "Third maximized objective.", "0.000000"),
    ("Front", "yes if the network is a member of the Pareto front (non-dominated on Reach, One-step "
     "stability and GO recall), no otherwise.", None),
    ("Dominated by", "Number of other networks of the grid that dominate this network (0 for front "
     "members).", None),
    ("Edges", "Edges in the network of that grid member.", None),
    ("Genes", "Target genes with at least one edge.", None),
    ("Factors", "Factors with at least one edge.", None),
    ("Representative", "yes for the single-network setting used for examples (q = 0.075, L = 0.25, "
     "P = 0.05, c = 95), no otherwise.", None),
    ("Run ID", "Network identifier in the grid.", None),
]
NOTES = [("Significance", "The table has no Significant column because it contains no hypothesis test.")]
# Column widths and creation time that give the same workbook as the published one.
DATA_WIDTHS = [10.71] * 5 + [22.71, 13.71, 10.71, 14.71, 10.71, 10.71, 11.71, 16.71, 100.71]
INFO_WIDTHS = [18, 28, 100]
CREATED = datetime.datetime(2026, 10, 28, 15, 40, 53)


# ---------------------------------------------------------------- front
def pareto_counts(X: np.ndarray) -> np.ndarray:
    """For each row, the number of rows that dominate it. All columns are maximized.
    Row i dominates row j when i >= j in every column and i > j in at least one (exact)."""
    ge = (X[:, None, :] >= X[None, :, :]).all(axis=2)
    gt = (X[:, None, :] > X[None, :, :]).any(axis=2)
    return (ge & gt).sum(axis=0)


def _select(path: Path, cols: list[str]) -> pd.DataFrame:
    key = ["run_id", "arm", "seed", "commitment"]
    d = pd.read_csv(path, sep="\t", usecols=key + cols)
    d = d[(d["arm"] == ARM) & (d["seed"] == SEED) & (d["commitment"] == COMMITMENT)]
    return d[["run_id"] + cols]


def load_grid() -> pd.DataFrame:
    """The 630 grid networks in score-table order, with thresholds, objectives, size and front."""
    g = _select(DATA / "grid5/scores_grid.tsv", ["cl_reach", "nb_stability"])
    s = _select(DATA / "grid5/scores.tsv", ["mlr_rnative_pooled", "edges", "n_targets", "n_sources",
                                            "p_lfc", "p_pct", "p_crci_pct", "p_cr_version"])
    d = g.merge(s, on="run_id", how="inner", validate="1:1").reset_index(drop=True)
    if len(d) != N_RUNS or d[OBJECTIVES].isna().any().any():
        raise ValueError(f"expected {N_RUNS} complete runs, got {len(d)}")

    # Thresholds from the run ID, checked against the recorded run parameters.
    p = d["run_id"].str.extract(RUN_ID)
    d["q"], d["lfc"], d["pct"] = p["q"].astype(float), p["lfc"].astype(float), p["pct"].astype(float)
    d["crci"] = p["crci"].astype(int)
    assert np.allclose(d["lfc"], d["p_lfc"]) and np.allclose(d["pct"], d["p_pct"])
    assert (d["crci"] == d["p_crci_pct"]).all()
    assert all(f"_q{q:g}" in v.replace("q0.10", "q0.1") for q, v in zip(d["q"], d["p_cr_version"]))
    for k, levels in LEVELS.items():
        assert sorted(d[k].unique()) == levels, k
    assert not d.duplicated(list(LEVELS)).any()

    d["dominated_by"] = pareto_counts(d[OBJECTIVES].to_numpy(float))
    d["on_front"] = d["dominated_by"] == 0
    if d["on_front"].sum() != N_FRONT:
        raise ValueError(f"expected {N_FRONT} front members, got {d['on_front'].sum()}")
    d["representative"] = np.logical_and.reduce([np.isclose(d[k], v) for k, v in REPRESENTATIVE.items()])
    assert d["representative"].sum() == 1 and d.loc[d["representative"], "on_front"].all()
    return d


# ---------------------------------------------------------------- outputs
def table(d: pd.DataFrame) -> pd.DataFrame:
    """The Data sheet of rea_pareto_front."""
    yes_no = lambda b: np.where(b, "yes", "no")  # noqa: E731
    t = pd.DataFrame({
        "q": d["q"], "L": d["lfc"], "P": d["pct"], "c": d["crci"],
        "Reach": d["cl_reach"].round(6), "One-step stability": d["nb_stability"].round(6),
        "GO recall": d["mlr_rnative_pooled"].round(6),
        "Front": yes_no(d["on_front"]), "Dominated by": d["dominated_by"],
        "Edges": d["edges"], "Genes": d["n_targets"], "Factors": d["n_sources"],
        "Representative": yes_no(d["representative"]), "Run ID": d["run_id"],
    })
    assert list(t.columns) == [c[0] for c in COLUMNS]
    return t


def write_xlsx(t: pd.DataFrame, path: Path) -> None:
    wb = xlsxwriter.Workbook(path, {"constant_memory": True})
    wb.set_properties({"created": CREATED})
    bold = wb.add_format({"bold": True})
    head = wb.add_format({"bold": True, "valign": "top"})
    top = wb.add_format({"valign": "top"})
    wrap = wb.add_format({"valign": "top", "text_wrap": True})
    num = {c[2]: wb.add_format({"num_format": c[2]}) for c in COLUMNS if c[2]}

    # Sheet order Info, Data. The Data sheet is filled first: this gives the same style
    # indices as the published workbook.
    info, ws = wb.add_worksheet("Info"), wb.add_worksheet("Data")
    for j, w in enumerate(DATA_WIDTHS):
        ws.set_column(j, j, w)
    ws.freeze_panes(1, 0)
    ws.autofilter(0, 0, len(t), len(COLUMNS) - 1)
    ws.write_row(0, 0, list(t.columns), bold)
    fmts = [num[c[2]] if c[2] else None for c in COLUMNS]
    for i, row in enumerate(t.itertuples(index=False), start=1):
        for j, v in enumerate(row):
            ws.write(i, j, v.item() if isinstance(v, np.generic) else v, fmts[j])
    for j, w in enumerate(INFO_WIDTHS):
        info.set_column(j, j, w, wrap if j == 2 else None)
    info.write(0, 0, TITLE, head)
    info.write_row(2, 0, ["Sheet", "Rows", "Description"], head)
    info.write(3, 0, "Data", top)
    info.write(3, 1, len(t), top)
    info.write(3, 2, SHEET_DESCRIPTION, wrap)
    info.write_row(5, 0, ["Sheet", "Column", "Definition"], head)
    r = 6
    for name, definition, _ in COLUMNS:
        info.write(r, 0, "Data", top)
        info.write(r, 1, name, top)
        info.write(r, 2, definition, wrap)
        r += 1
    info.write(r + 1, 0, "Notes", head)
    for k, (name, text) in enumerate(NOTES):
        info.write(r + 2 + k, 0, name, top)
        info.write(r + 2 + k, 2, text, wrap)

    wb.close()


def tsv_value(v) -> str:
    """Numbers as stored in the workbook: whole numbers without a decimal point."""
    if isinstance(v, (float, np.floating)):
        return str(int(v)) if float(v).is_integer() else repr(float(v))
    return str(v)


def write_tsv(t: pd.DataFrame, path: Path) -> None:
    lines = [f"# {TITLE}", "#", f"# Table: {SHEET_DESCRIPTION}", f"# Rows: {len(t)}", "# Columns:"]
    lines += [f"#   {name}: {definition}" for name, definition, _ in COLUMNS]
    lines += ["# Notes:"] + [f"#   {text}" for _, text in NOTES]
    lines.append("\t".join(t.columns))
    lines += ["\t".join(tsv_value(v) for v in row) for row in t.itertuples(index=False)]
    path.write_text("\n".join(lines) + "\n")


def fig3c_points(d: pd.DataFrame) -> pd.DataFrame:
    """Data of Fig 3C: every grid network in the three objective planes, front members flagged."""
    p = d[["run_id", "q", "lfc", "pct"]].assign(trim="crci" + d["crci"].map("{:03d}".format))
    p = pd.concat([p, d[OBJECTIVES + ["on_front"]]], axis=1)
    return p.sort_values(["q", "lfc", "pct", "trim"]).reset_index(drop=True)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    d = load_grid()
    front = d.loc[d["on_front"], "run_id"].tolist()
    (OUT / "front_rea.txt").write_text("\n".join(front))
    t = table(d)
    write_xlsx(t, OUT / "rea_pareto_front.xlsx")
    write_tsv(t, OUT / "rea_pareto_front.tsv")
    fig3c_points(d).to_csv(OUT / "fig3c_pareto_points.csv", index=False)
    print(f"front: {len(front)} of {len(d)} networks")
    print(f"wrote front_rea.txt, rea_pareto_front.xlsx, rea_pareto_front.tsv and fig3c_pareto_points.csv "
          f"to {OUT.relative_to(ROOT)}/")


if __name__ == "__main__":
    main()
