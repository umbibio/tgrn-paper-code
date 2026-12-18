"""Write the supplementary-table index of README.md from the list of titles below.

Each row is one supplementary table that this repository rebuilds: its title in the paper, its key,
the stage that rebuilds it and the command of that stage. The titles and the order of the paper are
in TITLES below. A workbook holds no short title (its Info sheet starts with a description), so the
titles are kept here. The script checks TITLES against two places and stops with an error if they do
not agree:

  data/reference/<key>.xlsx   the published workbook of each table (core part of the data)
  stages/<stage>/run.py       the keys that each stage writes as outputs/<stage>/<key>.xlsx

With --check, the script also checks the table list of each stage README (the table with the columns
Key and Title): it must list the keys that the stage writes, each with its title in TITLES.

Run:
  uv run python scripts/table_index.py            # print the index (Markdown)
  uv run python scripts/table_index.py --write    # replace the index in README.md
  uv run python scripts/table_index.py --check    # exit 1 if README.md or a stage README is not up to date
"""
from __future__ import annotations

import argparse
import ast
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REFERENCE = ROOT / "data" / "reference"
STAGES = ROOT / "stages"
README = ROOT / "README.md"
START = "<!-- table_index:start -->"
END = "<!-- table_index:end -->"

#: (key, title in the paper), in the order of the paper.
TITLES = [
    ("scrna_qc_summary", "scRNA-seq quality-control summary"),
    ("budding_gene_set", "Daughter-cell budding gene set"),
    ("cutrun_samples", "CUT&RUN libraries of the network"),
    ("software_versions", "Software and versions"),
    ("scrna_filter_parameters", "scRNA-seq filter parameters"),
    ("per_cell_tables", "scRNA-seq per-cell tables"),
    ("de_windows", "Differential expression time windows"),
    ("pooled_de_files", "Pooled differential expression tables"),
    ("de_summary", "Differential expression summary"),
    ("pf_stage_markers", "*Plasmodium falciparum* stage markers"),
    ("cutrun_not_selected", "CUT&RUN libraries not selected"),
    ("cutrun_selection_check", "CUT&RUN library selection check"),
    ("rea_pareto_front", "Parameter grid and Pareto front"),
    ("consensus_edges", "Consensus network edges"),
    ("consensus_sensitivity", "Consensus network sensitivity"),
    ("gene_communities", "Gene communities"),
    ("community_go", "Community GO enrichment"),
    ("community_hyperlopit", "Community hyperLOPIT enrichment"),
    ("binding_response", "Binding and knockdown response overlap"),
    ("community_regulators", "Community regulators"),
    ("annotator_calls", "Functional Annotator calls"),
    ("community_compositions", "Community functional composition"),
    ("community_summaries", "Community tightness summaries"),
    ("sequencing_accessions", "Sequencing libraries and accessions"),
]


def stage_keys(run_py: Path) -> set[str]:
    """The table keys that a stage writes: the names in KEYS or BUILDERS, and literal '<key>.xlsx' names."""
    tree = ast.parse(run_py.read_text(encoding="utf-8"))
    keys: set[str] = set()
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id in ("KEYS", "BUILDERS")
                                                for t in node.targets):
            value = node.value
            items = value.keys if isinstance(value, ast.Dict) else getattr(value, "elts", [])
            keys |= {i.value for i in items if isinstance(i, ast.Constant) and isinstance(i.value, str)}
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, str):
            stem = node.value.removesuffix(".xlsx")
            if stem != node.value and stem.isidentifier():
                keys.add(stem)
    return keys


def index_rows() -> list[tuple[str, str, str]]:
    """(title, key, stage) for each table, in paper order. Stops with an error on any mismatch."""
    errors: list[str] = []
    titles = dict(TITLES)
    if len(titles) != len(TITLES):
        errors.append("TITLES has a key more than one time")

    stage_of: dict[str, str] = {}
    for run_py in sorted(STAGES.glob("*/run.py")):
        for key in stage_keys(run_py):
            stage = run_py.parent.name
            if key in stage_of:
                errors.append(f"{key}: written by {stage_of[key]} and by {stage}")
            stage_of[key] = stage

    workbooks = {p.stem for p in REFERENCE.glob("*.xlsx")}
    if not workbooks:
        errors.append(f"no workbooks in {REFERENCE.relative_to(ROOT)}. Deploy the core part first")
    for key in sorted(workbooks - set(stage_of)):
        errors.append(f"{key}: published workbook, but no stage writes it")
    for key in sorted((set(stage_of) | workbooks) - set(titles)):
        errors.append(f"{key}: no title in TITLES")
    for key in sorted(set(titles) - set(stage_of)):
        errors.append(f"{key}: in TITLES, but no stage writes it")
    if errors:
        sys.exit("table_index.py:\n  " + "\n  ".join(errors))
    return [(title, key, stage_of[key]) for key, title in TITLES]


def readme_titles(readme: Path) -> dict[str, list[str]]:
    """Key -> titles, from the Markdown tables of a README with the columns Key and Title."""
    found: dict[str, list[str]] = {}
    lines = readme.read_text(encoding="utf-8").splitlines()
    for i, line in enumerate(lines):
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if not line.startswith("|") or "Key" not in cells or "Title" not in cells:
            continue
        k, t = cells.index("Key"), cells.index("Title")
        for row in lines[i + 2:]:
            if not row.startswith("|"):
                break
            values = [c.strip() for c in row.strip().strip("|").split("|")]
            found.setdefault(values[k].strip("`"), []).append(values[t])
    return found


def stage_readme_errors(rows: list[tuple[str, str, str]]) -> list[str]:
    """The differences between TITLES and the table lists of the stage READMEs."""
    errors: list[str] = []
    keys_of: dict[str, set[str]] = {}
    for _, key, stage in rows:
        keys_of.setdefault(stage, set()).add(key)
    titles = dict(TITLES)
    for stage, keys in sorted(keys_of.items()):
        readme = STAGES / stage / "README.md"
        found = readme_titles(readme) if readme.is_file() else {}
        where = readme.relative_to(ROOT)
        for key in sorted(keys - set(found)):
            errors.append(f"{where}: no row for {key} in a table with the columns Key and Title")
        for key in sorted(set(found) - keys):
            errors.append(f"{where}: lists {key}, but the stage does not write it")
        for key in sorted(keys & set(found)):
            for title in found[key]:
                if title != titles[key]:
                    errors.append(f"{where}: {key} has the title {title!r}, TITLES has {titles[key]!r}")
    return errors


def markdown(rows: list[tuple[str, str, str]]) -> str:
    lines = [f"The stages rebuild {len(rows)} supplementary tables. They are in the order of the paper.", "",
             "| Table | Key | Stage folder | Command |", "|---|---|---|---|"]
    for title, key, stage in rows:
        lines.append(f"| {title} | `{key}` | [`stages/{stage}`](stages/{stage}/README.md) "
                     f"| `uv run python stages/{stage}/run.py` |")
    return "\n".join(lines) + "\n"


def readme_with(table: str) -> tuple[str, str]:
    text = README.read_text(encoding="utf-8")
    if text.count(START) != 1 or text.count(END) != 1:
        sys.exit(f"table_index.py: README.md needs one {START} line and one {END} line")
    head, rest = text.split(START + "\n", 1)
    _, tail = rest.split(END, 1)
    return text, head + START + "\n" + table + END + tail


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true", help="replace the index in README.md")
    mode.add_argument("--check", action="store_true", help="exit 1 if README.md is not up to date")
    args = ap.parse_args()

    rows = index_rows()
    table = markdown(rows)
    if not (args.write or args.check):
        print(table, end="")
        return
    old, new = readme_with(table)
    stage_errors = stage_readme_errors(rows)
    if args.check:
        problems = list(stage_errors)
        if old != new:
            problems.insert(0, "README.md: the table index is not up to date. "
                               "Run: uv run python scripts/table_index.py --write")
        if problems:
            sys.exit("table_index.py:\n  " + "\n  ".join(problems))
        print(f"README.md and the stage READMEs: the table titles are up to date ({len(rows)} tables)")
        return
    if old != new:
        README.write_text(new, encoding="utf-8")
    print(f"README.md: wrote the table index ({len(rows)} tables)")
    for e in stage_errors:
        print(f"  edit by hand: {e}")


if __name__ == "__main__":
    main()
