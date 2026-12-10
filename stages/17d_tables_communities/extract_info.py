"""Stage 17d, for maintainers: copy the Info sheet text of the reference workbooks to text/.

The Info text of the published workbooks was edited by hand. It exists only in the workbooks. This
script writes the Info sheet of each data/reference/<key>.xlsx to text/<key>.info.json, one list of
three cells for each row. run.py writes this text back verbatim.

Run: uv run python stages/17d_tables_communities/extract_info.py
"""
from __future__ import annotations

import json
from pathlib import Path

import openpyxl

ROOT = Path(__file__).resolve().parents[2]
TEXT = Path(__file__).resolve().parent / "text"
KEYS = ["consensus_sensitivity", "gene_communities", "community_go", "community_hyperlopit", "community_regulators",
        "budding_gene_set"]


def info_rows(path: Path) -> list[list]:
    wb = openpyxl.load_workbook(path, read_only=True)
    try:
        rows = [list(r) for r in wb["Info"].iter_rows(values_only=True)]
    finally:
        wb.close()
    assert all(len(r) == 3 for r in rows), path
    return rows


def main() -> None:
    TEXT.mkdir(exist_ok=True)
    for key in KEYS:
        rows = info_rows(ROOT / "data/reference" / f"{key}.xlsx")
        text = "[\n" + ",\n".join(json.dumps(r, ensure_ascii=False) for r in rows) + "\n]\n"
        (TEXT / f"{key}.info.json").write_text(text)
        print(f"{key}: {len(rows)} rows")


if __name__ == "__main__":
    main()
