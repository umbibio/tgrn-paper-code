"""Write a supplementary table as an xlsx workbook and as TSV files.

The workbook has the sheet Info first, then the data sheets. The Info sheet comes verbatim from a
JSON file: a list of rows, each a list of three cells (Sheet, Rows or Column, Description or
Definition), with null for an empty cell. Its layout is:

    title
    (empty)
    Sheet | Rows | Description         one row for each data sheet
    (empty)
    Sheet | Column | Definition        one row for each column of each data sheet
    (empty)
    Notes                              optional, then one row for each note. The first note can
                                       also be in column C of the Notes row

Each data sheet has a bold, frozen header row and an autofilter. Empty cells (None or NaN) are not
written. The TSV of a data sheet starts with the Info text of that sheet as "#" comment lines.

write_xlsx_info_first writes the layout of the CUT&RUN tables. It fills the Info sheet first, with
other Info widths and formats, and the widths of the data columns come from auto_widths.
"""
from __future__ import annotations

import datetime
import json
import math
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd
import xlsxwriter

INFO_WIDTHS = [18, 28, 100]


@dataclass
class Sheet:
    name: str
    frame: pd.DataFrame
    widths: list[float]
    #: Number format of a column, for example {"Center (h)": "0.00"}
    formats: dict[str, str] = field(default_factory=dict)


@dataclass
class InfoStyle:
    #: "head": the title and header rows of Info are bold and aligned to the top.
    #: "bold": they are bold only, with the same format as the header of the data sheets.
    #: "wrap": the title is bold only. The header rows are bold, aligned to the top and wrap
    #: (annotator_calls).
    header: str = "head"
    #: The column names in Info column B wrap.
    wrap_names: bool = False
    #: Fill the Info sheet before the data sheets (the scRNA tables of the SRA revision). The order
    #: of filling sets the format indices in the workbook.
    info_first: bool = False
    #: Every cell of Info that is not a title or header cell wraps (budding_gene_set).
    wrap_all: bool = False
    #: Info columns A and B have no column format (community_hyperlopit).
    plain_name_columns: bool = False
    #: Number format of the row numbers in the sheet rows of Info, for example "#,##0"
    #: (annotator_calls). None: the format of the other cells.
    rows_format: str | None = None
    #: Height of the title row. The title is then merged across columns A to C, bold, aligned to the
    #: top and wraps (pf_stage_markers). None: the title is in A1 only, in a row of default height.
    title_height: float | None = None


def read_info(path: Path) -> list[list]:
    rows = json.loads(Path(path).read_text())
    if not all(isinstance(r, list) and len(r) == 3 for r in rows):
        raise ValueError(f"{path}: each Info row must be a list of three cells")
    return rows


def _blocks(info: list[list]) -> tuple[list[list], list[list], list[list]]:
    """The sheet rows, the column rows and the note rows of Info."""
    sheets, columns, notes, block = [], [], [], None
    for row in info[1:]:
        a = row[0]
        if row == [None, None, None]:
            continue
        if a == "Sheet":
            block = sheets if row[1] == "Rows" else columns
        elif a == "Notes" and row[1] is None:
            block = notes          # the first note is on this row (column C) or on the next rows
            if row[2] is not None:
                notes.append(row)
        elif block is None:
            raise ValueError(f"Info row outside a block: {row}")
        else:
            block.append(row)
    return sheets, columns, notes


def check_info(info: list[list], sheets: list[Sheet]) -> None:
    """The Info text must describe the data: sheet names, row numbers and column names."""
    sheet_rows, column_rows, _ = _blocks(info)
    got = [[s.name, len(s.frame)] for s in sheets]
    ref = [r[:2] for r in sheet_rows]
    if got != ref:
        raise ValueError(f"Info lists the sheets and rows {ref}, the data has {got}")
    got = [[s.name, c] for s in sheets for c in s.frame.columns]
    ref = [r[:2] for r in column_rows]
    if got != ref:
        raise ValueError(f"Info lists the columns {ref}, the data has {got}")


def _empty(v) -> bool:
    return v is None or (isinstance(v, float) and math.isnan(v)) or v is pd.NA


def _plain(v):
    return v.item() if isinstance(v, np.generic) else v


def _write_cell(ws, i: int, j: int, v, fmt) -> None:
    v = _plain(v)
    if _empty(v):
        return
    if isinstance(v, bool):
        raise TypeError(f"boolean cell at row {i + 1}, column {j + 1}: write yes or no")
    if isinstance(v, (int, float)):
        ws.write_number(i, j, v, fmt)
    else:
        ws.write_string(i, j, str(v), fmt)


def write_xlsx(path: Path, info: list[list], sheets: list[Sheet], created: datetime.datetime,
               style: InfoStyle = InfoStyle()) -> None:
    """Write the workbook. By default the data sheets are filled before Info. With style.info_first,
    Info is filled first. The order gives the format indices of the published workbooks."""
    check_info(info, sheets)
    wb = xlsxwriter.Workbook(path, {"constant_memory": True})
    wb.set_properties({"created": created})
    bold = wb.add_format({"bold": True})
    numfmt: dict[str, object] = {}

    info_ws = wb.add_worksheet("Info")
    data_ws = [wb.add_worksheet(s.name) for s in sheets]

    def fill_data() -> None:
        for s, ws in zip(sheets, data_ws):
            for j, w in enumerate(s.widths):
                ws.set_column(j, j, w)
            ws.freeze_panes(1, 0)
            ws.autofilter(0, 0, len(s.frame), len(s.frame.columns) - 1)
            for j, c in enumerate(s.frame.columns):
                ws.write_string(0, j, c, bold)
            fmts = []
            for c in s.frame.columns:
                f = s.formats.get(c)
                fmts.append(None if f is None else numfmt.setdefault(f, wb.add_format({"num_format": f})))
            for i, row in enumerate(s.frame.itertuples(index=False), start=1):
                for j, v in enumerate(row):
                    _write_cell(ws, i, j, v, fmts[j])

    def fill_info() -> None:
        if style.header == "bold":
            head = bold
        elif style.header == "wrap":
            head = wb.add_format({"bold": True, "valign": "top", "text_wrap": True})
        else:
            head = wb.add_format({"bold": True, "valign": "top"})
        title = bold if style.header == "wrap" else head
        if style.title_height is not None:
            title = wb.add_format({"bold": True, "valign": "top", "text_wrap": True})
        top = wb.add_format({"valign": "top"})
        wrap = wb.add_format({"valign": "top", "text_wrap": True})
        rows_fmt = None
        if style.rows_format is not None:
            props = {"num_format": style.rows_format, "valign": "top"}
            rows_fmt = wb.add_format(props | ({"text_wrap": True} if style.wrap_all else {}))
        for j, w in enumerate(INFO_WIDTHS):
            info_ws.set_column(j, j, w, wrap if j == 2 else (None if style.plain_name_columns else top))
        for i, row in enumerate(info):
            a, b, _ = row
            if i == 0 and style.title_height is not None:
                if row[1:] != [None, None]:
                    raise ValueError("a merged title must be in column A only")
                info_ws.set_row(0, style.title_height)
                info_ws.merge_range(0, 0, 0, 2, a, title)
                continue
            if i == 0:
                fmts = [title] * 3
            elif a == "Sheet" or (a == "Notes" and row[1:] == [None, None]):
                fmts = [head] * 3
            elif style.wrap_all:
                fmts = [wrap] * 3
            else:
                fmt_b = wrap if (style.wrap_names and isinstance(b, str)) else top
                fmts = [top, fmt_b, wrap]
            if a == "Notes" and b is None:
                fmts[0] = head         # the label Notes is a header, also when its first note is in column C
            if rows_fmt is not None and isinstance(b, (int, float)) and not isinstance(b, bool):
                fmts[1] = rows_fmt     # the row number of a data sheet
            for j, v in enumerate(row):
                _write_cell(info_ws, i, j, v, fmts[j])

    for fill in ((fill_info, fill_data) if style.info_first else (fill_data, fill_info)):
        fill()
    wb.close()


def tsv_value(v) -> str:
    """A cell as text: empty for a missing value, whole numbers without a decimal point. A text with a
    double quote, a tab or a line break is quoted as the csv module quotes it (software_versions)."""
    v = _plain(v)
    if _empty(v):
        return ""
    if isinstance(v, float):
        return str(int(v)) if v.is_integer() else repr(v)
    s = str(v)
    if any(c in s for c in '"\t\n\r'):
        return '"' + s.replace('"', '""') + '"'
    return s


def tsv_names(key: str, sheets: list[Sheet]) -> list[str]:
    """<key>.tsv for one data sheet, else <key>_<sheet>.tsv for each sheet."""
    if len(sheets) == 1:
        return [f"{key}.tsv"]
    return [f"{key}_{s.name.lower().replace(' ', '_')}.tsv" for s in sheets]


def write_tsvs(out_dir: Path, key: str, info: list[list], sheets: list[Sheet]) -> list[str]:
    """One TSV for each data sheet. Notes with their text in column C are copied."""
    check_info(info, sheets)
    sheet_rows, column_rows, note_rows = _blocks(info)
    names = tsv_names(key, sheets)
    notes = [r[2] for r in note_rows if r[2] is not None]
    for s, (_, _, description), name in zip(sheets, sheet_rows, names):
        lines = [f"# {info[0][0]}", "#", f"# Table: {description}", f"# Rows: {len(s.frame)}", "# Columns:"]
        lines += [f"#   {c}: {d}" for sheet, c, d in column_rows if sheet == s.name]
        if notes:
            lines += ["# Notes:"] + [f"#   {t}" for t in notes]
        if len(sheets) > 1:
            lines.append("# Companion files: " + ", ".join(n for n in names if n != name))
        lines.append("\t".join(s.frame.columns))
        lines += ["\t".join(tsv_value(v) for v in row) for row in s.frame.itertuples(index=False)]
        (out_dir / name).write_text("\n".join(lines) + "\n", encoding="utf-8")
    return names


# ---------------------------------------------------------------- layout of the CUT&RUN tables
#: Info column widths of the CUT&RUN tables.
INFO_WIDTHS_CUTRUN = [18.7, 28.7, 100.7]


def auto_widths(frame: pd.DataFrame) -> list[float]:
    """Width of each column: the longest text in the column, header included, plus 2. At least 8.7
    and at most 62. A missing value counts as the text "None"."""
    out = []
    for c in frame.columns:
        n = max([len(str(c))] + [len(str(None if _empty(v) else _plain(v))) for v in frame[c]])
        out.append(min(max(n + 2, 8.7), 62))
    return out


def write_xlsx_info_first(path: Path, info: list[list], sheet: Sheet, created: datetime.datetime) -> None:
    """Write a workbook with the sheet Info and one data sheet, in the layout of the CUT&RUN tables.

    The Info sheet is filled first. Its title is bold. The rows "Sheet" and the cell "Notes" are bold
    and aligned to the top. Column C wraps. The data sheet has a bold, frozen header row and an
    autofilter. A number format of sheet.formats applies only to numbers. Empty cells (None, NaN or
    an empty string) are not written."""
    check_info(info, [sheet])
    wb = xlsxwriter.Workbook(path, {"constant_memory": True})
    wb.set_properties({"created": created})
    bold = wb.add_format({"bold": True})
    boldtop = wb.add_format({"bold": True, "valign": "top"})
    wrap = wb.add_format({"text_wrap": True, "valign": "top"})
    top = wb.add_format({"valign": "top"})
    wi = wb.add_worksheet("Info")
    wd = wb.add_worksheet(sheet.name)
    for j, w in enumerate(INFO_WIDTHS_CUTRUN):
        wi.set_column(j, j, w)
    for i, row in enumerate(info):
        if i == 0:
            _write_cell(wi, i, 0, row[0], bold)
            continue
        for j, v in enumerate(row):
            if row[0] == "Sheet" or (row[0] == "Notes" and j == 0):
                fmt = boldtop
            else:
                fmt = wrap if j == 2 else top
            _write_cell(wi, i, j, v, fmt)

    frame = sheet.frame
    wd.freeze_panes(1, 0)
    for j, (c, w) in enumerate(zip(frame.columns, sheet.widths)):
        wd.set_column(j, j, w)
        wd.write_string(0, j, c, bold)
    fmts = {c: wb.add_format({"num_format": f}) for c, f in sheet.formats.items()}
    for i, row in enumerate(frame.itertuples(index=False), start=1):
        for j, (c, v) in enumerate(zip(frame.columns, row)):
            v = _plain(v)
            if isinstance(v, str) and v == "":
                continue
            fmt = fmts.get(c) if isinstance(v, (int, float)) and not isinstance(v, bool) else None
            _write_cell(wd, i, j, v, fmt)
    wd.autofilter(0, 0, len(frame), len(frame.columns) - 1)
    wb.close()
