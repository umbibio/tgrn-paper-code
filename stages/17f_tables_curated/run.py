"""Stage 17f: three supplementary tables from hand-curated and external inputs.

Writes outputs/17f_tables_curated/<key>.xlsx and one TSV for the data sheet of each table:

  software_versions      the software, versions and references of the analyses. Source: the table of the
                         manuscript (data/curated/software_versions.current.tsv), with the hand edits of
                         decisions/sv_*.tsv
  pf_stage_markers       the P. falciparum stage markers of the sc-type stage labels. Source: the external
                         marker list of the Malaria Cell Atlas (data/curated/sctype_pfal_stage_markers_mca.csv)
  sequencing_accessions  one row for each sequencing run, with its accessions and the tables that use it.
                         Sources: the SRA accession list (data/sra/), the decisions/seq_*.tsv files and the
                         TSV files of the other tables of this repository (outputs of stages 11 and 17a to 17f)

There is no upstream analysis of the first two tables in this repository. The stage assembles the
workbooks from the fixed inputs. The Info text comes from text/ (sequencing_accessions has no Info sheet).

Run: uv run python stages/17f_tables_curated/run.py [--key KEY ...]
"""
from __future__ import annotations

import argparse
import csv
import datetime
import io
import re
import zipfile
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
import xlsxwriter
from openpyxl.writer.excel import ExcelWriter

from tgrn_paper.supp_table import InfoStyle, Sheet, read_info, tsv_value, write_tsvs, write_xlsx

ROOT = Path(__file__).resolve().parents[2]
STAGE = Path(__file__).resolve().parent
TEXT = STAGE / "text"
DECISIONS = STAGE / "decisions"
OUTPUTS = ROOT / "outputs"
OUT = OUTPUTS / "17f_tables_curated"
DATA = ROOT / "data"
SOFTWARE = DATA / "curated" / "software_versions.current.tsv"
MARKERS = DATA / "curated" / "sctype_pfal_stage_markers_mca.csv"
SRA = DATA / "sra" / "sra_accessions_PRJNA1573244.tsv"
BIOPROJECT = "PRJNA1573244"
KEYS = ["software_versions", "pf_stage_markers", "sequencing_accessions"]

# ---------------------------------------------------------------- layout of the published workbooks
CREATED = {
    "software_versions": datetime.datetime(2026, 10, 28, 14, 49, 48),
    "pf_stage_markers": datetime.datetime(2026, 10, 28, 21, 42, 16),
    "sequencing_accessions": datetime.datetime(2026, 12, 18, 12, 53, 24),
}
#: software_versions was saved again by openpyxl after the edits of 2026-10-28: the time of that save
#: (UTC, in docProps/core.xml), the time of the zip members (local time) and the creator field.
SV_SAVED = datetime.datetime(2026, 10, 28, 23, 24, 5)
SV_ZIP_TIME = (2026, 10, 28, 19, 24, 4)
SV_CREATOR = "openpyxl"
STYLE = {
    "software_versions": InfoStyle(header="bold", wrap_all=True, plain_name_columns=True),
    "pf_stage_markers": InfoStyle(plain_name_columns=True, title_height=48),
}
WIDTHS = {
    "software_versions": [60.7, 34, 40, 34],
    "pf_stage_markers": [24, 18] + [12] * 16,
}


def read_tsv(path: Path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader((ln for ln in f if not ln.startswith("#")), delimiter="\t"))


# ---------------------------------------------------------------- software_versions
def reference_text(cell: str, keys: list[dict]) -> str:
    """The Reference cell with each citation key of the manuscript written as decisions/sv_reference_keys.tsv
    says: "[@pmid:1; @key]; this study" becomes "PMID 1, <published form of key>, this study"."""
    parts = [p.strip() for p in cell.replace("[", "").replace("]", "").split(";")]
    out = []
    for p in parts:
        if not p.startswith("@"):
            out.append(p)
            continue
        key = p[1:]
        for k in keys:
            if (k["match"] == "prefix" and key.startswith(k["key"])) or (k["match"] == "key" and key == k["key"]):
                out.append(k["published"].format(key[len(k["key"]):]) if k["match"] == "prefix" else k["published"])
                break
        else:
            raise ValueError(f"software_versions: citation key @{key} is not in sv_reference_keys.tsv")
    return ", ".join(out)


def software_versions() -> tuple[list[Sheet], dict]:
    with open(SOFTWARE, newline="", encoding="utf-8") as f:
        rows = list(csv.reader(f, delimiter="\t"))
    header, rows = rows[0], rows[1:]
    if header != ["Environment and steps", "Tool", "Version", "Reference"] or any(len(r) != 4 for r in rows):
        raise ValueError(f"{SOFTWARE.name}: not the four columns of the manuscript table")
    col = {c: j for j, c in enumerate(header)}

    # Hand edits of single cells (author statements and filled versions of 2026-10-28).
    for e in read_tsv(DECISIONS / "sv_cell_edits.tsv"):
        r = rows[int(e["row"]) - 2]                       # row 1 is the header row
        if r[col["Tool"]] != e["tool"] or r[col[e["column"]]] != e["source"]:
            raise ValueError(f"sv_cell_edits.tsv row {e['row']}: the source has {r[col['Tool']]!r}, "
                             f"{r[col[e['column']]]!r}, not {e['tool']!r}, {e['source']!r}")
        r[col[e["column"]]] = e["published"]
    # Text replacements in a whole column (figure keys and section numbers).
    for e in read_tsv(DECISIONS / "sv_text_replacements.tsv"):
        j = col[e["column"]]
        if not any(e["find"] in r[j] for r in rows):
            raise ValueError(f"sv_text_replacements.tsv: {e['find']!r} is not in the column {e['column']}")
        for r in rows:
            r[j] = r[j].replace(e["find"], e["replace"])
    # Citation keys to PMID, DOI or URL.
    keys = read_tsv(DECISIONS / "sv_reference_keys.tsv")
    for r in rows:
        r[col["Reference"]] = reference_text(r[col["Reference"]], keys)

    frame = pd.DataFrame([[v if v != "" else None for v in r] for r in rows], columns=header, dtype=object)
    return [Sheet("Data", frame, WIDTHS["software_versions"])], {}


# ---------------------------------------------------------------- pf_stage_markers
#: Powers of ten 1e0 to 1e308, as in precise_xstrtod of pandas.
_E = [float(f"1e{i}") for i in range(309)]


def precise_xstrtod(s: str) -> float:
    """A decimal number of a CSV file, read as the "high" float parser of pandas up to 3.0 reads it
    (precise_xstrtod of pandas/_libs/src/parser/tokenizer.c, the default of read_csv). It keeps at most 17
    digits, the leading zero included, then scales by a power of ten. The result can differ from the
    nearest double by one unit in the last place. The published table was read with this parser. Since
    pandas 3.1, read_csv reads the nearest double. Ported from pandas (BSD 3-Clause, see LICENSE-pandas).
    """
    p, n = 0, len(s)
    negative = p < n and s[p] == "-"
    if p < n and s[p] in "+-":
        p += 1
    number, exponent, num_digits, num_decimals, max_digits = 0.0, 0, 0, 0, 17
    while p < n and s[p].isdigit():
        if num_digits < max_digits:
            number = number * 10.0 + (ord(s[p]) - 48)
            num_digits += 1
        else:
            exponent += 1
        p += 1
    if p < n and s[p] == ".":
        p += 1
        while num_digits < max_digits and p < n and s[p].isdigit():
            number = number * 10.0 + (ord(s[p]) - 48)
            p, num_digits, num_decimals = p + 1, num_digits + 1, num_decimals + 1
        if num_digits >= max_digits:            # the extra decimal digits are dropped
            while p < n and s[p].isdigit():
                p += 1
        exponent -= num_decimals
    if num_digits == 0:
        raise ValueError(f"not a number: {s!r}")
    if negative:
        number = -number
    if p < n and s[p] in "eE":
        p += 1
        negative_exp = p < n and s[p] == "-"
        if p < n and s[p] in "+-":
            p += 1
        e = 0
        while p < n and s[p].isdigit():
            e = e * 10 + (ord(s[p]) - 48)
            p += 1
        exponent += -e if negative_exp else e
    if p != n or exponent > 308:
        raise ValueError(f"not a number in range: {s!r}")
    if exponent > 0:
        return number * _E[exponent]
    if exponent < -308:
        return 0.0 if exponent < -616 else number / _E[-308 - exponent] / _E[308]
    return number / _E[-exponent]


def significant16(v: float) -> float:
    """16 significant digits: the precision of the numbers in the published workbook."""
    return float(f"{v:.16g}")


def pf_stage_markers() -> tuple[list[Sheet], dict]:
    with open(MARKERS, newline="", encoding="utf-8") as f:
        src = pd.DataFrame(list(csv.DictReader(f)), dtype=object)
    cols = read_tsv(DECISIONS / "pf_columns.tsv")
    if list(src.columns) != [c["field"] for c in cols]:
        raise ValueError(f"{MARKERS.name}: the columns are not those of pf_columns.tsv")
    out = {}
    for c in cols:
        v = src[c["field"]]
        if c["round"] == "16g":
            v = v.map(lambda x: significant16(precise_xstrtod(x)))
        elif c["round"] == "int":
            x = v.map(precise_xstrtod)
            if not (x == x.round()).all():
                raise ValueError(f"{MARKERS.name}: {c['field']} has values that are not whole numbers")
            v = x.astype(np.int64)
        elif c["round"]:
            raise ValueError(f"pf_columns.tsv: unknown rounding {c['round']!r}")
        out[c["column"]] = v
    t = pd.DataFrame(out)
    order = {r["stage"]: i for i, r in enumerate(read_tsv(DECISIONS / "pf_stages.tsv"))}
    if set(t["Stage"]) != set(order):
        raise ValueError(f"{MARKERS.name}: the stages are not those of pf_stages.tsv")
    # By stage, then positive before negative markers, then adjusted P. Ties keep the order of the source.
    t = t.assign(_stage=t["Stage"].map(order), _sign=-t["Marker sign"], _q=src["adj.P.Val"].map(precise_xstrtod))
    t = t.sort_values(["_stage", "_sign", "_q"], kind="stable").drop(columns=["_stage", "_sign", "_q"])
    return [Sheet("Data", t.reset_index(drop=True), WIDTHS["pf_stage_markers"])], {}


# ---------------------------------------------------------------- sequencing_accessions
SEQ_COLUMNS = ["Assay", "Organism", "Line", "Condition", "CUT&RUN target", "SRA library_ID", "Lab name",
               "SRA run", "BioSample", "BioProject", "Tables"]


def tokens(paths: list[Path]) -> tuple[set[str], set[str]]:
    """The tokens of all lines of the TSV files, and the tokens of the header and data rows only. A token
    is a part of a line split at tabs, commas, semicolons, spaces and parentheses, as in the builder of the
    table (build_seq_acc.py). The builder read all lines, the # lines of the Info text included."""
    every, data = set(), set()
    for p in paths:
        with open(p, encoding="utf-8") as f:
            for line in f:
                parts = {t.strip(".:'\"") for t in re.split(r"[\t,;\s()]+", line)}
                every |= parts
                if not line.startswith("#"):
                    data |= parts
    return every, data


def stage_table(stage: str, name: str) -> list[dict]:
    path = OUTPUTS / stage / name
    if not path.is_file():
        raise SystemExit(f"{path.relative_to(ROOT)} is missing: run stage {stage} first")
    return read_tsv(path)


def describe(lib: str, rules: list[dict]) -> dict:
    for r in rules:
        m = re.fullmatch(r["pattern"], lib)
        if m:
            fill = lambda s: re.sub(r"\{(\d)\}", lambda g: m.group(int(g.group(1))), s)
            return {f: fill(r[f]) for f in ("assay", "organism", "line", "condition", "target")}
    raise ValueError(f"sequencing_accessions: no rule of seq_library_rules.tsv for the library {lib}")


def group(r: dict) -> int:
    """The row groups of the published table: wild-type scRNA-seq, knockdown scRNA-seq, CUT&RUN of the
    factors, IgG controls, reciprocal CUT&RUN (2 h IAA), scATAC-seq and multiome, P. falciparum."""
    if r["organism"] == "P. falciparum":
        return 6
    if r["assay"] == "scRNA-seq":
        return 0 if "wild" in r["line"] else 1
    if r["assay"] == "CUT&RUN":
        if "IgG" in r["target"]:
            return 3
        return 4 if r["condition"] == "2 h IAA" else 2
    return 5


def sequencing_accessions() -> tuple[list[Sheet], dict]:
    sra = read_tsv(SRA)
    runs = [dict(lib=r["library_ID"], srr=r["SRR"], bs=r["BioSample"], bp=BIOPROJECT) for r in sra]
    reused = read_tsv(DECISIONS / "seq_reused_runs.tsv")
    for r in reused:
        runs.append(dict(lib="", srr=r["srr"], bs="", bp=r["bioproject"], lab=r["lab_name"],
                         **{f: r[f] for f in ("assay", "organism", "line", "condition", "target")}))

    # Lab names: the network libraries (cutrun_samples), the scRNA-seq libraries (scrna_qc_summary) and the
    # two tag-matched IgG controls (decisions).
    lab = {r["Library"]: r["Lab name"] for r in stage_table("17b_tables_cutrun", "cutrun_samples.tsv")}
    lab |= {r["SRA library_ID"]: r["Library"] for r in stage_table("17c_tables_scrna", "scrna_qc_summary.tsv")
            if r["SRA library_ID"]}
    names_17b = {(r["library"], r["lab_name"])
                 for r in read_tsv(ROOT / "stages/17b_tables_cutrun/decisions/library_names.tsv")}
    for r in read_tsv(DECISIONS / "seq_lab_names.tsv"):
        if (r["library_ID"], r["lab_name"]) not in names_17b:
            raise ValueError(f"seq_lab_names.tsv: {r['library_ID']} is not {r['lab_name']} in stage 17b")
        lab[r["library_ID"]] = r["lab_name"]
    rules = read_tsv(DECISIONS / "seq_library_rules.tsv")
    for r in runs:
        r.setdefault("lab", lab.get(r["lib"], ""))
        if "assay" not in r:
            r |= describe(r["lib"], rules)

    # Tables: a token match in the TSV files of each table of the repository (all lines, as the builder read
    # them), and the links of the decisions.
    numbers = {r["key"]: r["number"] for r in read_tsv(DECISIONS / "table_numbers.tsv")}
    toks, info_only = {}, []
    for t in read_tsv(DECISIONS / "seq_scanned_tables.tsv"):
        paths = [OUTPUTS / t["stage"] / f for f in t["files"].split(",")]
        for p in paths:
            if not p.is_file():
                raise SystemExit(f"{p.relative_to(ROOT)} is missing: run stage {t['stage']} first")
        toks[t["key"]] = tokens(paths)
    for r in runs:
        ids = [x for x in (r["lib"], r["lab"], r["srr"]) if x]
        r["tables"] = {k for k, (every, _) in toks.items() if any(x in every for x in ids)}
        info_only += [(r["lib"] or r["lab"], k) for k in sorted(r["tables"])
                      if not any(x in toks[k][1] for x in ids)]
    libs = {r["lib"] for r in runs}
    for m in read_tsv(DECISIONS / "seq_manual_links.tsv"):
        if m["library_ID"] not in libs:
            raise ValueError(f"seq_manual_links.tsv: {m['library_ID']} is not a library of the SRA list")
        next(r for r in runs if r["lib"] == m["library_ID"])["tables"].add(m["key"])
    missing = sorted({k for r in runs for k in r["tables"]} - set(numbers))
    if missing:
        raise ValueError(f"table_numbers.tsv has no number for {missing}")

    runs.sort(key=lambda r: (group(r), r["lib"] or r["lab"]))
    rows = []
    for r in runs:
        tables = ", ".join(numbers[k] for k in sorted(r["tables"], key=lambda k: int(numbers[k][1:])))
        rows.append([r["assay"], r["organism"], r["line"], r["condition"], r["target"], r["lib"], r["lab"],
                     r["srr"], r["bs"], r["bp"], tables])
    frame = pd.DataFrame(rows, columns=SEQ_COLUMNS, dtype=object)
    for lib, k in info_only:
        print(f"  note: {lib} is linked to {k} only by the Info text of {k}, not by its data rows", flush=True)
    facts = dict(n_sra=len(sra), n_reused=len(reused), sra=sra)
    return [Sheet("Data", frame, [])], facts


# ---------------------------------------------------------------- checks of the Info text and the sources
REFERENCE_PART = re.compile(r"PMID \d+|DOI 10\.\S+|https://\S+|this study")


def check_claims(key: str, sheets: list[Sheet], facts: dict) -> None:
    """Stop if the data no longer agree with the statements of the Info text (or, for the table without an
    Info sheet, of its notes)."""
    t = sheets[0].frame
    bad = []
    if key == "software_versions":
        if t.iloc[0]["Environment and steps"] is None:
            bad.append("the first row has no environment (a blank cell continues the group above)")
        placeholders = [v for c in ("Version", "Reference") for v in t[c].dropna() if "[" in v or "@" in v]
        if placeholders:
            bad.append(f"placeholders or citation keys remain: {placeholders[:3]}")
        parts = [p for v in t["Reference"].dropna() for p in v.split(", ")]
        if not all(REFERENCE_PART.fullmatch(p) for p in parts):
            bad.append("a Reference is not a PMID, a DOI, a URL or this study: "
                       f"{[p for p in parts if not REFERENCE_PART.fullmatch(p)][:3]}")
        if t["Tool"].isna().any() or t["Version"].isna().any():
            bad.append("a row has no tool or no version")
    if key == "pf_stage_markers":
        if t["Gene ID"].nunique() != 1371:
            bad.append("the table does not have 1,371 distinct genes")
        if not (t["Adj. P"] < 0.05).all() or not (t["logFC"].abs() > 1.9).all():
            bad.append("a marker has Adj. P of 0.05 or more, or absolute logFC of 1.9 or less")
        pos = t["Marker sign"] == 1
        if not ((t.loc[pos, "Detected (cnd)"] >= 0.10).all() and (t.loc[~pos, "Detected (ref)"] >= 0.10).all()):
            bad.append("a marker has a detection below 0.10 in the group where it is higher")
        if not (np.sign(t["logFC"]) == t["Marker sign"]).all() or set(t["Marker sign"]) != {1, -1}:
            bad.append("Marker sign is not the sign of logFC")
        for g in ("cnd", "ref"):
            if not np.allclose(t[f"Mean ({g})"], t[f"UMIs ({g})"] / t[f"Cells ({g})"], rtol=1e-12, atol=0):
                bad.append(f"Mean ({g}) is not UMIs ({g}) divided by Cells ({g})")
        if not t["Gene ID"].str.match(r"PF3D7_|Pf3D7lncRNA|TCONS_").all():
            bad.append("a Gene ID is not a PF3D7, Pf3D7lncRNA or TCONS identifier")
    if key == "sequencing_accessions":
        if len(t) != facts["n_sra"] + facts["n_reused"] or t["SRA run"].nunique() != len(t):
            bad.append("the rows are not one for each run of the SRA list and each reused run")
        got = t[t["BioProject"] == BIOPROJECT][["SRA library_ID", "SRA run", "BioSample"]]
        want = {(r["library_ID"], r["SRR"], r["BioSample"]) for r in facts["sra"]}
        if set(map(tuple, got.to_numpy())) != want:
            bad.append("the PRJNA1573244 rows are not those of the SRA list")
        if (t["Tables"] == "").sum() != 5:
            bad.append("the number of runs that no table uses is not 5")
    if bad:
        raise ValueError(f"{key}: the data do not agree with the text of the table: {bad}")


# ---------------------------------------------------------------- writers
def write_software_versions(path: Path, info: list[list], sheets: list[Sheet]) -> None:
    """The published workbook was written by xlsxwriter, then saved again by openpyxl 3.1.5 after the edits
    of 2026-10-28. The stage writes it in the same two steps, with the times of the published file."""
    first = io.BytesIO()
    write_xlsx(first, info, sheets, CREATED["software_versions"], STYLE["software_versions"])
    wb = openpyxl.load_workbook(io.BytesIO(first.getvalue()))
    wb.properties.creator = SV_CREATOR
    wb.properties.modified = SV_SAVED
    for _ in wb["Info"].iter_rows():   # the edit read every Info cell, which gave the blank rows an element
        pass
    second = io.BytesIO()
    ExcelWriter(wb, zipfile.ZipFile(second, "w", zipfile.ZIP_DEFLATED, allowZip64=True)).save()
    with zipfile.ZipFile(second) as src, zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED, allowZip64=True) as dst:
        for zi in src.infolist():
            member = zipfile.ZipInfo(zi.filename, date_time=SV_ZIP_TIME)
            member.compress_type, member.external_attr = zi.compress_type, zi.external_attr
            member.create_system = zi.create_system
            dst.writestr(member, src.read(zi))


def write_data_only(path: Path, sheet: Sheet, created: datetime.datetime) -> None:
    """A workbook with one data sheet and no Info sheet, in the layout of build_seq_acc.py: a bold, frozen
    header row, every cell as text, no column widths and no autofilter."""
    wb = xlsxwriter.Workbook(path)
    wb.set_properties({"created": created})
    ws = wb.add_worksheet(sheet.name)
    bold = wb.add_format({"bold": True})
    for j, h in enumerate(sheet.frame.columns):
        ws.write_string(0, j, h, bold)
    for i, row in enumerate(sheet.frame.itertuples(index=False), start=1):
        for j, v in enumerate(row):
            ws.write_string(i, j, v)
    ws.freeze_panes(1, 0)
    wb.close()


def write_plain_tsv(path: Path, sheet: Sheet) -> None:
    lines = ["\t".join(sheet.frame.columns)]
    lines += ["\t".join(tsv_value(v) for v in row) for row in sheet.frame.itertuples(index=False)]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


# ---------------------------------------------------------------- main
BUILDERS = {"software_versions": software_versions, "pf_stage_markers": pf_stage_markers,
            "sequencing_accessions": sequencing_accessions}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--key", action="append", choices=KEYS, help="make only this table (repeatable)")
    keys = ap.parse_args().key or KEYS
    OUT.mkdir(parents=True, exist_ok=True)
    for key in KEYS:                    # in this order: sequencing_accessions reads the TSV of the other two
        if key not in keys:
            continue
        sheets, facts = BUILDERS[key]()
        check_claims(key, sheets, facts)
        if key == "sequencing_accessions":
            write_data_only(OUT / f"{key}.xlsx", sheets[0], CREATED[key])
            write_plain_tsv(OUT / f"{key}.tsv", sheets[0])
            tsvs = [f"{key}.tsv"]
        else:
            info = read_info(TEXT / f"{key}.info.json")
            if key == "software_versions":
                write_software_versions(OUT / f"{key}.xlsx", info, sheets)
            else:
                write_xlsx(OUT / f"{key}.xlsx", info, sheets, CREATED[key], STYLE[key])
            tsvs = write_tsvs(OUT, key, info, sheets)
        size = ", ".join(f"{s.name} {len(s.frame)} x {len(s.frame.columns)}" for s in sheets)
        print(f"{key}: {size}; wrote {key}.xlsx, {', '.join(tsvs)}", flush=True)


if __name__ == "__main__":
    main()
