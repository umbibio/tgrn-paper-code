"""Stage 17b: the three CUT&RUN library tables from the processed CUT&RUN QC files.

Writes outputs/17b_tables_cutrun/<key>.xlsx and <key>.tsv:

  cutrun_samples          the 21 selected libraries of the network, with SRA accessions and QC
  cutrun_not_selected     the 22 library pairs not selected, compared with the selected library
  cutrun_selection_check  the candidate libraries of each factor at q 0.05 and 0.075

Reads data/cnr/ (peak-calling QC, metadata, network map, FASTQ header listing, FastQC reports) and
data/sra/. The hand decisions come from decisions/ and the Info text from text/.

Run: uv run python stages/17b_tables_cutrun/run.py [--key KEY ...]
"""
from __future__ import annotations

import argparse
import csv
import datetime
import os
import re
import shutil
import zipfile
from pathlib import Path

import openpyxl
import pandas as pd
from openpyxl.writer.excel import ExcelWriter

from tgrn_paper.supp_table import Sheet, auto_widths, read_info, write_tsvs, write_xlsx_info_first

ROOT = Path(__file__).resolve().parents[2]
STAGE = Path(__file__).resolve().parent
TEXT = STAGE / "text"
DECISIONS = STAGE / "decisions"
OUT = ROOT / "outputs" / "17b_tables_cutrun"
CNR = ROOT / "data" / "cnr"
QC_DIR = CNR / "qc"
FASTQC = CNR / "fastqc"
METADATA = CNR / "all_PRJ_MJ_lab_metadata.tsv"
NETWORK_MAP = CNR / "selected_CnR_PeakFiles_2026-08-11_nodups_q0.125_fe1.0.csv"
INSTRUMENTS = CNR / "instrument_info.txt"
SRA = ROOT / "data" / "sra" / "sra_accessions_PRJNA1573244.tsv"
KEYS = ["cutrun_samples", "cutrun_not_selected", "cutrun_selection_check"]

QS = ["0.025", "0.05", "0.075", "0.10", "0.125"]   # cutrun_samples: range of the peak numbers
QC_Q = "0.075"                                      # cutrun_samples and cutrun_not_selected: QC values
CHECK_QS = ["0.05", "0.075"]                        # cutrun_selection_check
CONTROL = "IgG_CnR"
SNR = "Target_Control_Density_SNR_Ratio"           # the SNR ratio: SNR of the treatment / SNR of the control

# Candidate set of a factor: the pre-filter of the network notebook. Pairs against IgG_CnR,
# narrowPeak, with none of these words in the library name. The target is the library name without
# -Myc, -V5 or -Ty and without the text from the first underscore, with these aliases.
EXCLUDE = ["mAID", "KD", "Extracellular", "CnT", "IgG", "positive"]
ALIAS = {"AP2III2": "AP2III-2", "AP2IX5": "AP2IX-5", "AP2IX7": "AP2IX-7", "AP2VIII7": "AP2VIII-7",
         "AP2VIIa6": "AP2VIIa-6", "AP2X7": "AP2X-7", "AP2XI4": "AP2XI-4", "AP2XI5": "AP2XI-5",
         "AP2XII2": "AP2XII-2", "AP2XII8": "AP2XII-8", "AP2XII9": "AP2XII-9", "MYBX": "Cdc5",
         "MYBY": "DMAP1", "HP1": "EPL1"}

# ---------------------------------------------------------------- layout of the published workbooks
CREATED = datetime.datetime(2026, 12, 5, 18, 39, 13)
#: cutrun_samples was last saved by openpyxl on 2026-12-07 (UTC time, and local time in the zip file).
SAMPLES_MODIFIED = datetime.datetime(2026, 12, 7, 19, 5, 39)
SAMPLES_ZIP_TIME = (2026, 12, 7, 14, 5, 38)
NUMFMT = {"FRiP": "0.0000", "Sel. FRiP": "0.0000", "Density SNR": "0.00", "SNR ratio": "0.000",
          "Sel. SNR ratio": "0.000"}
#: The widths of cutrun_samples were set before the control names in "Metadata controls" became the
#: SRA names. The longest value was then "IgG_CnR, AP2XI5-Ty-IgG1" (23 characters).
WIDTH_OVERRIDE = {"cutrun_samples": {"Metadata controls": 25}}


# ---------------------------------------------------------------- inputs
def read_tsv(path: Path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader((ln for ln in f if not ln.startswith("#")), delimiter="\t"))


def read_csv(path: Path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def qc_table(q: str) -> pd.DataFrame:
    d = pd.read_csv(QC_DIR / f"macs2_peaks_2026-08-11_nodups_q{q}_fe1.0_all_peak_calling_qc.csv")
    if d.duplicated(["Run", "Control", "Peak_Call_Type"]).any():
        raise ValueError(f"duplicate QC rows at q {q}")
    return d


def qc_row(d: pd.DataFrame, run: str, control: str) -> pd.Series:
    s = d[(d.Run == run) & (d.Control == control) & (d.Peak_Call_Type == "narrowPeak")]
    if len(s) != 1:
        raise ValueError(f"{len(s)} narrowPeak QC rows for {run} against {control}")
    return s.iloc[0]


def network() -> dict[str, tuple[str, str]]:
    """Factor -> (library, control) of the 21 network factors, in the order of the map."""
    out = {}
    for r in read_csv(NETWORK_MAP):
        m = re.fullmatch(r"(.*)_Vs_(.*)_peaks\.narrowPeak", r["peaks_file"])
        out[r["factor_name"]] = (m.group(1), m.group(2))
    if len(out) != 21 or any(c != CONTROL for _, c in out.values()):
        raise ValueError("the network map must have 21 factors, all against IgG_CnR")
    return out


def sra_accessions() -> dict[str, tuple[str, str]]:
    return {r["library_ID"]: (r["SRR"], r["BioSample"]) for r in read_tsv(SRA)}


def fastqc(run: str) -> dict:
    """Read pairs, read length and FASTQ name of a library, from the FastQC reports of R1 and R2."""
    r = {}
    for rd in ("R1", "R2"):
        d = FASTQC / run
        files = sorted(set(d.glob(f"*_{rd}_*fastqc_data.txt")) | set(d.glob(f"*_{rd}_fastqc_data.txt")))
        if len(files) != 1:
            raise FileNotFoundError(f"expected one FastQC report of {run} {rd} in {FASTQC / run}")
        lines = files[0].read_text().splitlines()
        get = lambda k: next(ln.split("\t", 1)[1] for ln in lines if ln.startswith(k + "\t"))
        r[rd] = dict(n=int(get("Total Sequences")), length=get("Sequence length"), fastq=get("Filename"))
    if r["R1"]["n"] != r["R2"]["n"] or r["R1"]["length"] != r["R2"]["length"]:
        raise ValueError(f"the FastQC reports of R1 and R2 of {run} differ in count or read length")
    return dict(pairs=r["R1"]["n"], length=r["R1"]["length"], fastq=[r["R1"]["fastq"], r["R2"]["fastq"]])


def instrument_model(instrument: str, flowcell: str) -> str:
    """Sequencer model from the instrument ID (VH: NextSeq 1000/2000, M: MiSeq or MiniSeq) and the
    flowcell format (000000000-XXXXX is a MiSeq-style flowcell)."""
    if instrument.startswith("VH"):
        return "NextSeq 1000/2000"
    if instrument.startswith("M"):
        return "MiSeq/MiniSeq (MiSeq-style flowcell)" if flowcell.startswith("000000000-") else "MiSeq/MiniSeq"
    return "unknown"


def fastq_headers() -> dict[str, dict]:
    """FASTQ file -> instrument, flowcell, read length and run number, from the FASTQ header listing."""
    lines = INSTRUMENTS.read_text().splitlines()
    out = {}
    for i, ln in enumerate(lines):
        m = re.match(r"^(\S+\.fastq\.gz)\s+(\S+)\s+(.+?)\s{2,}(\S+)\s+(\S+)\s+(\S+)$", ln)
        if not m:
            continue
        h = re.match(r"first header: @([^:]+):(\d+):([^:]+):(\d+):", lines[i + 1].strip())
        if h is None or h.group(1) != m.group(2) or h.group(3) != m.group(4):
            raise ValueError(f"{INSTRUMENTS.name}: header of {m.group(1)} does not agree")
        out[m.group(1)] = dict(instrument=m.group(2), flowcell=m.group(4), length=m.group(6), run_number=h.group(2))
    return out


def instruments(run: str, fq: dict, headers: dict) -> dict:
    """Instrument columns of a library. Its FASTQ files are the files named in its FastQC reports."""
    files = [headers[f] for f in fq["fastq"]]
    for f in fq["fastq"]:
        if re.sub(r"_S\d+_L001$", "", re.sub(r"_R[12](_001)?\.fastq\.gz$", "", f)) != run:
            raise ValueError(f"FASTQ file {f} does not have the name of {run}")
    join = lambda k: "; ".join(sorted({f[k] for f in files}))
    lengths = sorted({f["length"] for f in files})
    if len(lengths) != 1:
        raise ValueError(f"{run}: R1 and R2 read lengths differ")
    return dict(Instrument_ID=join("instrument"),
                Instrument_model_inferred="; ".join(sorted({instrument_model(f["instrument"], f["flowcell"])
                                                            for f in files})),
                Flowcell=join("flowcell"),
                Sequencing_run="; ".join(sorted({f"{f['instrument']}:{f['run_number']}" for f in files})),
                Read_length=lengths[0])


# ---------------------------------------------------------------- decisions
class Names:
    """Table names of the libraries: lab name -> SRA library_ID or prep-sheet name, and the relabel."""

    def __init__(self, sra: dict):
        self.rename = {r["lab_name"]: r["library"] for r in read_tsv(DECISIONS / "library_names.tsv")}
        relabel = read_tsv(DECISIONS / "relabel.tsv")
        self.factor = {r["lab_name"]: r["factor"] for r in relabel}
        for r in relabel:
            if r["lab_name"] in self.rename:
                raise ValueError(f"{r['lab_name']} is in library_names.tsv and in relabel.tsv")
            self.rename[r["lab_name"]] = r["library"]
        for r in read_tsv(DECISIONS / "library_names.tsv"):
            if r["basis"] == "SRA library_ID" and r["library"] not in sra:
                raise ValueError(f"{r['library']} is not in {SRA.name}")

    def __call__(self, lab_name: str) -> str:
        return self.rename.get(lab_name, lab_name)


def target(run: str, names: Names) -> str:
    if run in names.factor:
        return names.factor[run]
    t = re.sub(r"_.*", "", re.sub(r"-(Myc|V5|Ty)", "", run))
    return ALIAS.get(t, t)


def candidates(d: pd.DataFrame, names: Names) -> pd.DataFrame:
    d = d[(d.Peak_Call_Type == "narrowPeak") & (d.Control == CONTROL)]
    d = d[~d.Run.apply(lambda r: any(w in r for w in EXCLUDE))].copy()
    d["T"] = d.Run.map(lambda r: target(r, names))
    return d


def columns(key: str) -> list[dict]:
    return [r for r in read_tsv(DECISIONS / "columns.tsv") if r["key"] == key]


def publish(key: str, rows: list[dict]) -> pd.DataFrame:
    """Keep, order, rename and round the fields as columns.tsv says."""
    out = {}
    for c in columns(key):
        v = [r[c["field"]] for r in rows]
        if c["digits"]:
            v = [round(float(x), int(c["digits"])) for x in v]
        out[c["column"]] = v
    return pd.DataFrame(out)


def number(s: str):
    return int(s) if s.isdigit() else s


# ---------------------------------------------------------------- the three tables
def cutrun_samples(net, names: Names, sra: dict) -> pd.DataFrame:
    meta = {r["Run"]: r for r in read_tsv(METADATA)}
    qc = {q: qc_table(q) for q in QS}
    headers = fastq_headers()
    rows = []
    for factor, (run, control) in net.items():
        if re.fullmatch(r"(\w+)-mAID-(\w+)-(?:Myc|V5)-(\d+)[hH]", run) or \
                re.fullmatch(r"(\w+)-dtl_CnR_(\w+)_(\d+)h_KD", run):
            raise ValueError(f"{run} is a perturbation library: the Info text says that there is none")
        md = meta[run]
        library = names(run)
        if library not in sra:
            raise ValueError(f"{library} is not in {SRA.name}")
        q = qc_row(qc[QC_Q], run, control)
        peaks = [int(qc_row(qc[x], run, control).Called_Peaks) for x in QS]
        fq = fastqc(run)
        rows.append(dict(
            Library=library, Run=run, SRA_Run=sra[library][0], BioSample=sra[library][1],
            Factor=factor, Target=md["Target"], Tag=md["Tag"], Antibody=md["Antibody"], Control=control,
            Metadata_Control_List=", ".join(names(c) for c in md["control_1"].split(",")),
            Peak_Call_Type="narrowPeak", Assay="CUT&Tag" if run.endswith("_CnT") else "CUT&RUN",
            FastQC_Read_Pairs=fq["pairs"], FastQC_Read_Length=number(fq["length"]),
            **{k: number(v) for k, v in instruments(run, fq, headers).items()},
            Q0075_Treatment_Total_Allowed_Fragments=int(q.Treatment_Total_Allowed_Fragments),
            Q0075_Control_Total_Allowed_Fragments=int(q.Control_Total_Allowed_Fragments),
            Q0075_Called_Peaks=int(q.Called_Peaks),
            Q0075_Treatment_FRiP=float(q.Treatment_FRiP),
            Q0075_Treatment_Density_SNR=float(q.Treatment_Density_SNR),
            Called_Peaks_Range_q0025_q0125=f"{min(peaks)}–{max(peaks)}",
            Called_Peaks_Min_q0025_q0125=min(peaks), Called_Peaks_Max_q0025_q0125=max(peaks),
        ))
    if len({r["Library"] for r in rows}) != 21:
        raise ValueError("the 21 libraries must have 21 distinct names")
    check_control_notes(qc[QC_Q], headers)
    return publish("cutrun_samples", rows)


def check_control_notes(qc: pd.DataFrame, headers: dict) -> None:
    """The Info notes of cutrun_samples give QC values of IgG_CnR. Check them against the data."""
    fq = fastqc(CONTROL)
    ins = instruments(CONTROL, fq, headers)
    self_row = qc_row(qc, CONTROL, CONTROL)
    notes = " ".join(r[2] for r in read_info(TEXT / "cutrun_samples.info.json") if r[0] in ("Notes", None) and r[2])
    facts = [f"{fq['pairs']:,} raw read pairs of {fq['length']} bases",
             f"{int(self_row.Treatment_Total_Allowed_Fragments):,} unique fragments on the 14 chromosomes",
             f"yields {int(self_row.Called_Peaks)} peak when called against itself",
             f"first read header {ins['Sequencing_run']}:{ins['Flowcell']}",
             f"the instrument {ins['Instrument_ID']} ",
             f"run {ins['Sequencing_run'].split(':')[1]} and flowcell {ins['Flowcell']} recorded for the control"]
    missing = [f for f in facts if f not in notes]
    if missing:
        raise ValueError(f"the Info notes of cutrun_samples do not state: {missing}")


def cutrun_not_selected(net, names: Names) -> pd.DataFrame:
    d = qc_table(QC_Q)
    in_candidates = set(candidates(d, names).Run)
    rows = []
    for r in read_tsv(DECISIONS / "not_selected.tsv"):
        if r["removed"]:
            continue
        lab, factor = r["library"], r["factor"]
        if factor != names.factor.get(lab, factor):
            raise ValueError(f"{lab}: factor {factor} in not_selected.tsv, {names.factor[lab]} in relabel.tsv")
        chosen, chosen_control = net[factor]
        cq, aq = qc_row(d, chosen, chosen_control), qc_row(d, lab, r["control"])
        rows.append(dict(
            Factor=factor, Chosen_Run=names(chosen), Chosen_Control=chosen_control,
            Chosen_Peaks=int(cq.Called_Peaks), Chosen_FRiP=float(cq.Treatment_FRiP),
            Chosen_Fragments=int(cq.Treatment_Total_Allowed_Fragments),
            Alternative_Kind=r["kind"], Alternative_Run=names(lab), Alternative_Control=r["control"],
            Alt_Peaks=int(aq.Called_Peaks), Alt_FRiP=float(aq.Treatment_FRiP),
            Alt_Fragments=int(aq.Treatment_Total_Allowed_Fragments),
            Alt_More_Peaks_Than_Chosen=yes(int(aq.Called_Peaks) > int(cq.Called_Peaks)),
            In_Candidate_Set=yes(r["control"] == CONTROL and lab in in_candidates),
            Chosen_SNR_Ratio=float(cq[SNR]), Alt_SNR_Ratio=float(aq[SNR]),
            Alt_More_Fragments_Than_Chosen=yes(int(aq.Treatment_Total_Allowed_Fragments)
                                               > int(cq.Treatment_Total_Allowed_Fragments)),
            Alt_Higher_SNR_Than_Chosen=yes(float(aq[SNR]) > float(cq[SNR])),
        ))
    return publish("cutrun_not_selected", rows)


def yes(b: bool) -> str:
    return "yes" if b else "no"


def cutrun_selection_check(net, names: Names) -> pd.DataFrame:
    rows = []
    for q in CHECK_QS:
        d = candidates(qc_table(q), names)
        for factor, (run, _) in net.items():
            g = d[d["T"] == factor]
            ch = g[g.Run == run].iloc[0]
            most_fragments = g.loc[g.Treatment_Total_Allowed_Fragments.idxmax(), "Run"]
            most_snr = g.loc[g[SNR].idxmax(), "Run"]
            most_peaks = g.loc[g.Called_Peaks.idxmax(), "Run"]
            frag, ch_frag = g.Treatment_Total_Allowed_Fragments, ch.Treatment_Total_Allowed_Fragments
            dominated = g[(frag >= ch_frag) & (g[SNR] >= ch[SNR]) & ((frag > ch_frag) | (g[SNR] > ch[SNR]))]
            rows.append(dict(
                Factor=factor, Peak_Set_q=float(q), Chosen_Run=names(run), N_Candidates=len(g),
                Candidates=", ".join(sorted(names(x) for x in g.Run)),
                Chosen_Fragments=int(ch.Treatment_Total_Allowed_Fragments), Max_Fragments_Run=names(most_fragments),
                Chosen_Is_Max_Fragments=yes(most_fragments == run), Chosen_SNR_Ratio=float(ch[SNR]),
                Max_SNR_Run=names(most_snr), Chosen_Is_Max_SNR=yes(most_snr == run),
                Chosen_Called_Peaks=int(ch.Called_Peaks), Chosen_Is_Max_Peaks=yes(most_peaks == run),
                Dominated_On_Fragments_And_SNR_By=", ".join(sorted(names(x) for x in dominated.Run)) or "none",
            ))
    return publish("cutrun_selection_check", rows)


def check_claims(key: str, frame: pd.DataFrame) -> None:
    """The Info text states some facts about the data. Stop if the data no longer agree."""
    bad = []
    if key == "cutrun_not_selected" and frame["Factor"].nunique() != 17:
        bad.append(f"the pairs cover {frame['Factor'].nunique()} factors, the text says 17")
    if key == "cutrun_selection_check":
        if (frame["Is max peaks"] != "yes").any():
            bad.append("Is max peaks is not yes in all rows")
        a = frame[frame["Factor"] == "AP2IX-5"]
        if not ((a["Candidates"] == 3).all() and (a["Max-SNR library"] == "AP2IX-5_CnR_rep3").all()
                and (a["Is max fragments"] == "yes").all()):
            bad.append("AP2IX-5 does not have three candidates with AP2IX-5_CnR_rep3 the maximum by SNR ratio")
    if bad:
        raise ValueError(f"{key}: the Info text does not agree with the data: {bad}")


# ---------------------------------------------------------------- writing
class _FixedTimeZip(zipfile.ZipFile):
    """A zip file whose members all have the same time stamp."""

    def __init__(self, *args, date_time, **kwargs):
        super().__init__(*args, **kwargs)
        self._date_time = date_time

    def writestr(self, name, data, *args, **kwargs):
        if isinstance(name, str):
            info = zipfile.ZipInfo(name, date_time=self._date_time)
            info.compress_type = self.compression
            info.compress_level = self.compresslevel
            info.external_attr = 0o600 << 16
            name = info
        return super().writestr(name, data, *args, **kwargs)

    def write(self, filename, arcname=None, compress_type=None, compresslevel=None):
        """As ZipFile.write (openpyxl writes the worksheets with it), with the fixed time stamp."""
        info = zipfile.ZipInfo.from_file(filename, arcname)
        info.date_time = self._date_time
        info.compress_type = self.compression if compress_type is None else compress_type
        info.compress_level = self.compresslevel if compresslevel is None else compresslevel
        with open(filename, "rb") as src, self.open(info, "w") as dest:
            shutil.copyfileobj(src, dest, 1024 * 8)


def resave_with_openpyxl(path: Path, modified: datetime.datetime, zip_time: tuple) -> None:
    """Open and save the workbook with openpyxl, as the last edit of the published workbook did."""
    wb = openpyxl.load_workbook(path)
    wb.properties.creator = "openpyxl"
    wb.properties.modified = modified
    tmp = path.with_name(path.name + ".part")
    with _FixedTimeZip(tmp, "w", zipfile.ZIP_DEFLATED, allowZip64=True, date_time=zip_time) as archive:
        ExcelWriter(wb, archive).save()
    os.replace(tmp, path)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--key", action="append", choices=KEYS, help="make only this table (repeatable)")
    keys = ap.parse_args().key or KEYS
    OUT.mkdir(parents=True, exist_ok=True)
    sra = sra_accessions()
    names = Names(sra)
    net = network()
    build = {"cutrun_samples": lambda: cutrun_samples(net, names, sra),
             "cutrun_not_selected": lambda: cutrun_not_selected(net, names),
             "cutrun_selection_check": lambda: cutrun_selection_check(net, names)}
    for key in keys:
        frame = build[key]()
        check_claims(key, frame)
        widths = auto_widths(frame)
        for c, w in WIDTH_OVERRIDE.get(key, {}).items():
            widths[list(frame.columns).index(c)] = w
        sheet = Sheet("Data", frame, widths, {c: f for c, f in NUMFMT.items() if c in frame.columns})
        info = read_info(TEXT / f"{key}.info.json")
        write_xlsx_info_first(OUT / f"{key}.xlsx", info, sheet, CREATED)
        if key == "cutrun_samples":
            resave_with_openpyxl(OUT / f"{key}.xlsx", SAMPLES_MODIFIED, SAMPLES_ZIP_TIME)
        tsvs = write_tsvs(OUT, key, info, [sheet])
        print(f"{key}: {len(frame)} rows, {len(frame.columns)} columns -> {key}.xlsx, {', '.join(tsvs)}")


if __name__ == "__main__":
    main()
