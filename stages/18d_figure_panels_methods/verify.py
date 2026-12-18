"""Stage 18d: compare the panel data in outputs/18d_figure_panels_methods/ with the panel data of the original figure builds.

The reference files are in data/reference/figures/<item>/. Integers, text and flags must be
identical. Other numbers must agree to a relative difference of 1e-12, unless stated here.

  supp_window_de_A.tsv            de-windows-composition/segments.csv
  supp_window_de_A_windows.tsv    de-windows-composition/windows.csv
  supp_window_de_B.tsv            de-windows-composition/window_cells_umap.csv.gz. The reference has
                                  6 significant digits: time_h, umap1 and umap2 must be identical
                                  after the same rounding.
  supp_window_de_B_counts.tsv     de-windows-composition/counts.csv
  supp_window_de_C.tsv            de-timecourse-calls-all/window_counts.csv (the plotted columns)
  supp_window_de_D.tsv            example-factor-edges/gene_window_gates.csv.gz, rows of the
                                  150-210 min window
  supp_window_de_D_counts.tsv     the same counts, calculated from the reference rows
  supp_cutrun_edges_A.tsv         the tables that the original panel read (cutrun_library_qc/, the
                                  CUT&RUN tables of 2026-10-25). The rows are matched by fragments and
                                  peaks. FRiP to an absolute difference of 5e-5 (stage 17b gives 4
                                  decimals). The known changes of stage 17b are listed, not failed:
                                  the 12 library names in RENAMED, the kind texts (not drawn), the
                                  library AP2XI-5_CnR_rep2 that is now AP2IX-5_CnR_rep3 of AP2IX-5, and
                                  the two removed rows with a tag-matched IgG1 control. Any other
                                  difference fails.
  supp_cutrun_edges_C.tsv         peak-gene-assignment-normalization/peak_gene_signal.csv, MYB3 rows
  supp_cutrun_edges_C_summary.tsv peak-gene-assignment-normalization/peak_file_summary.csv, MYB3 row
  supp_cutrun_edges_E.tsv         example-factor-edges/example_window_2x2.csv
  supp_sweep_consensus_A_grid.tsv parameter-grid/edges_per_level.csv (threshold, level, representative_level)
  supp_sweep_consensus_A_size.tsv threshold-network-size/one_at_a_time.csv
  supp_sweep_consensus_A_size_all.tsv threshold-network-size/all_settings.csv
  supp_sweep_consensus_B.tsv      parameter-grid/grid_networks.csv
  supp_sweep_consensus_E.tsv      pareto-front/front_membership.csv
  supp_sweep_consensus_F.tsv      front-parameter-space/front_members_per_level.csv
  supp_sweep_consensus_G_vote*.tsv consensus-vote/example_edges.csv, example_edges_by_member.csv,
                                  front_members_order.csv
  supp_sweep_consensus_G_support*.tsv consensus-support-threshold/support_histogram.csv,
                                  support_threshold_curve.csv

Images (secondary): each PDF and PNG exists and has the right type, and each PNG has the pixel size of
its panel (region in mm at the PNG dpi, 1 px tolerance). There is no published image of a single
panel, so the script does not compare image bytes. NOTES.md tells how to compare the full figures.

Run: uv run python stages/18d_figure_panels_methods/verify.py [--no-images]
"""
from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = ROOT / "outputs" / "18d_figure_panels_methods"
REF = ROOT / "data" / "reference" / "figures"
RTOL = 1e-12
FRIP_ATOL = 5e-5
EX_SPAN = "150–210 min"
MM = 1 / 25.4
# panel: (width mm, height mm, PNG dpi). The regions of run.py, or the full figure size.
SIZES = {
    "supp_window_de_A": (75.0, 60.6, 300),
    "supp_window_de_B": (78.3, 50.9, 300),
    "supp_window_de_C": (174.0, 64.0, 600),
    "supp_window_de_D": (174.0, 55.0, 600),
    "supp_cutrun_edges_A": (174.0, 51.0, 600),
    "supp_cutrun_edges_C": (86.9, 74.6, 600),
    "supp_cutrun_edges_E": (174.0, 35.0, 600),
    "supp_sweep_consensus_A_grid": (182.9, 32.5, 600),
    "supp_sweep_consensus_A_size": (7.2 / MM, 2.0 / MM, 600),
    "supp_sweep_consensus_B": (64.0, 67.5, 600),
    "supp_sweep_consensus_E": (137.4, 59.7, 600),
    "supp_sweep_consensus_F": (182.9, 46.5, 600),
    "supp_sweep_consensus_G_vote": (182.9, 72.8, 600),
    "supp_sweep_consensus_G_support": (182.9, 55.5, 600),
}
# stage 17b names of libraries that the tables of 2026-10-25 named otherwise (see stage 17b NOTES.md)
RELABEL = {("AP2XI-5", "AP2XI-5_CnR_rep2"): ("AP2IX-5", "AP2IX-5_CnR_rep3")}
REMOVED_KIND = "tag-matched IgG1 control"
RENAMED = {   # name in the tables of 2026-10-25 -> name in stage 17b (SRA library ID or prep-sheet name)
    "AP2XII-2_CnR": "AP2XII-2-Ty_CnR", "AAF1_CnR": "AAF1-Ty_CnR", "ASF1_CnR": "ASF1_CnR_2024",
    "AP2VIIa-6_Intracellular_CnR": "AP2VIIa-6_CnR_intracellular",
    "AP2XI-4_Intracellular_CnR": "AP2XI-4_CnR_intracellular",
    "AP2VIII-7_Intracellular_CnR": "AP2VIII-7_CnR_intracellular", "ASF1-Ty": "ASF1-Ty_CnR",
    "AAF1-V5": "AAF1-V5_CnR", "AP2XII2-V5": "AP2XII-2-V5_CnR", "MYBY_CnR": "DMAP1_CnR", "MYBX_CnR": "Cdc5_CnR",
    "HDAC5-Ty": "HDAC5-Ty_CnR",
}


def read(name: str) -> pd.DataFrame:
    return pd.read_csv(OUT / name, sep="\t", comment="#", keep_default_na=False, na_values=[""])


def ref(path: str) -> pd.DataFrame:
    return pd.read_csv(REF / path, keep_default_na=False, na_values=[""])


def same(a, b, rtol=RTOL, atol=0.0) -> bool:
    if pd.isna(a) or pd.isna(b):
        return bool(pd.isna(a) and pd.isna(b))
    if isinstance(a, (bool, np.bool_)) or isinstance(b, (bool, np.bool_)):
        return str(a) == str(b)
    if isinstance(a, str) or isinstance(b, str):
        return str(a) == str(b)
    if float(a).is_integer() and float(b).is_integer():
        return float(a) == float(b)
    return math.isclose(float(a), float(b), rel_tol=rtol, abs_tol=atol)


def compare(name: str, got: pd.DataFrame, want: pd.DataFrame, cols: list[str] | None = None, rtol=RTOL,
            atol=0.0, limit: int = 5) -> list[str]:
    """Cell by cell, row by row. The columns must be the same (or the given subset)."""
    cols = cols or list(want.columns)
    if list(got.columns) != cols:
        return [f"{name}: columns {list(got.columns)}, reference {cols}"]
    if len(got) != len(want):
        return [f"{name}: {len(got)} rows, reference {len(want)}"]
    bad = []
    for c in cols:
        for i, (a, b) in enumerate(zip(got[c].tolist(), want[c].tolist())):
            if not same(a, b, rtol, atol):
                bad.append(f"{name}: row {i} column {c}: {a!r}, reference {b!r}")
                if len(bad) >= limit:
                    return bad
    return bad


def round6(x) -> float:
    return float(f"{x:.6g}")


def check_window_de() -> list[str]:
    bad = []
    bad += compare("supp_window_de_A.tsv", read("supp_window_de_A.tsv"), ref("de-windows-composition/segments.csv"))
    bad += compare("supp_window_de_A_windows.tsv", read("supp_window_de_A_windows.tsv"),
                   ref("de-windows-composition/windows.csv"))
    got = read("supp_window_de_B.tsv")
    for c in ("time_h", "umap1", "umap2"):
        got[c] = got[c].map(round6)
    bad += compare("supp_window_de_B.tsv", got, ref("de-windows-composition/window_cells_umap.csv.gz"), rtol=0)
    bad += compare("supp_window_de_B_counts.tsv", read("supp_window_de_B_counts.tsv"),
                   ref("de-windows-composition/counts.csv"))
    cols = ["factor", "dataset", "window_set", "start_min", "end_min", "window_center_h", "phase", "n_deg_up",
            "n_deg_down"]
    bad += compare("supp_window_de_C.tsv", read("supp_window_de_C.tsv"),
                   ref("de-timecourse-calls-all/window_counts.csv")[cols])
    g = ref("example-factor-edges/gene_window_gates.csv.gz")
    w = g[g.window_span == EX_SPAN].reset_index(drop=True)
    bad += compare("supp_window_de_D.tsv", read("supp_window_de_D.tsv"), w)
    L, P = 0.25, 0.05
    fdr_ok, lfc_ok, pi_ok = w.fdr <= 0.05, w.qbar.abs() >= L, w.detection_fraction_pi >= P
    want = pd.DataFrame([
        ("tested", len(w)), ("fdr_le_0.05", int(fdr_ok.sum())), ("and_abs_qbar_ge_L", int((fdr_ok & lfc_ok).sum())),
        ("and_pi_ge_P", int((fdr_ok & lfc_ok & pi_ok).sum())),
        ("passed_down_in_kd", int((w.de_gate & (w.qbar < 0)).sum())),
        ("passed_up_in_kd", int((w.de_gate & (w.qbar > 0)).sum())),
        ("fdr_and_L_passed_pi_below_P", int((fdr_ok & lfc_ok & ~pi_ok).sum()))], columns=["step", "genes"])
    bad += compare("supp_window_de_D_counts.tsv", read("supp_window_de_D_counts.tsv"), want)
    return bad


def old_library_rows() -> pd.DataFrame:
    """The rows of the original panel, made from the tables of 2026-10-25 as the original code did."""
    d = REF / "cutrun_library_qc"
    smp = pd.read_csv(d / "S_cnr_samples.tsv", sep="\t")
    alt = pd.read_csv(d / "S_cnr_alternatives_q0.075.tsv", sep="\t")
    sel = pd.read_csv(d / "S_cnr_selection_check.tsv", sep="\t")
    sel = sel[sel["Peak_Set_q"] == 0.075].set_index("Factor")
    net = smp[smp["Use"].str.contains("network")].set_index("Factor")
    rows = []
    for f, r in net.iterrows():
        rows.append(dict(factor=f, library=r["Run"], kind="chosen", fragments=r["Q0075_Treatment_Total_Allowed_Fragments"],
                         frip=r["Q0075_Treatment_FRiP"], snr_ratio=sel.loc[f, "Chosen_SNR_Ratio"],
                         peaks=r["Q0075_Called_Peaks"], candidate=True))
    for _, r in alt.iterrows():
        rows.append(dict(factor=r["Factor"], library=r["Alternative_Run"], kind=r["Alternative_Kind"],
                         fragments=r["Alt_Fragments"], frip=r["Alt_FRiP"], snr_ratio=r["Alt_SNR_Ratio"],
                         peaks=r["Alt_Peaks"], candidate=r["In_Candidate_Set"] == "yes"))
    return pd.DataFrame(rows)


def check_cutrun() -> tuple[list[str], list[str]]:
    bad, notes = [], []
    got = read("supp_cutrun_edges_A.tsv")
    old = old_library_rows()
    key = ["fragments", "peaks"]
    if got.duplicated(key).any() or old.duplicated(key).any():
        bad.append("supp_cutrun_edges_A.tsv: fragments and peaks do not identify the libraries")
        return bad, notes
    m = got.merge(old, on=key, how="outer", suffixes=("", "_ref"), indicator=True)
    renamed, kinds = [], 0
    for _, r in m.iterrows():
        if r._merge == "right_only":
            if r.kind_ref == REMOVED_KIND:
                notes.append(f"supp_cutrun_edges_A.tsv: removed in stage 17b (known): {r.factor_ref} "
                             f"{r.library_ref} ({REMOVED_KIND})")
            else:
                bad.append(f"supp_cutrun_edges_A.tsv: library {r.library_ref} of {r.factor_ref} is missing")
            continue
        if r._merge == "left_only":
            bad.append(f"supp_cutrun_edges_A.tsv: library {r.library} of {r.factor} is not in the reference")
            continue
        if (r.factor_ref, r.library_ref) in RELABEL:
            if (r.factor, r.library) != RELABEL[(r.factor_ref, r.library_ref)]:
                bad.append(f"supp_cutrun_edges_A.tsv: {r.library_ref} is {r.factor} {r.library}")
            notes.append(f"supp_cutrun_edges_A.tsv: relabeled in stage 17b (known): {r.factor_ref} {r.library_ref} "
                         f"is {r.factor} {r.library}")
        elif r.factor != r.factor_ref:
            bad.append(f"supp_cutrun_edges_A.tsv: {r.library}: factor {r.factor}, reference {r.factor_ref}")
        if r.library != r.library_ref and (r.factor_ref, r.library_ref) not in RELABEL:
            if RENAMED.get(r.library_ref) == r.library:
                renamed.append(f"{r.library_ref} -> {r.library}")
            else:
                bad.append(f"supp_cutrun_edges_A.tsv: library {r.library_ref} is named {r.library}")
        if (r.kind == "chosen") != (r.kind_ref == "chosen"):
            bad.append(f"supp_cutrun_edges_A.tsv: {r.library}: network library {r.kind == 'chosen'}, "
                       f"reference {r.kind_ref == 'chosen'}")
        elif r.kind != r.kind_ref:
            kinds += 1
        if not same(r.frip, r.frip_ref, rtol=0, atol=FRIP_ATOL):
            bad.append(f"supp_cutrun_edges_A.tsv: {r.library}: FRiP {r.frip}, reference {r.frip_ref}")
        if not same(r.snr_ratio, r.snr_ratio_ref):
            bad.append(f"supp_cutrun_edges_A.tsv: {r.library}: SNR ratio {r.snr_ratio}, reference {r.snr_ratio_ref}")
        if bool(r.candidate) != bool(r.candidate_ref):
            bad.append(f"supp_cutrun_edges_A.tsv: {r.library}: candidate {r.candidate}, reference {r.candidate_ref}")
    notes.append(f"supp_cutrun_edges_A.tsv: {len(renamed)} library names of stage 17b differ from the tables of "
                 f"2026-10-25 (known, not drawn): {', '.join(renamed)}")
    notes.append(f"supp_cutrun_edges_A.tsv: {kinds} kind texts of stage 17b differ from the tables of 2026-10-25 "
                 f"(not drawn: the panel uses only 'chosen' and the candidate flag)")
    s = ref("peak-gene-assignment-normalization/peak_gene_signal.csv")
    bad += compare("supp_cutrun_edges_C.tsv", read("supp_cutrun_edges_C.tsv"),
                   s[s.factor == "MYB3"].reset_index(drop=True))
    s = ref("peak-gene-assignment-normalization/peak_file_summary.csv")
    bad += compare("supp_cutrun_edges_C_summary.tsv", read("supp_cutrun_edges_C_summary.tsv"),
                   s[s.factor == "MYB3"].reset_index(drop=True))
    bad += compare("supp_cutrun_edges_E.tsv", read("supp_cutrun_edges_E.tsv"), ref("example-factor-edges/example_window_2x2.csv"))
    return bad, notes


def check_sweep() -> list[str]:
    pairs = [
        ("supp_sweep_consensus_A_size.tsv", "threshold-network-size/one_at_a_time.csv"),
        ("supp_sweep_consensus_B.tsv", "parameter-grid/grid_networks.csv"),
        ("supp_sweep_consensus_E.tsv", "pareto-front/front_membership.csv"),
        ("supp_sweep_consensus_F.tsv", "front-parameter-space/front_members_per_level.csv"),
        ("supp_sweep_consensus_G_vote.tsv", "consensus-vote/example_edges.csv"),
        ("supp_sweep_consensus_G_vote_members.tsv", "consensus-vote/example_edges_by_member.csv"),
        ("supp_sweep_consensus_G_vote_order.tsv", "consensus-vote/front_members_order.csv"),
        ("supp_sweep_consensus_G_support.tsv", "consensus-support-threshold/support_histogram.csv"),
        ("supp_sweep_consensus_G_support_curve.tsv", "consensus-support-threshold/support_threshold_curve.csv"),
    ]
    bad = []
    for name, r in pairs:
        bad += compare(name, read(name), ref(r))
    bad += compare("supp_sweep_consensus_A_grid.tsv", read("supp_sweep_consensus_A_grid.tsv"),
                   ref("parameter-grid/edges_per_level.csv")[["threshold", "level", "representative_level"]])
    got = read("supp_sweep_consensus_A_size_all.tsv")
    want = ref("threshold-network-size/all_settings.csv")
    bad += compare("supp_sweep_consensus_A_size_all.tsv", got.drop(columns="x_jitter"), want)
    jitter = np.random.default_rng(0).uniform(-0.32, 0.32, len(want))
    if not np.array_equal(got.x_jitter.to_numpy(), jitter):
        bad.append("supp_sweep_consensus_A_size_all.tsv: x_jitter is not the jitter of the panel (numpy seed 0)")
    return bad


def png_size(path: Path) -> tuple[int, int] | None:
    with open(path, "rb") as fh:
        head = fh.read(24)
    if head[:8] != b"\x89PNG\r\n\x1a\n":
        return None
    return int.from_bytes(head[16:20], "big"), int.from_bytes(head[20:24], "big")


def check_images() -> list[str]:
    bad = []
    for n, (w, h, dpi) in SIZES.items():
        pdf, png = OUT / f"{n}.pdf", OUT / f"{n}.png"
        if not pdf.is_file() or pdf.read_bytes()[:5] != b"%PDF-":
            bad.append(f"{pdf.name}: missing or not a PDF")
        if not png.is_file():
            bad.append(f"{png.name}: missing")
            continue
        size = png_size(png)
        want = (w * MM * dpi, h * MM * dpi)
        if size is None or any(abs(a - b) > 1 for a, b in zip(size, want)):
            bad.append(f"{png.name}: size {size}, expected {want[0]:.0f} x {want[1]:.0f} px "
                       f"({w:.1f} x {h:.1f} mm at {dpi} dpi)")
    return bad


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Compare the stage 18d panel data with the reference panel data.")
    ap.add_argument("--no-images", action="store_true", help="do not check the PDF and PNG files")
    args = ap.parse_args(argv)
    bad = check_window_de()
    b, notes = check_cutrun()
    bad += b
    bad += check_sweep()
    if not args.no_images:
        bad += check_images()
    for line in notes + bad:
        print(line)
    if bad:
        print(f"FAIL: {len(bad)} difference(s)")
        return 1
    print("PASS: the panel data of supp_window_de, supp_cutrun_edges and supp_sweep_consensus match the panel data "
          "of the original builds" + ("" if args.no_images else ", and the images are there"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
