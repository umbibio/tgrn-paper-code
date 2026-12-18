"""Checks of the figure supp_density against the tables of the original builds.

  A  supp_density_A*.tsv against the five tables of the item cc-density-vs-wt-examples, value by
     value (the item tables are rounded, the TSV files have the same rounding). The plotted values
     of supp_density_A.json against supp_density_A.tsv (after the same rounding), and the cell
     numbers and peak labels of the plot.
  B  supp_density_B*.tsv against diff_by_threshold, regions_by_threshold, phase_bar and
     summary_by_threshold of the item qc-threshold-occupancy (matched comparison). The 0.90 calls
     against the Fig 2B peak table (the check of the original build).
  C  supp_density_C*.tsv against histogram.csv and summary.csv of the item cc-deviation-definition
     (6 significant digits). The HDAC3 median and cell count against the Fig 2A statistics.
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd

import common

REF = common.REF
SIZES = {
    "supp_density_A": (1497, 1356),
    "supp_density_B": (1322, 2978),
    "supp_density_C": (1984, 944),
}
GRID_DIGITS = 6
VAL_DIGITS = 7


def _text_na(df):
    """Missing values of the text columns as "missing". common.compare_frames compares text columns with
    astype(str), and pandas 3 keeps NaN there, so that NaN == NaN is False."""
    df = df.reset_index(drop=True).copy()
    for c in df.columns:
        if not pd.api.types.is_numeric_dtype(df[c]) or pd.api.types.is_bool_dtype(df[c]):
            df[c] = df[c].astype(object).where(df[c].notna(), "missing").astype(str)
    return df


def _cmp(bad, label, got, ref, cols=None):
    b = common.compare_frames(label, _text_na(got), _text_na(ref), cols=cols)
    bad += b
    return not b


def check_a(bad, notes):
    base = REF / "cc-density-vs-wt-examples"
    pairs = [("supp_density_A.tsv", "density.csv"), ("supp_density_A_difference.tsv", "difference.csv"),
             ("supp_density_A_intervals.tsv", "intervals.csv"), ("supp_density_A_peaks.tsv", "peaks.csv"),
             ("supp_density_A_phases.tsv", "phase_bar.csv")]
    tabs = {}
    for tsv, ref in pairs:
        got = common.read_tsv(tsv)
        r = pd.read_csv(base / ref)
        tabs[tsv] = got
        if _cmp(bad, tsv, got, r):
            notes.append(f"{tsv}: {len(r)} rows equal to cc-density-vs-wt-examples/{ref}")
    # the plotted curves of the JSON
    with open(common.OUT / "supp_density_A.json") as fh:
        fig = json.load(fh)
    dens = tabs["supp_density_A.tsv"]
    wt = dens[dens["condition"] == "WT"].reset_index(drop=True)
    traces = fig["data"]
    if len(traces) != 8:
        bad.append(f"supp_density_A.json: {len(traces)} traces, expected 8")
        return
    n_cmp = 0
    for i, d in enumerate(["HDAC3_RH.KD.2h", "AAF1_RH.KD.2h"]):
        kd = dens[dens["dataset"] == d].reset_index(drop=True)
        band_wt, band_kd, mu_wt, mu_kd = traces[4 * i: 4 * i + 4]
        for lab, tr, tab in (("WT line", mu_wt, wt), (f"{d} line", mu_kd, kd)):
            ok = (np.array_equal(np.round(np.asarray(tr["x"], float), GRID_DIGITS), tab["time_h"].to_numpy(float))
                  and np.array_equal(np.round(np.asarray(tr["y"], float), VAL_DIGITS), tab["density_per_h"].to_numpy(float)))
            if not ok:
                bad.append(f"supp_density_A.json: plot {i + 1}, {lab} differs from supp_density_A.tsv")
            n_cmp += 2 * len(tab)
        for lab, tr, tab in (("WT band", band_wt, wt), (f"{d} band", band_kd, kd)):
            y = np.round(np.asarray(tr["y"], float), VAL_DIGITS)
            exp = np.r_[tab["band_hi_per_h"].to_numpy(float), tab["band_lo_per_h"].to_numpy(float)[::-1]]
            if not np.array_equal(y, exp):
                bad.append(f"supp_density_A.json: plot {i + 1}, {lab} differs from supp_density_A.tsv")
            n_cmp += len(y)
    texts = [a.get("text", "") for a in fig["layout"]["annotations"]]
    pk = tabs["supp_density_A_peaks.tsv"]
    for r in pk.itertuples():
        want = f"<b>{r.factor}</b> ({r.n_cells:,} cells)"
        if not any(want in t and f"<b>WT</b> ({r.n_cells_wt:,} cells)" in t for t in texts):
            bad.append(f"supp_density_A.json: no label with {want} and WT {r.n_cells_wt:,} cells")
        if r.has_peak and f"peak {r.peak_time_h:.2f} h" not in texts:
            bad.append(f"supp_density_A.json: no label 'peak {r.peak_time_h:.2f} h'")
        if r.has_trough and f"trough {r.trough_time_h:.2f} h" not in texts:
            bad.append(f"supp_density_A.json: no label 'trough {r.trough_time_h:.2f} h'")
    notes.append(f"supp_density_A.json: {n_cmp} plotted values equal to supp_density_A.tsv after rounding. "
                 f"cells: WT {int(pk.n_cells_wt.iloc[0]):,}, "
                 + ", ".join(f"{r.factor} {r.n_cells:,}" for r in pk.itertuples()))


def check_b(bad, notes):
    base = REF / "qc-threshold-occupancy"
    diff = pd.read_csv(base / "diff_by_threshold.csv.gz")
    diff = diff[diff["comparison"] == "matched"].drop(columns="comparison")
    reg = pd.read_csv(base / "regions_by_threshold.csv")
    reg = reg[reg["comparison"] == "matched"].drop(columns="comparison")
    for tsv, ref, label in (("supp_density_B.tsv", diff, "diff_by_threshold (matched)"),
                            ("supp_density_B_regions.tsv", reg, "regions_by_threshold (matched)"),
                            ("supp_density_B_phases.tsv", pd.read_csv(base / "phase_bar.csv"), "phase_bar"),
                            ("supp_density_B_summary.tsv", pd.read_csv(base / "summary_by_threshold.csv"),
                             "summary_by_threshold")):
        got = common.read_tsv(tsv)
        if _cmp(bad, tsv, got, ref):
            notes.append(f"{tsv}: {len(ref)} rows equal to qc-threshold-occupancy/{label}")
    # the check of the original build: the 0.90 calls are those of Fig 2B
    sm = common.read_tsv("supp_density_B_summary.tsv")
    fig2b = pd.read_csv(REF / "fig2_cc_accumulation_panel_peaks.csv").set_index("raw_name")
    wt_n = int(sm.loc[(sm["factor"] == "WT") & (sm["qc_min"] == 0.9), "n_cells"].iloc[0])
    n = 0
    for r in sm[(sm["factor"] != "WT") & (sm["qc_min"] == 0.9)].itertuples():
        f = fig2b.loc[r.dataset.split("_", 1)[0]]
        ok = (str(r.has_peak) == str(f["has_peak"]) and abs(r.accumulation_h - f["accumulation_h"]) < 1.5e-3
              and int(r.n_cells) == int(f["n_cells"]) and wt_n == int(f["n_cells_control"]))
        if not ok:
            bad.append(f"supp_density_B_summary.tsv: {r.factor} at 0.90 differs from the Fig 2B peak table")
        n += 1
    notes.append(f"supp_density_B: the 0.90 calls of {n} factors agree with the Fig 2B peak table "
                 f"(has_peak, accumulation_h within 1.5e-3, cells, WT {wt_n:,} cells)")


def check_c(bad, notes):
    base = REF / "cc-deviation-definition"
    got = common.read_tsv("supp_density_C.tsv")
    if _cmp(bad, "supp_density_C.tsv", got, pd.read_csv(base / "histogram.csv")):
        notes.append(f"supp_density_C.tsv: {len(got)} bins equal to cc-deviation-definition/histogram.csv")
    s = common.read_tsv("supp_density_C_summary.tsv")
    ref = pd.read_csv(base / "summary.csv").set_index("library").loc[s["library"]]
    if _cmp(bad, "supp_density_C_summary.tsv", s, ref.reset_index(), cols=["library", "n_cells", "median_delta"]):
        notes.append("supp_density_C_summary.tsv: " + ", ".join(
            f"{r.library} {r.n_cells:,} cells, median {r.median_delta}" for r in s.itertuples())
            + ", equal to cc-deviation-definition/summary.csv")
    st = pd.read_csv(REF / "fig2_polar_deviation_stats.csv").set_index("raw_name").loc["HDAC3"]
    h = s.set_index("library").loc["HDAC3"]
    if int(h["n_cells"]) != int(st["n_cells"]) or not common.close([h["median_delta_full"]], [st["median_x_shift"]]):
        bad.append("supp_density_C_summary.tsv: HDAC3 differs from the Fig 2A statistics")
    else:
        notes.append("supp_density_C_summary.tsv: HDAC3 cells and median delta equal to the Fig 2A statistics "
                     "(fig2_polar_deviation_stats.csv, rtol 1e-12)")


def check(images: bool):
    bad: list[str] = []
    notes: list[str] = []
    check_a(bad, notes)
    check_b(bad, notes)
    check_c(bad, notes)
    return bad, notes
