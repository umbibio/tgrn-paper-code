"""supp_regulator_similarity, "Regulator similarity": panels A, B and C.

  A  closeness of two factors from their fingerprints (worked for AAF1 and AP2XI-5), and the integrated
     closeness of the scoreable factor pairs against their excess over the null mean, with the core pairs
  B  each scoreable pair and window: observed closeness against the 99th percentile of its null, with the
     active calls
  C  AAF1 and AP2XI-5 over the 24 windows: observed closeness, null mean +- SD, null q99 and active windows

Reads the outputs of the support-adjusted regulator similarity of the Functional Annotator Suite
(variant "final") in data/coregulation/support_adjusted_regulator_similarity_v1/. The drawing code is
supp_render_panels.py. Each panel is a whole figure of the original build (matplotlib).
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd

import supp_render_panels as R
from common import DATA, OUT, RUN, save_mpl, write_tsv
from legacy_csv import read_csv

ORDER = 80
KEY, TITLE = "supp_regulator_similarity", "Regulator similarity"
PANELS = {f"{KEY}_A": f"{KEY} A", f"{KEY}_B": f"{KEY} B", f"{KEY}_C": f"{KEY} C"}
REGSIM = DATA / "coregulation" / "support_adjusted_regulator_similarity_v1"
PAIR = "AAF1__AP2XI-5"
# the item of the original build of each panel (planning/methods_supp_2026-10-25/_build/<item>.pdf)
ITEM = {f"{KEY}_A": "regsim_closeness", f"{KEY}_B": "regsim_null", f"{KEY}_C": "regsim_example"}


def load() -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """(pair x window frames, integrated pairs, run settings), as render_new._regsim() read them."""
    f = read_csv(REGSIM / "pair_frames.csv.gz")
    i = read_csv(REGSIM / "integrated.csv.gz")
    with open(REGSIM / "params.json") as fh:
        prm = json.load(fh)
    return f[f["frame_id"] != "all"].copy(), i, prm


def emit(name: str, fig) -> None:
    """Write the panel (whole figure, PNG 600 dpi, rasterized layers of the PDF at 600 dpi, as the
    original savefig(dpi=600)). With --items, also the item PDF as the original build wrote it."""
    import matplotlib.pyplot as plt
    save_mpl(fig, name, png_dpi=600, pdf_dpi=600)
    if RUN["items"] and RUN["images"]:
        from pathlib import Path
        d = Path(RUN["items"])
        d.mkdir(parents=True, exist_ok=True)
        fig.savefig(d / f"{ITEM[name]}.pdf", dpi=600)
    plt.close(fig)


def head(panel: str, *lines: str) -> list[str]:
    return [f"{KEY} ({TITLE}), panel {panel}: {lines[0]}", *lines[1:]]


def make(names: set[str]) -> None:
    f, i, prm = load()
    if f"{KEY}_A" in names:
        emit(f"{KEY}_A", R.regsim_closeness(i, prm))
        sc = i[i["scoreable"]].copy()
        cos = (sc["dot"] / np.sqrt(sc["norm_a"] * sc["norm_b"])).clip(lower=0)
        sc["cos_plus"] = cos
        sc["above_all_null"] = sc["closeness_observed"] > sc["null_max"]
        sc["marker"] = np.where(sc["core_member"].astype(bool), "integrated core",
                                np.where(sc["support_residual_excess"] >= 0.02, "residual >= 0.02, not core",
                                         "support residual < 0.02"))
        sc["example"] = sc["pair_id"] == PAIR
        t = sc[["pair_id", "regulator_a", "regulator_b", "dot", "norm_a", "norm_b", "cos_plus", "closeness_observed",
                "null_mean", "null_max", "excess_closeness", "support_residual_excess", "above_all_null",
                "core_member", "shared_accepted_n", "shared_sign_agreement", "marker", "example"]]
        write_tsv(t, f"{KEY}_A.tsv", head(
            "A", f"the {len(t)} scoreable factor pairs (at least 100 shared accepted cells), all 24 windows together.",
            "dot, norm_a, norm_b: dot product and squared norms of the two fingerprints (square roots of the edge weights in signed channels). "
            "cos_plus: max(0, dot / sqrt(norm_a norm_b)). closeness_observed: 1 - (2/pi) arccos(cos_plus), the y axis.",
            "null_mean, null_max: mean and largest closeness of the 1,000 null replicates. excess_closeness: closeness minus the null mean, the x axis. "
            "support_residual_excess: the support-trend residual.",
            "above_all_null: closeness above all 1,000 null replicates. core_member: integrated core (above all null replicates, closeness >= 0.20, "
            "excess >= 0.15, support residual >= 0.02). marker: the symbol in the panel. example: the circled pair AAF1 and AP2XI-5.",
            "shared_accepted_n, shared_sign_agreement: accepted cells that both factors have, and the fraction of them with the same sign."))
        print(f"{KEY} A: {len(t)} scoreable pairs, {int(t.core_member.sum())} core pairs")
    if f"{KEY}_B" in names:
        emit(f"{KEY}_B", R.regsim_null(f))
        s = f[f["scoreable"]]
        t = s[["pair_id", "regulator_a", "regulator_b", "frame_id", "time", "closeness_observed", "null_mean",
               "null_q99", "excess_closeness", "support_residual_excess", "active"]]
        write_tsv(t, f"{KEY}_B.tsv", head(
            "B", f"the {len(t):,} scoreable pair x window frames.",
            "time: window center (h). closeness_observed: closeness of the pair in the window (y axis). null_q99: 99th percentile of its "
            "1,000 null draws (x axis). null_mean: null mean.",
            "active: closeness >= null q99, >= 0.30, excess over the null mean >= 0.10 and support-trend residual >= 0.02 (black points)."))
        print(f"{KEY} B: {len(t):,} frames, {int(t.active.sum())} active")
    if f"{KEY}_C" in names:
        emit(f"{KEY}_C", R.regsim_example(f, i))
        e = f[f["pair_id"] == PAIR].sort_values("time")
        ii = i[i["pair_id"] == PAIR].iloc[0]
        t = e[["pair_id", "frame_id", "time", "closeness_observed", "null_mean", "null_sd", "null_q99", "active"]]
        write_tsv(t, f"{KEY}_C.tsv", head(
            "C", "AAF1 and AP2XI-5 in each of the 24 windows of 60 min (started every 15 min).",
            "time: window center (h). closeness_observed: closeness (black line). null_mean, null_sd: the gray band (mean +- SD). "
            "null_q99: the dashed line. active: the window is active (filled point, shaded).",
            f"The pair: active in {int(ii['active_windows'])} of {int(ii['scoreable_windows'])} windows "
            f"({ii['temporal_state']}), integrated closeness {ii['closeness_observed']:.6f}, core pair {bool(ii['core_member'])}."))
        print(f"{KEY} C: {PAIR}, {int(t.active.sum())} active windows of {len(t)}")
