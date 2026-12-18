"""Checks of supp_regulator_similarity (Regulator similarity), panels A, B and C.

There is no table of the original build for these panels. The TSV files are compared with the source
tables in data/coregulation/ (equal to the 12th significant digit) and with the fixed values of the
figure caption (2026-10-25 draft). The full figures of the original build are checked with
run.py --items (see the README of the stage).
"""
from __future__ import annotations

import numpy as np

from panels_supp_regsim import KEY, PAIR, PANELS, load
from verify_common import check_images, compare_frames, read_tsv

ORDER = 80
# PNG size in px at 600 dpi: (w, h) of the panel in mm
SIZE_MM = {f"{KEY}_A": (84.0, 80.0), f"{KEY}_B": (86.0, 80.0), f"{KEY}_C": (174.0, 44.0)}


def fixed(bad: list[str], what: str, got, want) -> None:
    if got != want:
        bad.append(f"{what}: {got!r}, caption {want!r}")


def check(names: set[str], images: bool = True) -> tuple[list[str], list[str]]:
    bad, notes = [], []
    f, i, prm = load()
    fixed(bad, "params r_layer_transform", prm["r_layer_transform"], "sqrt")
    fixed(bad, "params B", prm["B"], 1000)
    if f"{KEY}_A" in names:
        t = read_tsv(f"{KEY}_A.tsv")
        sc = i[i["scoreable"]].reset_index(drop=True)
        bad += compare_frames(f"{KEY}_A.tsv", t, sc, cols=["pair_id", "dot", "norm_a", "norm_b", "closeness_observed",
                                                           "null_mean", "null_max", "excess_closeness",
                                                           "support_residual_excess", "core_member",
                                                           "shared_accepted_n", "shared_sign_agreement"])
        clo = 1 - (2 / np.pi) * np.arccos(t["cos_plus"].clip(upper=1))
        d = float((clo - t["closeness_observed"]).abs().max())
        if not d < 1e-6:
            bad.append(f"{KEY}_A: closeness from cos_plus differs from the stored closeness by {d:.3g}")
        ex = t[t["pair_id"] == PAIR].iloc[0]
        fixed(bad, "A scoreable pairs", len(t), 146)
        fixed(bad, "A pairs in total", len(i), 210)
        fixed(bad, "A core pairs", int(t["core_member"].sum()), 27)
        fixed(bad, "A cos+ of the example", f"{ex['cos_plus']:.3f}", "0.547")
        fixed(bad, "A closeness of the example", f"{ex['closeness_observed']:.3f}", "0.369")
        fixed(bad, "A shared accepted cells of the example", int(ex["shared_accepted_n"]), 5092)
        fixed(bad, "A same sign of the example (%)", f"{ex['shared_sign_agreement'] * 100:.0f}", "90")
        core_rule = (t["above_all_null"] & (t["closeness_observed"] >= 0.20) & (t["excess_closeness"] >= 0.15)
                     & (t["support_residual_excess"] >= 0.02))
        if not (core_rule == t["core_member"].astype(bool)).all():
            bad.append(f"{KEY}_A: the core rule of the caption does not give core_member")
        notes.append(f"{KEY}_A.tsv: {len(t)} pairs equal to integrated.csv.gz (rtol 1e-12). Closeness from cos+ "
                     f"within {d:.1g}. {int(t.above_all_null.sum())} pairs above all null replicates, "
                     f"{int(t.core_member.sum())} core pairs. Caption values match")
    if f"{KEY}_B" in names:
        t = read_tsv(f"{KEY}_B.tsv")
        s = f[f["scoreable"]].reset_index(drop=True)
        bad += compare_frames(f"{KEY}_B.tsv", t, s, cols=["pair_id", "frame_id", "time", "closeness_observed",
                                                          "null_mean", "null_q99", "excess_closeness",
                                                          "support_residual_excess", "active"])
        fixed(bad, "B pair x window frames", len(f), 5040)
        fixed(bad, "B scoreable frames", len(t), 3263)
        fixed(bad, "B active frames", int(t["active"].sum()), 377)
        rule = ((t["closeness_observed"] >= t["null_q99"]) & (t["closeness_observed"] >= 0.30)
                & (t["excess_closeness"] >= 0.10) & (t["support_residual_excess"] >= 0.02))
        n_rule = int((rule != t["active"].astype(bool)).sum())
        if n_rule:
            bad.append(f"{KEY}_B: the active rule of the caption differs from the stored call in {n_rule} frames")
        notes.append(f"{KEY}_B.tsv: {len(t):,} frames equal to pair_frames.csv.gz (rtol 1e-12). 377 active, "
                     f"active rule of the caption reproduces the stored call")
    if f"{KEY}_C" in names:
        t = read_tsv(f"{KEY}_C.tsv")
        e = f[f["pair_id"] == PAIR].sort_values("time").reset_index(drop=True)
        bad += compare_frames(f"{KEY}_C.tsv", t, e, cols=["frame_id", "time", "closeness_observed", "null_mean",
                                                          "null_sd", "null_q99", "active"])
        ii = i[i["pair_id"] == PAIR].iloc[0]
        fixed(bad, "C windows", len(t), 24)
        fixed(bad, "C active windows", int(t["active"].sum()), 18)
        fixed(bad, "C active windows (integrated)", int(ii["active_windows"]), 18)
        fixed(bad, "C scoreable windows", int(ii["scoreable_windows"]), 24)
        fixed(bad, "C temporal state", ii["temporal_state"], "persistent")
        fixed(bad, "C integrated closeness", f"{ii['closeness_observed']:.2f}", "0.37")
        fixed(bad, "C core pair", bool(ii["core_member"]), True)
        notes.append(f"{KEY}_C.tsv: 24 windows equal to pair_frames.csv.gz (rtol 1e-12). 18 of 24 active, "
                     f"persistent, closeness 0.37, core pair")
    if images:
        for n in sorted(names & set(PANELS)):
            w, h = SIZE_MM[n]
            b, nt = check_images(n, (w / 25.4 * 600, h / 25.4 * 600), scale=1.0)
            bad += b
            notes += nt
    return bad, notes
