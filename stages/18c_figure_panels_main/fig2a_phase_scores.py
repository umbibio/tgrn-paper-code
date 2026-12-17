"""The parts of the phase-score module of Fig 2A that draw the stored scores (see src/tgrn_paper/NOTICE).

Code from fig2/scripts/phase_scores.py of the figure scripts. The original also computed the
scores: sc-type marker scores of the five cell-cycle phases (sclab) from the filtered scRNA-seq
objects, fitted against cell-cycle time with a periodic spline. That part needs the scrna bundle
and sclab, so it is not here. Stage 18c reads the stored scores (data/scrna/phase_scores/).
"""
from __future__ import annotations

import numpy as np

CC_PHASES = ("G1a", "G1b", "S", "M", "C")
CC_COLORS = {
    "G1a": "#4a3aa7",   # violet
    "G1b": "#2a78d6",   # blue
    "S":   "#1baf7a",   # aqua
    "M":   "#eda100",   # yellow
    "C":   "#e34948",   # red
}
PERIOD = 6.0


def band_alpha(Y, vmax=None):
    """Clip at 0 and divide by one shared maximum -> per-phase opacity in [0, 1].

    This is `clip_negative=True, normalize="global"` from the notebook's polar
    renderer.  Pass `vmax` to share the scale across several samples.
    """
    Y = np.clip(np.asarray(Y, float), 0.0, None)
    if vmax is None:
        vmax = float(Y.max())
    assert vmax > 0, "all phase scores are <= 0"
    return np.clip(Y / vmax, 0.0, 1.0), float(vmax)


# ---------------------------------------------------------------------------
# summaries (arg-max arcs for the key panel's labels; overlap for the log)
# ---------------------------------------------------------------------------
def dominant(Y):
    """(index of the highest-scoring phase, its value) at every grid point."""
    Y = np.asarray(Y, float)
    idx = Y.argmax(axis=1)
    return idx, Y[np.arange(len(idx)), idx]


def segments(grid, Y, period=PERIOD):
    """Contiguous arg-max arcs, merged across the 0 h / 6 h seam.

    Returns a list of `(phase_index, t_start, t_end, t_mid)`, one entry per arc,
    with `t_end` possibly exceeding `period` for the arc that wraps.
    """
    idx, _ = dominant(Y)
    idx = idx[:-1] if np.isclose(grid[-1] - grid[0], period) else idx   # drop the duplicated seam point
    g = grid[:len(idx)]
    step = period / len(idx)

    breaks = [0] + list(np.flatnonzero(np.diff(idx)) + 1)
    runs = [(idx[b], g[b], g[e - 1] + step)
            for b, e in zip(breaks, breaks[1:] + [len(idx)])]
    if len(runs) > 1 and runs[0][0] == runs[-1][0]:      # close the seam
        first, last = runs[0], runs.pop()
        runs[0] = (first[0], last[1] - period, first[2])
    return [(p, a, b, (a + b) / 2.0) for p, a, b in runs]


def peaks(grid, A):
    """`{phase: (t_peak, alpha_peak)}` -- where each band is at its brightest."""
    return {p: (float(grid[A[:, i].argmax()]), float(A[:, i].max()))
            for i, p in enumerate(CC_PHASES)}


def report_overlap(grid, A, label=""):
    """Print how much adjacent phase bands actually overlap.  Returns the rows.

    Two numbers per boundary: the opacity both neighbours share where their
    curves cross (a hand-over at 0.8/0.8 is a wide overlap, one at 0.1/0.1 is a
    gap), and a Jaccard overlap `sum(min) / sum(max)` over the whole cycle.
    """
    A = np.asarray(A, float)
    n = len(CC_PHASES)
    idx = A.argmax(axis=1)
    rows = []
    for i in range(n):
        j = (i + 1) % n
        # crossing = where the arg-max hands over from phase i to phase i+1
        hits = [k + 1 for k in range(len(grid) - 1) if idx[k] == i and idx[k + 1] == j]
        t_cross = float(grid[hits[0]]) if hits else float("nan")
        a_cross = float(A[hits[0], i]) if hits else float("nan")
        b_cross = float(A[hits[0], j]) if hits else float("nan")
        inter = np.minimum(A[:, i], A[:, j]).sum()
        union = np.maximum(A[:, i], A[:, j]).sum()
        rows.append(dict(a=CC_PHASES[i], b=CC_PHASES[j], t_cross=t_cross,
                         alpha_a=a_cross, alpha_b=b_cross,
                         jaccard=float(inter / union) if union else 0.0))
    lit = (A >= 0.25).sum(axis=1)
    print(f"phase-score overlap{' (' + label + ')' if label else ''}:")
    for r in rows:
        print(f"    {r['a']:>3s} -> {r['b']:<3s} crossing t={r['t_cross']:.2f}h at "
              f"alpha {r['alpha_a']:.2f}/{r['alpha_b']:.2f}   "
              f"overlap(Jaccard)={r['jaccard']:.3f}")
    print(f"    fraction of the cycle with >= 2 bands at alpha >= 0.25: {(lit >= 2).mean():.2f}"
          f"   (>= 3: {(lit >= 3).mean():.2f})")
    return rows
