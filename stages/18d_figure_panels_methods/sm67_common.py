"""Shared style, constants and loaders of the network-construction, sweep and consensus panels.

Code from the figure scripts of the paper (supp/scripts/sm67_common.py, see src/tgrn_paper/NOTICE).
The style, the constants and the drawing helpers are unchanged. The changes:

- The inputs are the outputs of stages 18a (the grn_* source data) and 11, and files in data/.
- The style is applied by setup(), at the start of each figure, not at import.
- letter() draws nothing when LETTERS is False. The page layout adds the panel letters.
- load_front() takes the front flags of stage 11 (through the grid table of stage 18a) and checks
  them. The original found the front again from the score tables. Stage 11 does that.
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

from tgrn_paper.figures.fonts import setup_matplotlib
from tgrn_paper.figures.palette import ACT, ACT_TINT, REP, REP_TINT  # noqa: F401  (activation blue, repression red)

# ---------------------------------------------------------------- inputs (read only)
ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
CACHE = ROOT / "outputs" / "18a_seminar_grn_caches"          # the grn_* source data of stage 18a
DE_DIR = DATA / "de" / "pooled20"
CNR_TABLE = str(DATA / "cnr" / "network_CnR_2026-08-11_nodups_q{q}_fe1.0.csv.gz")
GENES = DATA / "common" / "genes.tsv.gz"
CONS50_RUN_DIR = DATA / "consensus" / "front_rea__cons50"      # consensus network (50%)
LETTERS = True                 # panel letters of the original figure (False for the panels)

# ---------------------------------------------------------------- grid / setting
REP_SET = dict(q="0.075", lfc=0.25, pct=0.05, crci=95)     # representative setting
Q_LEVELS = ["0.025", "0.05", "0.075", "0.10", "0.125"]
L_LEVELS = [0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5]
P_LEVELS = [0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09]
C_LEVELS = [95, 100]
N_FRONT = 61

# manuscript labels (mathtext); never the code names q/lfc/pct/crci on a figure
LAB = dict(
    q="peak-call $q$",
    lfc="effect-size floor $L$",
    pct="detection floor $P$",
    crci="low-signal trim $c$",
)
SYM = dict(q="$q$", lfc="$L$", pct="$P$", crci="$c$")
OBJ_LAB = dict(cl_reach="reach", nb_stability="one-step stability", mlr_rnative_pooled="GO recall")


def fmt_level(key, v):
    if key == "q":
        return str(v)
    if key == "crci":
        return f"{int(v)}"
    return f"{float(v):g}"


# ---------------------------------------------------------------- colors
COL_TEXT = "#222222"
COL_MUTED = "#666666"
COL_GRID = "#8c8c8c"          # neutral points (all networks)
COL_LIGHT = "#e4e7ea"
COL_RING = "#000000"          # representative setting: black open ring / box (white halo underneath)
COL_FRONT = "#c4501a"         # Pareto front members (Fig 3 orange)
COL_DOMINATED = "#b9c0c3"     # dominated networks (Fig 3 gray)
COL_MIN = "#6a3d9a"           # the minimum in the one-step stability diagram
COL_SEQ = "#0072B2"           # single-series blue
COL_SEQ_LIGHT = "#56B4E9"
COL_KEPT = COL_FRONT          # consensus "kept" color: the front orange
COL_KEPT_OFF = "#b0b6ba"

# Figure 1/2 phase palette and RH phase boundaries (h)
PHASE_COL = {"G1a": "#4a3aa7", "G1b": "#2a78d6", "S": "#1baf7a", "M": "#eda100", "C": "#e34948"}
PHASES5 = [("G1a", 0.0, 1.6), ("G1b", 1.6, 3.7), ("S", 3.7, 4.9), ("M", 4.9, 5.6), ("C", 5.6, 6.0)]

FIG_W = 7.2                    # full page width (in)

RC = {
    "font.size": 6.5, "axes.titlesize": 6.8, "axes.labelsize": 6.5,
    "xtick.labelsize": 6, "ytick.labelsize": 6, "legend.fontsize": 6,
    "axes.titleweight": "normal",
    "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.minor.width": 0.4, "ytick.minor.width": 0.4,
    "xtick.major.size": 2, "ytick.major.size": 2, "xtick.minor.size": 1.2, "ytick.minor.size": 1.2,
    "xtick.major.pad": 1.5, "ytick.major.pad": 1.5,
    "axes.edgecolor": COL_TEXT, "text.color": COL_TEXT, "axes.labelcolor": COL_TEXT,
    "xtick.color": COL_TEXT, "ytick.color": COL_TEXT,
    "axes.labelpad": 2.0, "axes.titlepad": 3.0,
    "legend.frameon": False, "legend.handlelength": 1.2, "legend.borderaxespad": 0.2,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.facecolor": "white", "axes.facecolor": "white",
}


def setup():
    """Arial and the style of these figures. Returns pyplot."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    setup_matplotlib(RC)
    return plt


def letter(fig, x_in, y_in, s, H, size=8, box=False):
    """Capital panel letter at (x_in, y_in) inches from the bottom-left of a figure of height H."""
    if not LETTERS:
        return
    fig.text(x_in / FIG_W, y_in / H, s.upper(), fontsize=size, fontweight="bold", ha="left", va="top",
             bbox=dict(boxstyle="square,pad=0.18", fc="white", ec="none") if box else None)


def ring(ax, x, y, s=36, lw=1.1, z=6, halo=True):
    """Representative setting: black open ring, on a thin white halo so it reads on dense points."""
    if halo:
        ax.scatter([x], [y], s=s, facecolor="none", edgecolor="white", lw=lw + 1.2, zorder=z)
    ax.scatter([x], [y], s=s, facecolor="none", edgecolor=COL_RING, lw=lw, zorder=z + 0.1)


def phase_of(t):
    for name, a, b in PHASES5:
        if a <= t < b or (name == "C" and t == 6.0):
            return name
    raise ValueError(t)


def gene_names():
    g = pd.read_csv(GENES, sep="\t", usecols=["gene_id", "name"])
    return g.set_index("gene_id")["name"]


def gene_label(gid, names):
    n = names.get(gid)
    return n if isinstance(n, str) and n else gid


def window_center_h(interval):
    """'interval_3:150m_to_210m|KD_vs_WT' -> 3.0 (window center in hours, modulo 6)."""
    start = int(interval.split(":")[1][:3])
    return round(((start + 30) / 60) % 6, 2)


def window_span(interval):
    s = interval.split(":")[1].split("|")[0]
    a, b = s.replace("m", "").split("_to_")
    return f"{int(a)}–{int(b)} min"


def span_of_center(t):
    """The span of the 1 h window centered at t (h), as window_span writes it: 3.0 -> '150–210 min'."""
    a = int(round(t * 60 - 30)) % 360
    return f"{a}–{(a + 60) % 360} min"


def load_grid():
    """630-row grid table (grn_s3_grid5.csv of stage 18a)."""
    d = pd.read_csv(CACHE / "grn_s3_grid5.csv", dtype={"q": str})
    d["rep"] = ((d.q == REP_SET["q"]) & (d.lfc == REP_SET["lfc"]) & (d.pct == REP_SET["pct"])
                & (d.crci == REP_SET["crci"]))
    assert len(d) == 630 and d.rep.sum() == 1
    assert d.groupby(["q", "lfc", "pct", "crci"]).size().eq(1).all()
    assert sorted(d.q.unique(), key=float) == Q_LEVELS
    return d


def grid_params_table(d):
    """Key columns for supporting tables (manuscript names, no run ids)."""
    t = pd.DataFrame(dict(peak_call_q=d.q.astype(float), effect_size_floor_L=d.lfc,
                          detection_floor_P=d.pct, low_signal_trim_c=d.crci))
    return t


def load_network_wide(run_dir):
    """Wide network table: index (time 'time_3.00h', factor), one column per target gene,
    weight omega = -Qbar s where an edge exists, NaN elsewhere."""
    d = pd.read_csv(Path(run_dir) / "network_wide.csv.gz")
    return d.rename(columns={"source_ids": "factor"}).set_index(["time", "factor"])


def load_front():
    """The 630-row grid table (load_grid) with the front flag `on_front` of stage 11.

    Stage 18a copies the flag from outputs/11_pareto_front/fig3c_pareto_points.csv. Stage 11 finds
    the non-dominated set of the three objectives again from the score tables and checks it against
    the front list. Here the flag is checked against that file and the count of members."""
    d = load_grid()
    pts = pd.read_csv(ROOT / "outputs" / "11_pareto_front" / "fig3c_pareto_points.csv").set_index("run_id")
    assert set(pts.index) == set(d.run_id) and len(pts) == 630
    assert (pts.loc[d.run_id, "on_front"].to_numpy(bool) == d.on_front.to_numpy(bool)).all()
    assert int(d.on_front.sum()) == N_FRONT
    return d.copy()
