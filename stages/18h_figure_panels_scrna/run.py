"""Stage 18h: the data panels of the single-cell Supplementary Methods figures, with their plotted data.

Figures (outputs/18h_figure_panels_scrna/):

  supp_scrna_qc   "Single-cell RNA-seq processing"
  supp_clock      "Cell-cycle clock"
  supp_density    "Cell-cycle density and deviation from WT"
  supp_profiles   "Expression and accessibility profiles"

Each panel gives <figure>_<panel>.pdf, <figure>_<panel>.png and one or more TSV files of the plotted
values, with "#" lines that describe the columns. A plotly panel also gives <figure>_<panel>.json.
The README of the stage lists the panels and the panels that are not made.

Most panels are a region of a larger figure of the original build. The stage draws that figure at
its full size with the original code, then writes the region of the panel. The page layout (panel
letters, placement, scale) is not in this repository.

Reads data/ (core part) and the outputs of stage 17c. It does not need the scrna part. The
matplotlib panels do not need Chrome. The plotly panels need Chrome for their images (see
docs/MAINTAINERS.md); with --no-images the stage writes their JSON and TSV files only.

Run: uv run python stages/18h_figure_panels_scrna/run.py [--panel NAME ...] [--no-images]
"""
from __future__ import annotations

import argparse
import importlib
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import common  # noqa: E402

#: The figure modules, in the order of the run.
MODULES = ["fig_scrna_qc", "fig_clock", "fig_density", "fig_profiles"]


def load_modules() -> list:
    return [importlib.import_module(m) for m in MODULES]


def expand(mods, names: list[str] | None) -> list[str]:
    """Panel names, from panel names, short panel names or figure keys."""
    panels = [p for m in mods for p in m.PANELS]
    if not names:
        return panels
    out = []
    for n in names:
        hits = [p for p in panels if p == n or p.startswith(n + "_")]
        if not hits:
            keys = [m.KEY for m in mods]
            raise SystemExit(f"unknown panel or figure: {n}. Choose from: {', '.join(keys + panels)}")
        out += [p for p in hits if p not in out]
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", action="append", metavar="NAME",
                    help="make only this panel or figure (repeat for more), for example supp_clock_F or supp_density")
    ap.add_argument("--no-images", action="store_true", help="write the TSV and JSON files only, no PDF or PNG")
    ap.add_argument("--items", metavar="DIR", help=argparse.SUPPRESS)   # maintainers: full figures, see NOTES.md
    args = ap.parse_args(argv)
    mods = load_modules()
    names = expand(mods, args.panel)
    panels = {p: v for m in mods for p, v in m.PANELS.items()}
    item_dpi = {k: v for m in mods for k, v in getattr(m, "ITEM_DPI", {}).items()}
    common.RUN.update(names=names, images=not args.no_images, items=args.items, panels=panels,
                      item_dpi=item_dpi)
    common.OUT.mkdir(parents=True, exist_ok=True)

    import matplotlib

    from tgrn_paper.figures.fonts import mpl_family, ttf_path
    print(f"matplotlib {matplotlib.__version__}; font {mpl_family()} ({ttf_path() or 'not found'})")
    t0 = time.time()
    for m in mods:
        mine = [n for n in names if n in m.PANELS]
        if mine:
            m.make(mine)
    print(f"wrote {common.OUT.relative_to(common.ROOT)}/ in {time.time() - t0:.0f} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
