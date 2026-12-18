"""Stage 18e: the data panels of the gene-community figures, with their plotted data.

Panels (outputs/18e_figure_panels_communities/), by group module (panels_*.py):

  Fig 3E  regulator similarity: the fingerprint overview of HDAC3 and MORC, with one similarity circle
  Fig 3F  the gene fingerprint schematic
  Fig 4   the gene communities: A (community timing and enrichment), B (peak wheel and annotation
          cards), C, F, H (community details), D (ROP65 network)
  Fig 5A  regulator similarity over time: the similarity networks of the six 1 h blocks
  supp_clustering, supp_annotator, supp_regulator_similarity: the data panels of these
          Supplementary Methods figures

Each panel gives its image (PDF and PNG, unless --no-images) and the plotted values. A plotly panel
also gives <panel>.json, the full figure (traces, shapes, text, layout) as the original build wrote
it. The TSV files start with "#" lines that describe the columns.

Reads data/ and the outputs of stages 17d and 17e for some panels. The plotly panels need Chrome for
the images (kaleido). With --no-images the stage writes the JSON and TSV files only.

Run: uv run python stages/18e_figure_panels_communities/run.py [--panel NAME ...] [--no-images]
"""
from __future__ import annotations

import argparse
import importlib
import os
import sys
import tempfile
import time
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "matplotlib-tgrn"))

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import common  # noqa: E402


def groups() -> list:
    """The panel modules (panels_*.py), in their ORDER."""
    mods = [importlib.import_module(p.stem) for p in sorted(HERE.glob("panels_*.py"))]
    return sorted(mods, key=lambda m: (m.ORDER, m.__name__))


def all_panels(mods) -> dict[str, object]:
    out = {}
    for m in mods:
        for p in m.PANELS:
            assert p not in out, f"panel {p} in two modules"
            out[p] = m
    return out


def expand(names: list[str] | None, panels: dict) -> list[str]:
    """Panel names from panel names or prefixes (fig4, supp_clustering)."""
    if not names:
        return list(panels)
    out = []
    for n in names:
        hits = [p for p in panels if p == n or p.startswith(n)]
        if not hits:
            raise SystemExit(f"unknown panel: {n}. Choose from: {', '.join(panels)}")
        out += [p for p in hits if p not in out]
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", action="append", metavar="NAME",
                    help="make only this panel, or the panels that start with NAME (repeat for more), "
                         "for example fig4b or supp_clustering")
    ap.add_argument("--no-images", action="store_true", help="write the JSON and TSV files only, no PDF or PNG")
    ap.add_argument("--items", metavar="DIR", help=argparse.SUPPRESS)   # maintainers: full figures, see NOTES.md
    args = ap.parse_args(argv)
    mods = groups()
    panels = all_panels(mods)
    names = expand(args.panel, panels)
    common.RUN.update(images=not args.no_images, items=args.items)
    common.OUT.mkdir(parents=True, exist_ok=True)

    import matplotlib
    import plotly

    from tgrn_paper.figures.fonts import measure_font
    print(f"plotly {plotly.__version__}, matplotlib {matplotlib.__version__}; font {measure_font()}")
    t0 = time.time()
    for m in mods:
        want = [n for n in names if panels[n] is m]
        if want:
            t1 = time.time()
            m.make(set(want))
            print(f"  [{m.__name__}] {', '.join(want)}: {time.time() - t1:.0f} s")
    print(f"wrote {common.OUT.relative_to(common.ROOT)}/ in {time.time() - t0:.0f} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
