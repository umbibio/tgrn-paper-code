"""Stage 18e: compare the panels in outputs/18e_figure_panels_communities/ with the panel data of the
original figure builds (data/reference/figures/).

Each check module (checks_*.py) compares the panels of one group: the figure JSON of each plotly
panel, value by value (numbers to a relative difference of 1e-12 unless the module states another
tolerance), and the TSV files with the tables of the original build. It also checks that each PDF
and PNG file is there and that each PNG has the size of its panel. It reports which images have the
same bytes as the images of the original build. A difference in the image bytes is not a failure.

Run: uv run python stages/18e_figure_panels_communities/verify.py [--no-images] [--panel NAME ...]
"""
from __future__ import annotations

import argparse
import importlib
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--no-images", action="store_true", help="do not check the PDF and PNG files")
    ap.add_argument("--panel", action="append", metavar="NAME", help="check only these panels (prefixes)")
    args = ap.parse_args(argv)
    mods = sorted((importlib.import_module(p.stem) for p in sorted(HERE.glob("checks_*.py"))),
                  key=lambda m: (m.ORDER, m.__name__))
    failures = []
    for m in mods:
        names = [p for p in m.PANELS if not args.panel or any(p.startswith(n) for n in args.panel)]
        if not names:
            continue
        bad, notes = m.check(set(names), images=not args.no_images)
        print(f"[{m.__name__}] {', '.join(names)}")
        for n in notes:
            print(f"  {n}")
        for b in bad:
            print(f"  FAIL {b}")
        failures += bad
    if failures:
        print(f"FAIL: {len(failures)} problem(s)")
        return 1
    print("PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
