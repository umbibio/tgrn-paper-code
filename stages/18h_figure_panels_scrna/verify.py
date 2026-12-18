"""Stage 18h: compare the panels in outputs/18h_figure_panels_scrna/ with the panel data of the original
figure builds (data/reference/figures/ and data/supp_figures/).

- Each TSV file reads whole with the documented read (comment="#").
- The plotted values of each panel against the tables of the original build, value by value (the
  check module of each figure lists its comparisons).
- Unless --no-images: each PDF and PNG file is there and each PNG has the size of its panel.

Run: uv run python stages/18h_figure_panels_scrna/verify.py [--no-images]
"""
from __future__ import annotations

import argparse
import importlib
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import common  # noqa: E402

#: The check modules, one per figure module of run.py.
CHECKS = ["checks_scrna_qc", "checks_clock", "checks_density", "checks_profiles"]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--no-images", action="store_true", help="do not check the PDF and PNG files")
    args = ap.parse_args(argv)
    bad: list[str] = []
    notes: list[str] = []
    if not common.OUT.is_dir():
        print(f"FAIL {common.OUT.relative_to(common.ROOT)}: missing, run run.py first")
        return 1
    tsvs = sorted(common.OUT.glob("*.tsv"))
    for p in tsvs:
        try:
            common.read_tsv(p.name)
        except Exception as e:          # noqa: BLE001
            bad.append(f"{p.name}: {e}")
    notes.append(f"{len(tsvs)} TSV files read whole with comment='#'")
    for name in CHECKS:
        mod = importlib.import_module(name)
        b, n = mod.check(not args.no_images)
        bad += b
        notes += n
        if not args.no_images:
            common.check_images(mod.SIZES, bad, notes)
    for n in notes:
        print(n)
    for b in bad:
        print(f"FAIL {b}")
    if bad:
        print(f"FAIL: {len(bad)} problem(s)")
        return 1
    print("PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
