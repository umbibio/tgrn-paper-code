"""Stage 18b (per-seed DE of AP2XII-8, SM5): run the stage and compare its outputs with the references.

Run: uv run python -m unittest discover -s tests
The test is skipped when the inputs are not in data/, the uv environment is not active, or Rscript
with limma and edgeR is not available (set RSCRIPT to choose the executable). It takes about 4 minutes.
"""
from __future__ import annotations

import csv
import importlib.util
import os
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STAGE = ROOT / "stages" / "18b_de_perseed_ap2xii8"
PREFIXES = ("data/scrna/", "data/de/pooled20/", "data/reference/seminar/AP2XII-8.stage5_")
with open(ROOT / "data/INPUTS_MANIFEST.tsv", newline="") as f:
    INPUTS = [r["path"] for r in csv.DictReader(f, delimiter="\t") if r["path"].startswith(PREFIXES)
              and ("/RH_221220.WT." in r["path"] or "/AP2XII-8_RH.KD.2h." in r["path"]
                   or "/AP2XII-8.stage5_" in r["path"])]
MISSING = [p for p in INPUTS if not (ROOT / p).is_file()]
NO_ENV = [m for m in ("pandas", "scipy", "anndata") if importlib.util.find_spec(m) is None]


def r_ready() -> bool:
    try:
        r = subprocess.run([os.environ.get("RSCRIPT", "Rscript"), "-e",
                            "suppressPackageStartupMessages({library(limma); library(edgeR)})"],
                           capture_output=True, text=True)
    except OSError:
        return False
    return r.returncode == 0


@unittest.skipIf(MISSING, f"{len(MISSING)} input(s) not in data/, first: {MISSING[:1]}")
@unittest.skipIf(NO_ENV, f"not in the uv environment (missing {', '.join(NO_ENV)})")
@unittest.skipUnless(r_ready(), "Rscript with limma and edgeR not found (set RSCRIPT)")
class Stage18bTest(unittest.TestCase):
    def test_outputs_match_references(self):
        for script in ("run.py", "verify.py"):
            r = subprocess.run([sys.executable, str(STAGE / script)], cwd=ROOT, capture_output=True, text=True)
            self.assertEqual(r.returncode, 0, f"{script}\n{r.stdout}\n{r.stderr}")
        self.assertIn("PASS", r.stdout)


if __name__ == "__main__":
    unittest.main()
