"""Stage 05 (pooled DE): run the stage and compare its tables with the delivered tables.

Run: uv run python -m unittest discover -s tests
By default, the test runs the quick mode: one factor (AP2X-7), about 4 minutes. Set
TGRN_TEST_FULL=1 to run all 21 factors (about 1.5 hours). The test is skipped when the inputs are
not in data/ (it needs the core and the scrna bundles), the uv environment is not active, or Rscript with limma and edgeR is not available
(set RSCRIPT to choose the executable).
"""
from __future__ import annotations

import importlib.util
import os
import subprocess
import sys
import unittest
from pathlib import Path

from stage_inputs import manifest_inputs, skip_reason

ROOT = Path(__file__).resolve().parents[1]
STAGE = ROOT / "stages" / "05_pooled_de"
FULL = os.environ.get("TGRN_TEST_FULL") == "1"
MODE = [] if FULL else ["--quick"]
QUICK = "AP2X-7_RH.KD.2h.260110"
INPUTS = manifest_inputs(("data/scrna/tgrn_scrna.h5ad", "data/scrna/annotations/", "data/de/pooled20/"),
                         lambda p: FULL or p.endswith("/tgrn_scrna.h5ad") or "/RH_221220.WT." in p or f"/{QUICK}." in p)
SKIP = skip_reason(INPUTS)
NO_ENV = [m for m in ("pandas", "scipy", "anndata") if importlib.util.find_spec(m) is None]


def r_ready() -> bool:
    try:
        r = subprocess.run([os.environ.get("RSCRIPT", "Rscript"), "-e",
                            "suppressPackageStartupMessages({library(limma); library(edgeR)})"],
                           capture_output=True, text=True)
    except OSError:
        return False
    return r.returncode == 0


@unittest.skipIf(SKIP, SKIP)
@unittest.skipIf(NO_ENV, f"not in the uv environment (missing {', '.join(NO_ENV)})")
@unittest.skipUnless(r_ready(), "Rscript with limma and edgeR not found (set RSCRIPT)")
class Stage05Test(unittest.TestCase):
    def test_tables_match_delivered(self):
        for script in ("run.py", "verify.py"):
            r = subprocess.run([sys.executable, str(STAGE / script), *MODE], cwd=ROOT,
                               capture_output=True, text=True)
            self.assertEqual(r.returncode, 0, f"{script}\n{r.stdout}\n{r.stderr}")
        self.assertIn("PASS", r.stdout)


if __name__ == "__main__":
    unittest.main()
