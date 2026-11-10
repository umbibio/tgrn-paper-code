"""Stage 18a (network caches of SM6 and SM7): run the stage and compare its outputs with the references.

Run: uv run python -m unittest discover -s tests
The test is skipped when the inputs are not in data/ or the uv environment is not active.
It runs stage 11 first, because stage 18a reads its front flags.
"""
from __future__ import annotations

import csv
import importlib.util
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STAGES = ROOT / "stages"
PREFIXES = ("data/grid5/", "data/fronts/", "data/consensus/", "data/cnr/", "data/common/", "data/de/pooled20/",
            "data/reference/seminar/grn_")
with open(ROOT / "data/INPUTS_MANIFEST.tsv", newline="") as f:
    INPUTS = [r["path"] for r in csv.DictReader(f, delimiter="\t") if r["path"].startswith(PREFIXES)]
MISSING = [p for p in INPUTS if not (ROOT / p).is_file()]
NO_ENV = [m for m in ("pandas", "scipy", "xlsxwriter") if importlib.util.find_spec(m) is None]


@unittest.skipIf(MISSING, f"{len(MISSING)} input(s) not in data/, first: {MISSING[:1]}")
@unittest.skipIf(NO_ENV, f"not in the uv environment (missing {', '.join(NO_ENV)})")
class Stage18aTest(unittest.TestCase):
    def test_outputs_match_references(self):
        for script in ("11_pareto_front/run.py", "18a_seminar_grn_caches/run.py", "18a_seminar_grn_caches/verify.py"):
            r = subprocess.run([sys.executable, str(STAGES / script)], cwd=ROOT, capture_output=True, text=True)
            self.assertEqual(r.returncode, 0, f"{script}\n{r.stdout}\n{r.stderr}")
        self.assertIn("PASS", r.stdout)


if __name__ == "__main__":
    unittest.main()
