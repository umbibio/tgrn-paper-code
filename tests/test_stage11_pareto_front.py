"""Stage 11 (Pareto front): run the stage and compare its outputs with the references.

Run: uv run python -m unittest discover -s tests
The test is skipped when the inputs are not in data/ or the uv environment is not active.
"""
from __future__ import annotations

import importlib.util
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STAGE = ROOT / "stages" / "11_pareto_front"
INPUTS = ["data/grid5/scores.tsv", "data/grid5/scores_grid.tsv", "data/fronts/front_rea.txt",
          "data/reference/rea_pareto_front.xlsx", "data/reference/fig3_scores.csv"]
MISSING = [p for p in INPUTS if not (ROOT / p).is_file()]
NO_ENV = [m for m in ("pandas", "openpyxl", "xlsxwriter") if importlib.util.find_spec(m) is None]


@unittest.skipIf(MISSING, f"inputs not in data/: {', '.join(MISSING)}")
@unittest.skipIf(NO_ENV, f"not in the uv environment (missing {', '.join(NO_ENV)})")
class Stage11Test(unittest.TestCase):
    def test_outputs_match_references(self):
        for script in ("run.py", "verify.py"):
            r = subprocess.run([sys.executable, str(STAGE / script)], cwd=ROOT, capture_output=True, text=True)
            self.assertEqual(r.returncode, 0, f"{script}\n{r.stdout}\n{r.stderr}")
        self.assertIn("PASS", r.stdout)


if __name__ == "__main__":
    unittest.main()
