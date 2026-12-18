"""Stage 17e (three tables on the functional annotation of the gene communities): run the stage and
compare its outputs with the references.

Run: uv run python -m unittest discover -s tests
The test is skipped when the inputs are not in data/ (core bundle) or when the uv environment is not
active. It takes about 30 seconds.
"""
from __future__ import annotations

import importlib.util
import subprocess
import sys
import unittest
from pathlib import Path

from stage_inputs import manifest_inputs, skip_reason

ROOT = Path(__file__).resolve().parents[1]
STAGES = ROOT / "stages"
KEYS = ["annotator_calls", "community_compositions", "community_summaries"]
RUN = "data/consensus/front_rea__cons50"
ARM = "ml_rea_dtc_eunone_lkaverage_cons"
INPUTS = sorted(set(
    manifest_inputs(("data/annotation/",))
    + [f"data/reference/{k}.xlsx" for k in KEYS]
    + [f"{RUN}/clusters/{ARM}/labels.csv.gz", f"{RUN}/clusters/{ARM}/clusters.csv",
       f"{RUN}/go/{ARM}/enrichment.csv.gz", "data/common/gene_sets.tsv"]))
SKIP = skip_reason(INPUTS)
NO_ENV = [m for m in ("pandas", "scipy", "openpyxl", "xlsxwriter", "pyarrow") if importlib.util.find_spec(m) is None]


@unittest.skipIf(SKIP, SKIP)
@unittest.skipIf(NO_ENV, f"not in the uv environment (missing {', '.join(NO_ENV)})")
class Stage17eTest(unittest.TestCase):
    def test_outputs_match_references(self):
        self.assertEqual(sum(p.startswith("data/annotation/") for p in INPUTS), 13)   # 9 of stage 17e, 4 more of stage 18e
        for script in ["17e_tables_annotation/run.py", "17e_tables_annotation/verify.py"]:
            r = subprocess.run([sys.executable, str(STAGES / script)], cwd=ROOT, capture_output=True, text=True)
            self.assertEqual(r.returncode, 0, f"{script}\n{r.stdout}\n{r.stderr}")
        self.assertIn("PASS", r.stdout)


if __name__ == "__main__":
    unittest.main()
