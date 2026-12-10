"""Stage 17a (five supplementary tables): run the stage and compare its outputs with the references.

Run: uv run python -m unittest discover -s tests
The test is skipped when the inputs are not in data/ (core bundle) or when the uv environment is not
active. The stage reads the bundled run records of stage 05 (data/de/pooled20_runs/), so the test does
not need a run of stage 05. The test takes about 75 seconds.
"""
from __future__ import annotations

import importlib.util
import subprocess
import sys
import unittest
from pathlib import Path

from stage_inputs import manifest_inputs, skip_reason

ROOT = Path(__file__).resolve().parents[1]
STAGE = ROOT / "stages" / "17a_tables_bundled"
KEYS = ["de_windows", "pooled_de_files", "de_summary", "consensus_edges", "binding_response"]
INPUTS = ["data/cnr/network_CnR_2026-08-11_nodups_q0.075_fe1.0.csv.gz", "data/cnr/TSS_1000bpUp_1000bpDown.bed",
          "data/consensus/front_rea__cons50/network_wide.csv.gz",
          "data/consensus/front_rea__cons50/consensus/support.csv.gz",
          "data/sra/sra_accessions_PRJNA1573244.tsv"] + [f"data/reference/{k}.xlsx" for k in KEYS] + \
    manifest_inputs(("data/de/pooled20/", "data/de/pooled20_runs/"))
SKIP = skip_reason(INPUTS)
NO_ENV = [m for m in ("pandas", "scipy", "openpyxl", "xlsxwriter") if importlib.util.find_spec(m) is None]


@unittest.skipIf(SKIP, SKIP)
@unittest.skipIf(NO_ENV, f"not in the uv environment (missing {', '.join(NO_ENV)})")
class Stage17aTest(unittest.TestCase):
    def test_outputs_match_references(self):
        self.assertEqual(sum("/pooled20/" in p for p in INPUTS), 42)
        self.assertEqual(sum("/pooled20_runs/" in p for p in INPUTS), 21)
        for script in ("run.py", "verify.py"):
            r = subprocess.run([sys.executable, str(STAGE / script)], cwd=ROOT, capture_output=True, text=True)
            self.assertEqual(r.returncode, 0, f"{script}\n{r.stdout}\n{r.stderr}")
        self.assertIn("PASS", r.stdout)


if __name__ == "__main__":
    unittest.main()
