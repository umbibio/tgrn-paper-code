"""Stage 17a (five supplementary tables): run the stage and compare its outputs with the references.

Run: uv run python -m unittest discover -s tests
The test is skipped when the inputs are not in data/, when the 21 run records of stage 05 are not in
outputs/05_pooled_de/, or when the uv environment is not active. The test does not run stage 05,
because stage 05 takes about 70 minutes and needs R. The test takes about 75 seconds.
"""
from __future__ import annotations

import importlib.util
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STAGE = ROOT / "stages" / "17a_tables_bundled"
KEYS = ["de_windows", "pooled_de_files", "de_summary", "consensus_edges", "binding_response"]
INPUTS = ["data/cnr/network_CnR_2026-08-11_nodups_q0.075_fe1.0.csv.gz", "data/cnr/TSS_1000bpUp_1000bpDown.bed",
          "data/consensus/front_rea__cons50/network_wide.csv.gz",
          "data/consensus/front_rea__cons50/consensus/support.csv.gz",
          "data/sra/sra_accessions_PRJNA1573244.tsv"] + [f"data/reference/{k}.xlsx" for k in KEYS]
POOLED = sorted((ROOT / "data/de/pooled20").glob("*.nodupsPureCCA.de_pooled_*.csv.gz"))
RUNS = sorted((ROOT / "outputs/05_pooled_de").glob("*.nodupsPureCCA.run.json"))
MISSING = [p for p in INPUTS if not (ROOT / p).is_file()] + ([] if len(POOLED) == 42 else ["data/de/pooled20/"])
NO_ENV = [m for m in ("pandas", "scipy", "openpyxl", "xlsxwriter") if importlib.util.find_spec(m) is None]


@unittest.skipIf(MISSING, f"{len(MISSING)} input(s) not in data/, first: {MISSING[:1]}")
@unittest.skipIf(len(RUNS) != 21, f"stage 05 run records: {len(RUNS)} of 21 in outputs/05_pooled_de/ (run stage 05)")
@unittest.skipIf(NO_ENV, f"not in the uv environment (missing {', '.join(NO_ENV)})")
class Stage17aTest(unittest.TestCase):
    def test_outputs_match_references(self):
        for script in ("run.py", "verify.py"):
            r = subprocess.run([sys.executable, str(STAGE / script)], cwd=ROOT, capture_output=True, text=True)
            self.assertEqual(r.returncode, 0, f"{script}\n{r.stdout}\n{r.stderr}")
        self.assertIn("PASS", r.stdout)


if __name__ == "__main__":
    unittest.main()
