"""Stage 17b (three CUT&RUN library tables): run the stage and compare its outputs with the references.

Run: uv run python -m unittest discover -s tests
The test is skipped when the inputs are not in data/ or when the uv environment is not active. The
test takes about 2 seconds.
"""
from __future__ import annotations

import importlib.util
import subprocess
import sys
import unittest
from pathlib import Path

from stage_inputs import manifest_inputs, skip_reason

ROOT = Path(__file__).resolve().parents[1]
STAGE = ROOT / "stages" / "17b_tables_cutrun"
KEYS = ["cutrun_samples", "cutrun_not_selected", "cutrun_selection_check"]
QC = [f"data/cnr/qc/macs2_peaks_2026-08-11_nodups_q{q}_fe1.0_all_peak_calling_qc.csv"
      for q in ("0.025", "0.05", "0.075", "0.10", "0.125")]
INPUTS = QC + ["data/cnr/all_PRJ_MJ_lab_metadata.tsv", "data/cnr/instrument_info.txt",
               "data/cnr/selected_CnR_PeakFiles_2026-08-11_nodups_q0.125_fe1.0.csv",
               "data/sra/sra_accessions_PRJNA1573244.tsv"] + \
    [f"data/reference/{k}.{e}" for k in KEYS for e in ("xlsx", "tsv")]
FASTQC = manifest_inputs(("data/cnr/fastqc/",), lambda p: p.endswith("_fastqc_data.txt"))
SKIP = skip_reason(INPUTS + FASTQC)
NO_ENV = [m for m in ("pandas", "openpyxl", "xlsxwriter") if importlib.util.find_spec(m) is None]


@unittest.skipIf(SKIP, SKIP)
@unittest.skipIf(NO_ENV, f"not in the uv environment (missing {', '.join(NO_ENV)})")
class Stage17bTest(unittest.TestCase):
    def test_outputs_match_references(self):
        self.assertEqual(len(FASTQC), 44)
        for script in ("run.py", "verify.py"):
            r = subprocess.run([sys.executable, str(STAGE / script)], cwd=ROOT, capture_output=True, text=True)
            self.assertEqual(r.returncode, 0, f"{script}\n{r.stdout}\n{r.stderr}")
        self.assertIn("PASS", r.stdout)


if __name__ == "__main__":
    unittest.main()
