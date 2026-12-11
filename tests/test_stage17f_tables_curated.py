"""Stage 17f (three tables from curated and external inputs): run the stage and compare its outputs with
the references.

Run: uv run python -m unittest discover -s tests
The test is skipped when the inputs are not in data/ (core bundle) or when the uv environment is not
active. Stage 17f reads the TSV files of stages 11 and 17a to 17e. When one of them is missing, the test
runs those stages first (about 3 minutes more). The test of stage 17f alone takes about 15 seconds.
"""
from __future__ import annotations

import csv
import importlib.util
import subprocess
import sys
import unittest
from pathlib import Path

from stage_inputs import PART_OF, manifest_inputs, skip_reason

ROOT = Path(__file__).resolve().parents[1]
STAGES = ROOT / "stages"
KEYS = ["software_versions", "pf_stage_markers", "sequencing_accessions"]
INPUTS = ["data/curated/software_versions.current.tsv", "data/curated/sctype_pfal_stage_markers_mca.csv",
          "data/sra/sra_accessions_PRJNA1573244.tsv"] + [f"data/reference/{k}.xlsx" for k in KEYS]
#: The TSV files of the other stages that sequencing_accessions scans (decisions/seq_scanned_tables.tsv).
with open(STAGES / "17f_tables_curated/decisions/seq_scanned_tables.tsv", newline="") as f:
    SCANNED = [ROOT / "outputs" / r["stage"] / name for r in csv.DictReader(f, delimiter="\t")
               if r["stage"] != "17f_tables_curated" for name in r["files"].split(",")]
#: The stages that make them, in the order of the README. Their inputs are needed only when a file is missing.
CHAIN = ["11_pareto_front", "17a_tables_bundled", "17b_tables_cutrun", "17c_tables_scrna", "18a_seminar_grn_caches",
         "17d_tables_communities", "17e_tables_annotation"]
BEFORE = [] if all(p.is_file() for p in SCANNED) else [f"{s}/run.py" for s in CHAIN]
if BEFORE:
    INPUTS += manifest_inputs(("data/",), keep=lambda p: PART_OF[p] == "core")
INPUTS = sorted(set(INPUTS))
SKIP = skip_reason(INPUTS)
NO_ENV = [m for m in ("pandas", "scipy", "openpyxl", "xlsxwriter", "pyarrow") if importlib.util.find_spec(m) is None]


@unittest.skipIf(SKIP, SKIP)
@unittest.skipIf(NO_ENV, f"not in the uv environment (missing {', '.join(NO_ENV)})")
class Stage17fTest(unittest.TestCase):
    def test_outputs_match_references(self):
        self.assertEqual(len(SCANNED), 28)
        for script in BEFORE + ["17f_tables_curated/run.py", "17f_tables_curated/verify.py"]:
            r = subprocess.run([sys.executable, str(STAGES / script)], cwd=ROOT, capture_output=True, text=True)
            self.assertEqual(r.returncode, 0, f"{script}\n{r.stdout}\n{r.stderr}")
        self.assertIn("PASS", r.stdout)


if __name__ == "__main__":
    unittest.main()
