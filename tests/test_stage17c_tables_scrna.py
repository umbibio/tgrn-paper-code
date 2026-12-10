"""Stage 17c (three scRNA-seq QC tables): run the stage and compare its outputs with the references.

Run: uv run python -m unittest discover -s tests
The test is skipped when the inputs are not in data/ (core bundle) or when the uv environment is not
active. The stage does not need the scrna bundle. When the filtered objects of the scrna bundle are in
data/, the stage also checks its extract of them. The test takes about 3 minutes.
"""
from __future__ import annotations

import csv
import importlib.util
import subprocess
import sys
import unittest
from pathlib import Path

from stage_inputs import skip_reason

ROOT = Path(__file__).resolve().parents[1]
STAGE = ROOT / "stages" / "17c_tables_scrna"
with open(STAGE / "decisions" / "libraries.tsv", newline="") as f:
    LIBRARIES = [r["library"] for r in csv.DictReader(f, delimiter="\t")]
PER_LIBRARY = ["data/scrna/annotations/{}.filtered10.annotations.nodupsPureCCA.csv.gz",
               "data/scrna/doublets/{}.filtered10.doublets.csv.gz",
               "data/scrna/umap/per_library/{}.csv",
               "data/scrna/cellranger/{}.metrics_summary.csv",
               "data/scrna/cellranger/{}.bam_qc_per_cell.csv.gz"]
INPUTS = [p.format(lib) for lib in LIBRARIES for p in PER_LIBRARY] + [
    "data/scrna/h5ad_extract/filtered10_obs.tsv.gz", "data/scrna/h5ad_extract/filtered10_libraries.tsv",
    "data/scrna/umap/shared_umap_cells.csv.gz", "data/scrna/h5_metadata.tsv",
    "data/scrna/processing/prefilter10_summary.tsv", "data/scrna/processing/filter10_summary.tsv",
    "data/common/factors.csv", "data/sra/sra_accessions_PRJNA1573244.tsv"] + \
    [f"data/scrna/processing/validation/{v}.tsv"
     for v in ("stage_counts", "barcode_sets", "n_components_test", "qc_score_comparison")] + \
    [f"data/reference/{f}" for f in ("scrna_qc_summary.xlsx", "scrna_qc_summary.tsv", "scrna_filter_parameters.xlsx",
                                     "scrna_filter_parameters.tsv", "per_cell_tables.xlsx",
                                     "per_cell_tables_summary.tsv", "per_cell_tables_per_cell.tsv")]
SKIP = skip_reason(INPUTS)
NO_ENV = [m for m in ("pandas", "openpyxl", "xlsxwriter", "h5py") if importlib.util.find_spec(m) is None]


@unittest.skipIf(SKIP, SKIP)
@unittest.skipIf(NO_ENV, f"not in the uv environment (missing {', '.join(NO_ENV)})")
class Stage17cTest(unittest.TestCase):
    def test_outputs_match_references(self):
        self.assertEqual(len(LIBRARIES), 22)
        for script in ("run.py", "verify.py"):
            r = subprocess.run([sys.executable, str(STAGE / script)], cwd=ROOT, capture_output=True, text=True)
            self.assertEqual(r.returncode, 0, f"{script}\n{r.stdout}\n{r.stderr}")
        self.assertIn("PASS", r.stdout)


if __name__ == "__main__":
    unittest.main()
