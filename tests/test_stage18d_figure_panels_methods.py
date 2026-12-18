"""Stage 18d (data panels of three Supplementary Methods figures): run the stage and compare its outputs with the references.

Run: uv run python -m unittest discover -s tests
The test is skipped when the inputs are not in data/ (core bundle) or when the uv environment is not
active. The panels use matplotlib only, so the test needs no Chrome. The test runs stages 11, 17b
and 18a first when their outputs are not there. It takes about 30 seconds, or about 2 minutes with
those stages.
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
OUTPUTS = ROOT / "outputs"
# stage that must run first: an output file that it writes
BEFORE = {
    "11_pareto_front/run.py": OUTPUTS / "11_pareto_front" / "fig3c_pareto_points.csv",
    "17b_tables_cutrun/run.py": OUTPUTS / "17b_tables_cutrun" / "cutrun_samples.tsv",
    "18a_seminar_grn_caches/run.py": OUTPUTS / "18a_seminar_grn_caches" / "grn_tf_de_gated.csv.gz",
}
REF_ITEMS = ("de-windows-composition", "de-timecourse-calls-all", "example-factor-edges",
             "peak-gene-assignment-normalization", "parameter-grid", "threshold-network-size", "pareto-front",
             "front-parameter-space", "consensus-vote", "consensus-support-threshold", "cutrun_library_qc")
INPUTS = sorted(set(
    manifest_inputs(tuple(f"data/reference/figures/{i}/" for i in REF_ITEMS)
                    + ("data/scrna/annotations/", "data/scrna/doublets/", "data/de/pooled20/", "data/cnr/",
                       "data/consensus/front_rea__cons50/", "data/grid5/", "data/fronts/"))
    + ["data/scrna/umap/shared_umap_cells.csv.gz", "data/common/factors.csv", "data/common/genes.tsv.gz",
       "data/reference/seminar/AP2XII-8.stage5_cells.csv.gz"]))
SKIP = skip_reason(INPUTS)
NO_ENV = [m for m in ("pandas", "scipy", "matplotlib") if importlib.util.find_spec(m) is None]


@unittest.skipIf(SKIP, SKIP)
@unittest.skipIf(NO_ENV, f"not in the uv environment (missing {', '.join(NO_ENV)})")
class Stage18dTest(unittest.TestCase):
    def test_outputs_match_references(self):
        self.assertEqual(sum(p.startswith("data/reference/figures/") for p in INPUTS), 23)
        scripts = [s for s, out in BEFORE.items() if not out.is_file()]
        scripts += ["18d_figure_panels_methods/run.py", "18d_figure_panels_methods/verify.py"]
        for script in scripts:
            r = subprocess.run([sys.executable, str(STAGES / script)], cwd=ROOT, capture_output=True, text=True)
            self.assertEqual(r.returncode, 0, f"{script}\n{r.stdout}\n{r.stderr}")
        self.assertIn("PASS", r.stdout)


if __name__ == "__main__":
    unittest.main()
