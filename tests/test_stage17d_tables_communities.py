"""Stage 17d (six tables on the consensus networks and the gene communities): run the stage and compare
its outputs with the references.

Run: uv run python -m unittest discover -s tests
The test is skipped when the inputs are not in data/ (core bundle) or when the uv environment is not
active. Stage 17d reads the support curve of stage 18a. When that output is missing, the test runs
stages 11 and 18a first (about 1.5 minutes more). The test of stage 17d alone takes about 10 seconds.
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
KEYS = ["consensus_sensitivity", "gene_communities", "community_go", "community_hyperlopit", "community_regulators",
        "budding_gene_set"]
CURVE = ROOT / "outputs" / "18a_seminar_grn_caches" / "grn_s6_support_curve.csv"
FRONTS = ["r", "re", "rea", "inter", "union"]
INPUTS = [f"data/fronts/front_{f}.txt" for f in FRONTS] + \
    [f"data/reference/{k}.xlsx" for k in KEYS] + \
    ["data/common/genes.tsv.gz", "data/common/gene_sets.tsv"] + \
    manifest_inputs(("data/communities/",)) + \
    manifest_inputs(("data/consensus/",), keep=lambda p: "/clusters/" in p or "/go/" in p or p.endswith("support.csv.gz"))
#: Stages 11 and 18a make the support curve. Their inputs are needed only when it is missing.
BEFORE = [] if CURVE.is_file() else ["11_pareto_front/run.py", "18a_seminar_grn_caches/run.py"]
if BEFORE:
    INPUTS += manifest_inputs(("data/grid5/", "data/fronts/", "data/consensus/", "data/cnr/", "data/common/",
                               "data/de/pooled20/"))
INPUTS = sorted(set(INPUTS))
SKIP = skip_reason(INPUTS)
NO_ENV = [m for m in ("pandas", "scipy", "openpyxl", "xlsxwriter") if importlib.util.find_spec(m) is None]


@unittest.skipIf(SKIP, SKIP)
@unittest.skipIf(NO_ENV, f"not in the uv environment (missing {', '.join(NO_ENV)})")
class Stage17dTest(unittest.TestCase):
    def test_outputs_match_references(self):
        self.assertEqual(sum(p.endswith("/clusters.csv") for p in INPUTS), 45)
        self.assertEqual(sum(p.endswith("/labels.csv.gz") for p in INPUTS), 15)
        for script in BEFORE + ["17d_tables_communities/run.py", "17d_tables_communities/verify.py"]:
            r = subprocess.run([sys.executable, str(STAGES / script)], cwd=ROOT, capture_output=True, text=True)
            self.assertEqual(r.returncode, 0, f"{script}\n{r.stdout}\n{r.stderr}")
        self.assertIn("PASS", r.stdout)


if __name__ == "__main__":
    unittest.main()
