"""Stage 18e (data panels of the gene-community figures): run the stage and compare its outputs with
the references.

Run: uv run python -m unittest discover -s tests
The test is skipped when the inputs are not in data/ (core bundle) or when the uv environment is not
active. When kaleido cannot start Chrome, the test runs the stage and its check with --no-images
(the data of all panels, no PDF or PNG files). The test runs stage 17e first when its output is not
there. It takes about 1 minute.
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
FA_ENRICH = ROOT / "outputs" / "17e_tables_annotation" / "community_compositions_fa_enrichment.tsv"
INPUTS = sorted(set(
    manifest_inputs(("data/reference/figures/fig5/", "data/reference/figures/fig3/", "data/communities/",
                     "data/annotation/", "data/coregulation/"))
    + ["data/consensus/front_rea__cons50/network_wide.csv.gz",
       "data/consensus/front_rea__cons50/go/ml_rea_dtc_eunone_lkaverage_cons/enrichment.csv.gz",
       "data/common/gene_sets.tsv"]))
SKIP = skip_reason(INPUTS)
NO_ENV = [m for m in ("pandas", "scipy", "plotly", "kaleido", "PIL", "reportlab", "networkx", "matplotlib")
          if importlib.util.find_spec(m) is None]


def chrome_problem() -> str:
    """An empty string when kaleido can export a small figure, else the reason."""
    code = ("import plotly.graph_objects as go\n"
            "from tgrn_paper.figures import kaleido_compat\n"
            "import plotly.io as pio\n"
            "pio.to_image(go.Figure(), format='png', width=20, height=20)\n")
    try:
        r = subprocess.run([sys.executable, "-c", code], cwd=ROOT, capture_output=True, text=True, timeout=120)
    except subprocess.TimeoutExpired:
        return "kaleido did not answer in 120 s"
    return "" if r.returncode == 0 else f"kaleido cannot export images: {r.stderr.strip().splitlines()[-1:]}"


@unittest.skipIf(SKIP, SKIP)
@unittest.skipIf(NO_ENV, f"not in the uv environment (missing {', '.join(NO_ENV)})")
class Stage18eTest(unittest.TestCase):
    def test_outputs_match_references(self):
        flags = ["--no-images"] if chrome_problem() else []
        runs = [("18e_figure_panels_communities/run.py", flags),
                ("18e_figure_panels_communities/verify.py", flags)]
        if not FA_ENRICH.is_file():
            runs.insert(0, ("17e_tables_annotation/run.py", []))
        for script, args in runs:
            r = subprocess.run([sys.executable, str(STAGES / script), *args], cwd=ROOT, capture_output=True,
                               text=True)
            self.assertEqual(r.returncode, 0, f"{script}\n{r.stdout}\n{r.stderr}")
        self.assertIn("PASS", r.stdout)


if __name__ == "__main__":
    unittest.main()
