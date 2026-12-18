"""Stage 18g (cell-cycle profile panels of Fig 1): run the stage and compare its outputs with the references.

Run: uv run python -m unittest discover -s tests
The test is skipped when the inputs are not in data/ (core bundle) or when the uv environment is not
active. When kaleido cannot start Chrome, the test runs the stage and its check with --no-images
(the JSON and TSV files of the panels, no PDF or PNG files). It takes about 30 seconds, plus up to
2 minutes for the Chrome probe when kaleido cannot start Chrome. It also runs the check of the inputs
(extract_inputs.py --check), which compares the UMAP input with the filtered objects when the scrna
part is in data/.
"""
from __future__ import annotations

import importlib.util
import subprocess
import sys
import unittest
from pathlib import Path

from stage_inputs import manifest_inputs, skip_reason

ROOT = Path(__file__).resolve().parents[1]
STAGE = ROOT / "stages" / "18g_figure_panels_profiles"
INPUTS = sorted(set(
    manifest_inputs(("data/profiles/", "data/scrna/umap/fig1f/", "data/reference/figures/fig1/"))
    + ["data/scrna/phase_scores/panelC_nodupsPureCCA_v3.npz", "data/common/factors.csv"]
    + [f"data/scrna/annotations/{s}.filtered10.annotations.nodupsPureCCA.csv.gz"
       for s in ("RH_221220.WT", "AP2XII-8_RH.KD.2h")]))
SKIP = skip_reason(INPUTS)
NO_ENV = [m for m in ("pandas", "numpy", "plotly", "kaleido", "matplotlib", "scipy")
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
class Stage18gTest(unittest.TestCase):
    def test_inputs(self):
        self.assertEqual(sum(p.startswith("data/reference/figures/fig1/") for p in INPUTS), 15)
        r = subprocess.run([sys.executable, str(STAGE / "extract_inputs.py"), "--check"], cwd=ROOT,
                           capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, f"{r.stdout}\n{r.stderr}")
        self.assertIn("PASS", r.stdout)

    def test_outputs_match_references(self):
        flags = ["--no-images"] if chrome_problem() else []
        for script in ("run.py", "verify.py"):
            r = subprocess.run([sys.executable, str(STAGE / script), *flags], cwd=ROOT, capture_output=True,
                               text=True)
            self.assertEqual(r.returncode, 0, f"{script}\n{r.stdout}\n{r.stderr}")
        self.assertIn("PASS", r.stdout)


if __name__ == "__main__":
    unittest.main()
