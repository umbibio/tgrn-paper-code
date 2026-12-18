"""Stage 18c (data panels of the main figures): run the stage and compare its outputs with the references.

Run: uv run python -m unittest discover -s tests
The test is skipped when the inputs are not in data/ (core bundle) or when the uv environment is not
active. When kaleido cannot start Chrome, the test runs the stage and its check with --no-images (the
TSV files only). The test runs stage 11 first when its output is not there. It takes about 2 minutes,
plus up to 1 minute for the Chrome probe when kaleido cannot start Chrome.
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
FIG3C = ROOT / "outputs" / "11_pareto_front" / "fig3c_pareto_points.csv"
INPUTS = sorted(set(
    manifest_inputs(("data/reference/figures/", "data/scrna/annotations/", "data/scrna/doublets/",
                     "data/scrna/embedding/", "data/scrna/phase_scores/", "data/de/pooled20/"))
    + ["data/cnr/network_CnR_2026-08-11_nodups_q0.075_fe1.0.csv.gz", "data/common/factors.csv",
       "data/consensus/front_rea__cons50/network_wide.csv.gz",
       "data/consensus/front_rea__cons50/consensus/meta.json",
       "data/reference/seminar/grn_s6_summary.json", "data/reference/fig3_scores.csv",
       "data/grid5/scores.tsv", "data/grid5/scores_grid.tsv"]))
SKIP = skip_reason(INPUTS)
NO_ENV = [m for m in ("pandas", "scipy", "plotly", "kaleido", "PIL") if importlib.util.find_spec(m) is None]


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
class Stage18cTest(unittest.TestCase):
    def test_outputs_match_references(self):
        self.assertEqual(sum(p.startswith("data/scrna/embedding/") for p in INPUTS), 22)
        flags = ["--no-images"] if chrome_problem() else []
        scripts = [("18c_figure_panels_main/run.py", flags), ("18c_figure_panels_main/verify.py", flags)]
        if not FIG3C.is_file():
            scripts.insert(0, ("11_pareto_front/run.py", []))
        for script, args in scripts:
            r = subprocess.run([sys.executable, str(STAGES / script), *args], cwd=ROOT, capture_output=True,
                               text=True)
            self.assertEqual(r.returncode, 0, f"{script}\n{r.stdout}\n{r.stderr}")
        self.assertIn("PASS", r.stdout)


if __name__ == "__main__":
    unittest.main()
