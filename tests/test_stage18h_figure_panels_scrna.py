"""Stage 18h (data panels of the single-cell Supplementary Methods figures): run the stage and compare its
outputs with the references.

Run: uv run python -m unittest discover -s tests
The test is skipped when the inputs are not in data/ (core bundle) or when the uv environment is not
active. It runs stage 17c first when its tables are not there (about 1 minute more). When kaleido cannot
start Chrome, the test runs the stage and its check with --no-images (the JSON and TSV files of the
panels, no PDF or PNG files). It takes about 1 minute for the stage and its check, about 1.5 minutes for
the checks of the inputs, plus up to 2 minutes for the Chrome probe when kaleido cannot start Chrome.
A negative test changes one plotted value and expects the check to fail.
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
STAGE = STAGES / "18h_figure_panels_scrna"
OUT = ROOT / "outputs" / "18h_figure_panels_scrna"
BEFORE = {"17c_tables_scrna/run.py": ROOT / "outputs" / "17c_tables_scrna" / "scrna_filter_parameters.tsv"}
REF_ITEMS = ("qc-filter-overview", "qc-quality-score", "qc-mixture-final-cut", "qc-doublet-removal",
             "cc-clock-reference-trajectory", "cc-clock-hours-phase", "cc-clock-transfer", "cc-clock-overview",
             "cc-clock-periodic-genes", "clock_validation", "cc-density-vs-wt-examples", "qc-threshold-occupancy",
             "cc-deviation-definition")
INPUTS = sorted(set(
    manifest_inputs(tuple(f"data/reference/figures/{i}/" for i in REF_ITEMS)
                    + ("data/supp_figures/", "data/profiles/", "data/scrna/annotations/", "data/scrna/doublets/",
                       "data/scrna/embedding/", "data/scrna/h5ad_extract/", "data/scrna/cellranger/",
                       "data/scrna/processing/"))
    + ["data/common/factors.csv", "data/common/genes.tsv.gz", "data/scrna/h5_metadata.tsv",
       "data/reference/figures/fig2_cc_accumulation_panel_peaks.csv",
       "data/reference/figures/fig2_polar_deviation_stats.csv"]))
SKIP = skip_reason(INPUTS)
NO_ENV = [m for m in ("pandas", "numpy", "scipy", "matplotlib", "plotly", "kaleido")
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


def run(script: Path, *args: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(script), *args], cwd=ROOT, capture_output=True, text=True)


@unittest.skipIf(SKIP, SKIP)
@unittest.skipIf(NO_ENV, f"not in the uv environment (missing {', '.join(NO_ENV)})")
class Stage18hTest(unittest.TestCase):
    flags: list[str] = []

    @classmethod
    def setUpClass(cls):
        for script, out in BEFORE.items():
            if not out.is_file():
                r = run(STAGES / script)
                if r.returncode != 0:
                    raise RuntimeError(f"{script}\n{r.stdout}\n{r.stderr}")
        cls.flags = ["--no-images"] if chrome_problem() else []
        r = run(STAGE / "run.py", *cls.flags)
        if r.returncode != 0:
            raise RuntimeError(f"run.py\n{r.stdout}\n{r.stderr}")

    def test_inputs(self):
        for script in ("extract_scrna_qc.py", "extract_clock.py", "extract_profiles.py"):
            r = run(STAGE / script, "--check")
            self.assertEqual(r.returncode, 0, f"{script}\n{r.stdout}\n{r.stderr}")
            self.assertIn("PASS", r.stdout)

    def test_outputs_match_references(self):
        r = run(STAGE / "verify.py", *self.flags)
        self.assertEqual(r.returncode, 0, f"{r.stdout}\n{r.stderr}")
        self.assertIn("PASS", r.stdout)

    def test_check_fails_on_a_changed_value(self):
        """Add 1 to the first cell count of the doublet histogram: the check must fail on that table."""
        path = OUT / "supp_scrna_qc_D.tsv"
        original = path.read_bytes()
        lines = original.decode().split("\n")
        head = next(i for i, line in enumerate(lines) if not line.startswith("#"))
        col = lines[head].split("\t").index("n_cells")
        cells = lines[head + 1].split("\t")
        cells[col] = str(int(cells[col]) + 1)
        lines[head + 1] = "\t".join(cells)
        try:
            path.write_text("\n".join(lines))
            r = run(STAGE / "verify.py", *self.flags)
        finally:
            path.write_bytes(original)
        self.assertNotEqual(r.returncode, 0, r.stdout)
        self.assertIn("FAIL supp_scrna_qc_D", r.stdout)


if __name__ == "__main__":
    unittest.main()
