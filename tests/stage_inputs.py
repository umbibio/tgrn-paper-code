"""Helper of the stage tests (not a test): the inputs of a stage and the reason to skip its test.

Each input is in the manifest of one part, data/INPUTS_MANIFEST.<part>.tsv. When an input is not in
data/, the skip reason names the bundle that has it, for example "needs the scrna bundle".
"""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _parts() -> dict[str, str]:
    """path -> part, from the manifests of all parts."""
    out: dict[str, str] = {}
    for manifest in sorted((ROOT / "data").glob("INPUTS_MANIFEST.*.tsv")):
        part = manifest.name.split(".")[1]
        with open(manifest, newline="") as f:
            out |= {r["path"]: part for r in csv.DictReader(f, delimiter="\t")}
    return out


PART_OF = _parts()


def manifest_inputs(prefixes: tuple[str, ...], keep=lambda path: True) -> list[str]:
    """The inputs in the manifests whose path starts with one of the prefixes."""
    return sorted(p for p in PART_OF if p.startswith(prefixes) and keep(p))


def skip_reason(paths: list[str]) -> str:
    """An empty string when each path is a file in data/. Otherwise the reason to skip."""
    missing = [p for p in paths if not (ROOT / p).is_file()]
    if not missing:
        return ""
    parts = sorted({PART_OF[p] for p in missing if p in PART_OF})
    unknown = [p for p in missing if p not in PART_OF]
    need = " and ".join(f"the {p} bundle" for p in parts) or "inputs that are in no manifest"
    if unknown and parts:
        need += " and inputs that are in no manifest"
    return f"needs {need}: {len(missing)} input(s) not in data/, first: {missing[0]}"
