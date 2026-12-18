"""Compare two plotly figures as JSON (the output of fig.to_plotly_json()), value by value.

The figure JSON holds every trace, shape, annotation and layout value of a panel, so it is the
plotted data of the panel. diff() walks both structures and returns the paths where they differ.
Numbers agree when |a - b| <= atol + rtol |b|. Strings, booleans, None and the structure (keys,
list lengths, types) must be identical. Paths that match a pattern of `ignore` (fnmatch, for example
"layout.meta.*.source") are skipped.
"""
from __future__ import annotations

import fnmatch
import json
import math
from pathlib import Path


def load(path: Path) -> dict:
    with open(path) as fh:
        return json.load(fh)


def _num(x) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def diff(got, ref, rtol: float = 0.0, atol: float = 0.0, ignore: tuple[str, ...] = (), path: str = "",
         limit: int = 20) -> tuple[list[str], dict]:
    """(differences, stats). stats: numbers compared, numbers not identical, largest absolute and
    relative difference."""
    out: list[str] = []
    st = {"numbers": 0, "not_identical": 0, "max_abs": 0.0, "max_rel": 0.0}

    def walk(a, b, p):
        if any(fnmatch.fnmatchcase(p, g) for g in ignore):
            return
        if len(out) >= limit:
            return
        if isinstance(a, dict) and isinstance(b, dict):
            if set(a) != set(b):
                out.append(f"{p}: keys differ, only here {sorted(set(a) - set(b))}, "
                           f"only in the reference {sorted(set(b) - set(a))}")
            for k in sorted(set(a) & set(b)):
                walk(a[k], b[k], f"{p}.{k}" if p else str(k))
        elif isinstance(a, list) and isinstance(b, list):
            if len(a) != len(b):
                out.append(f"{p}: {len(a)} items, reference {len(b)}")
                return
            for i, (x, y) in enumerate(zip(a, b)):
                walk(x, y, f"{p}[{i}]")
        elif _num(a) and _num(b):
            st["numbers"] += 1
            if a == b or (isinstance(a, float) and isinstance(b, float) and math.isnan(a) and math.isnan(b)):
                return
            st["not_identical"] += 1
            d = abs(a - b)
            st["max_abs"] = max(st["max_abs"], d)
            if b != 0:
                st["max_rel"] = max(st["max_rel"], d / abs(b))
            if not d <= atol + rtol * abs(b):
                out.append(f"{p}: {a!r}, reference {b!r}")
        elif a != b or type(a) is not type(b):
            out.append(f"{p}: {str(a)[:80]!r}, reference {str(b)[:80]!r}")

    walk(got, ref, path)
    return out, st
