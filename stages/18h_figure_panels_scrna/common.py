"""Paths, writers and checks that the figure modules of stage 18h share.

A figure module (fig_<key>.py) has:

  KEY      the figure key, for example "supp_scrna_qc"
  TITLE    the title of the figure
  PANELS   panel name -> (item, region, png_dpi, pdf_dpi). item: the full figure that the original
           build drew. region: (x0, y0, x1, y1) in mm from the top-left corner of the item, or None
           for the whole item. png_dpi, pdf_dpi: as in tgrn_paper.figures.mplpanel.save_panel.
           For a plotly panel, region is "plotly" and png_dpi is the PNG scale.
  ITEM_DPI item -> (png_dpi, pdf_dpi) of the full figure of the original build (for --items).
  make(names)  draw the panels in names (a subset of PANELS) and write their TSV files.

A check module (checks_<key>.py) has check(images: bool) -> (bad, notes) and SIZES: panel name ->
(width, height) of the PNG file in pixels.
"""
from __future__ import annotations

import csv
import json
import os
import tempfile
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "matplotlib-tgrn"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DATA = ROOT / "data"
OUT = ROOT / "outputs" / "18h_figure_panels_scrna"
REF = DATA / "reference" / "figures"
SUPP = DATA / "supp_figures"            # fixed inputs of the figures (tables of the original builds)
RTOL = 1e-12
QUOTE_NOTE = 'The text fields are in quotes, so that the readers do not take the "#" of a color for a comment.'

# The run options (set by run.py). names: the panels to write. images: write PDF and PNG files.
# items: a folder for the full figures of the original build (maintainers). emitted: items done.
RUN: dict = {"names": [], "images": True, "items": None, "emitted": set(), "panels": {}, "item_dpi": {}}


def _has_hash_text(df: pd.DataFrame) -> bool:
    for col in df.columns:
        s = df[col]
        if s.dtype == object or pd.api.types.is_string_dtype(s):
            if s.dropna().astype(str).str.startswith("#").any():
                return True
    return False


def write_tsv(df: pd.DataFrame, name: str, header: list[str]) -> Path:
    """The table as OUT/name, after "#" lines with the header text. When a text cell starts with "#"
    (a hex color), all text fields are written in quotes, so that read_csv(comment="#") reads the
    table whole."""
    OUT.mkdir(parents=True, exist_ok=True)
    quote = _has_hash_text(df)
    path = OUT / name
    with open(path, "w", newline="") as fh:
        for line in header:
            fh.write(f"# {line}\n")
        if quote:
            fh.write(f"# {QUOTE_NOTE}\n")
        df.to_csv(fh, sep="\t", index=False, lineterminator="\n",
                  quoting=csv.QUOTE_NONNUMERIC if quote else csv.QUOTE_MINIMAL)
    return path


def emit(item: str, fig) -> None:
    """Write the panels of an item figure right after it is drawn, while its style is active, then
    close it. With --items, write the full figure as the original build did."""
    import matplotlib.pyplot as plt

    from tgrn_paper.figures.mplpanel import save_panel
    if item in RUN["emitted"]:
        plt.close(fig)
        return
    RUN["emitted"].add(item)
    if RUN["images"] and RUN["items"]:
        png_dpi, pdf_dpi = RUN["item_dpi"].get(item, (600, None))
        out = Path(RUN["items"])
        out.mkdir(parents=True, exist_ok=True)
        fig.savefig(out / f"{item}.pdf", **({} if pdf_dpi is None else {"dpi": pdf_dpi}), facecolor="white")
        fig.savefig(out / f"{item}.png", dpi=png_dpi, facecolor="white")
    elif RUN["images"]:
        for n in RUN["names"]:
            it, crop, png_dpi, pdf_dpi = RUN["panels"][n]
            if it == item:
                save_panel(fig, OUT, n, crop_mm=crop, png_dpi=png_dpi, pdf_dpi=pdf_dpi)
    plt.close(fig)


def export_plotly(fig, name: str) -> None:
    """<name>.json (the plotly figure), and <name>.png and <name>.pdf unless --no-images. With
    --items, the PNG and PDF go to the items folder under the item name."""
    OUT.mkdir(parents=True, exist_ok=True)
    item, _, scale, _ = RUN["panels"][name]
    with open(OUT / f"{name}.json", "w") as fh:
        json.dump(fig.to_plotly_json(), fh, default=lambda o: o.tolist() if hasattr(o, "tolist") else o)
    if RUN["images"]:
        from tgrn_paper.figures.pxcanvas import export
        if RUN["items"]:
            export(fig, Path(RUN["items"]), item, scale=scale)
        else:
            export(fig, OUT, name, scale=scale)


# ---------------------------------------------------------------- checks
def read_tsv(name: str, **kw) -> pd.DataFrame:
    """OUT/name, read as docs/DATA.md tells the readers (comment="#"). The read must give the same
    table as a read that skips only the leading "#" lines."""
    path = OUT / name
    with open(path) as fh:
        n = 0
        for line in fh:
            if not line.startswith("#"):
                break
            n += 1
    df = pd.read_csv(path, sep="\t", comment="#", **kw)
    raw = pd.read_csv(path, sep="\t", skiprows=n, **kw)
    if not df.equals(raw):
        raise AssertionError(f"{name}: the read with comment='#' differs from the read of all lines")
    return df


def close(a, b, rtol: float = RTOL, atol: float = 0.0) -> bool:
    """Same shape, and each value within rtol (relative to b) or atol. NaN equals NaN."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    if a.shape != b.shape:
        return False
    na, nb = np.isnan(a), np.isnan(b)
    if not (na == nb).all():
        return False
    a, b = a[~na], b[~nb]
    return bool(np.all(np.abs(a - b) <= np.maximum(rtol * np.abs(b), atol)))


def _text(s: pd.Series) -> np.ndarray:
    """The cells as text. A missing value becomes "" (so that missing equals missing)."""
    return s.astype(object).where(s.notna(), "").astype(str).to_numpy()


def compare_frames(label: str, got: pd.DataFrame, ref: pd.DataFrame, cols=None, rtol: float = RTOL,
                   atol: float = 0.0, digits: dict | None = None) -> list[str]:
    """Cell-by-cell comparison of the columns cols (all columns of ref by default). Numbers within
    rtol or atol. digits: column -> decimals; got is rounded to that many decimals first (for
    reference tables that were written rounded). Returns the problems."""
    cols = list(ref.columns) if cols is None else list(cols)
    miss = [c for c in cols if c not in got.columns]
    if miss:
        return [f"{label}: columns missing: {miss}"]
    if len(got) != len(ref):
        return [f"{label}: {len(got)} rows, reference {len(ref)}"]
    bad = []
    for c in cols:
        g, r = got[c].reset_index(drop=True), ref[c].reset_index(drop=True)
        if pd.api.types.is_numeric_dtype(r) and not pd.api.types.is_bool_dtype(r):
            gv = g.to_numpy(float)
            if digits and c in digits:
                gv = np.round(gv, digits[c])
            if not close(gv, r.to_numpy(float), rtol, atol):
                bad.append(f"{label}: column {c} differs")
        elif not (_text(g) == _text(r)).all():
            bad.append(f"{label}: column {c} differs")
    return bad


def check_images(sizes: dict, bad: list[str], notes: list[str]) -> None:
    """Each panel in sizes has its PDF and PNG file, and the PNG has the given size in pixels."""
    from tgrn_paper.figures.mplpanel import png_size
    for name, size in sizes.items():
        for ext in ("pdf", "png"):
            if not (OUT / f"{name}.{ext}").is_file():
                bad.append(f"{name}.{ext}: missing")
        p = OUT / f"{name}.png"
        if p.is_file() and png_size(p) != tuple(size):
            bad.append(f"{name}.png: {png_size(p)} px, expected {tuple(size)}")
    notes.append(f"{len(sizes)} panels: PDF and PNG files are there, PNG sizes as expected")
