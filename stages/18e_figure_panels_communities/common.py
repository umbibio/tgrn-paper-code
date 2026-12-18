"""Paths and writers shared by the panel modules of stage 18e."""
from __future__ import annotations

import csv
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DATA = ROOT / "data"
OUT = ROOT / "outputs" / "18e_figure_panels_communities"
REF = DATA / "reference" / "figures"
IMG_SCALE = 3.2          # PNG px per layout px of the plotly panels (307 dpi)

# The run options (set by run.py): images = write PDF and PNG files, items = folder for the full item
# figures of the original builds (maintainers, matplotlib panels only).
RUN: dict = {"images": True, "items": None}


def write_tsv(df: pd.DataFrame, name: str, header: list[str], quote_text: bool = False) -> Path:
    """The table as OUT/name (TSV), after "#" lines with the header text. quote_text: put the text
    fields in quotes, so that the documented read (comment="#") does not take the "#" of a color for a
    comment. Without quote_text, a text cell that starts with "#" is an error."""
    if not quote_text:
        for col in df.columns:
            if df[col].dtype == object or str(df[col].dtype).startswith(("str", "string")):
                if df[col].astype(str).str.startswith("#").any():
                    raise ValueError(f"{name}: column {col} has cells that start with '#', use quote_text=True")
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / name
    with open(path, "w", newline="") as fh:
        for line in header:
            fh.write(f"# {line}\n")
        if quote_text:
            fh.write("# The text fields are in quotes, so that the readers do not take the \"#\" of a color for a comment.\n")
        df.to_csv(fh, sep="\t", index=False, lineterminator="\n",
                  quoting=csv.QUOTE_NONNUMERIC if quote_text else csv.QUOTE_MINIMAL)
    return path


def spec_dict(fig) -> dict:
    """The plotly figure as the original builds wrote it to their .json file."""
    return json.loads(json.dumps(fig.to_plotly_json(), default=lambda o: o.tolist() if hasattr(o, "tolist") else o))


def export_plotly(fig, base: str) -> None:
    """Write <base>.json (the full figure: traces, shapes, text and layout, as the original build wrote
    it) and, unless --no-images, <base>.png (scale 3.2) and <base>.pdf. The JSON file is the data of
    the panel that verify.py compares."""
    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / f"{base}.json", "w") as fh:
        json.dump(fig.to_plotly_json(), fh, default=lambda o: o.tolist() if hasattr(o, "tolist") else o)
    if RUN["images"]:
        from tgrn_paper.figures import kaleido_compat  # noqa: F401
        fig.write_image(str(OUT / f"{base}.png"), scale=IMG_SCALE)
        fig.write_image(str(OUT / f"{base}.pdf"))


def save_mpl(fig, base: str, crop_mm=None, png_dpi: float = 600, pdf_dpi=None) -> None:
    """Write a matplotlib panel (or a region of it, in mm from the top-left corner) as PDF and PNG,
    unless --no-images."""
    if RUN["images"]:
        from tgrn_paper.figures.mplpanel import save_panel
        save_panel(fig, OUT, base, crop_mm=crop_mm, png_dpi=png_dpi, pdf_dpi=pdf_dpi)
