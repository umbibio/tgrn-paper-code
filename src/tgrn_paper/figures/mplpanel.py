"""Write a matplotlib panel as PDF and PNG, the whole figure or a region of it.

The panels of the Supplementary Methods figures are regions of larger figures. The figure is drawn
at its full size, as in the original build, and each panel is the region of the figure that the
page layout uses. The region is given in mm from the top-left corner of the figure. The PDF keeps
the vector content of the region. The PDF has no creation date, so a run writes the same bytes
each time.
"""
from __future__ import annotations

from pathlib import Path

MM = 1 / 25.4          # inches per mm


def region_bbox(fig, crop_mm):
    """The matplotlib Bbox (inches, origin bottom-left) of a region (x0, y0, x1, y1) in mm, origin top-left."""
    from matplotlib.transforms import Bbox
    _, h = fig.get_size_inches()
    x0, y0, x1, y1 = crop_mm
    return Bbox.from_extents(x0 * MM, h - y1 * MM, x1 * MM, h - y0 * MM)


def save_panel(fig, out: Path, base: str, crop_mm=None, png_dpi: float = 600,
               pdf_dpi: float | str | None = None) -> list[Path]:
    """Write <base>.pdf and <base>.png to out. crop_mm: the region in mm (x0, y0, x1, y1) from the
    top-left corner, or None for the whole figure. pdf_dpi: the resolution of the rasterized layers
    of the PDF (None: the default of matplotlib, 100 dpi). Returns the paths."""
    out.mkdir(parents=True, exist_ok=True)
    kw = {} if crop_mm is None else {"bbox_inches": region_bbox(fig, crop_mm)}
    pdf, png = out / f"{base}.pdf", out / f"{base}.png"
    pdf_kw = {} if pdf_dpi is None else {"dpi": pdf_dpi}
    fig.savefig(pdf, metadata={"CreationDate": None}, **pdf_kw, **kw)
    fig.savefig(png, dpi=png_dpi, **kw)
    return [pdf, png]


def png_size(path: Path) -> tuple[int, int] | None:
    """(width, height) in pixels of a PNG file, or None when the file is not a PNG."""
    import struct
    with open(path, "rb") as fh:
        head = fh.read(24)
    if head[:8] != b"\x89PNG\r\n\x1a\n":
        return None
    return struct.unpack(">II", head[16:24])
