"""The font of the figure panels: Arial (see src/tgrn_paper/NOTICE).

The panels name the font family "Arial". Chrome (kaleido) finds it through the font system of the
computer. The layout code also measures text widths with a TrueType file, for the label placement
and the overlap checks. That file is the Arial file when it is installed. Otherwise it is Liberation
Sans, which has the same character widths as Arial, so the layout does not change. Most Linux
systems also show Liberation Sans in place of Arial. When neither font is found, the widths come
from an estimate, and the label layout can differ from the published panel.

The matplotlib panels use the same files (setup_matplotlib). Glyphs that the font does not have
come from DejaVu Sans, one glyph at a time, and math symbols from STIX Sans. Both come with
matplotlib.
"""
from __future__ import annotations

import os
import sys
from functools import lru_cache
from pathlib import Path

PLOTLY_FONT = "Arial"

_STYLES = ("regular", "bold", "italic", "bolditalic")
# File names of the four faces: msttcorefonts (Linux), Windows and macOS names, then Liberation Sans.
ARIAL_FILES = {
    "regular": ["Arial.ttf", "arial.ttf"],
    "bold": ["Arial_Bold.ttf", "arialbd.ttf", "Arial Bold.ttf"],
    "italic": ["Arial_Italic.ttf", "ariali.ttf", "Arial Italic.ttf"],
    "bolditalic": ["Arial_Bold_Italic.ttf", "arialbi.ttf", "Arial Bold Italic.ttf"],
}
LIBERATION_FILES = {
    "regular": ["LiberationSans-Regular.ttf"],
    "bold": ["LiberationSans-Bold.ttf"],
    "italic": ["LiberationSans-Italic.ttf"],
    "bolditalic": ["LiberationSans-BoldItalic.ttf"],
}


def _font_dirs() -> list[Path]:
    home = Path.home()
    dirs = [home / ".fonts", home / ".local/share/fonts", Path("/usr/share/fonts"),
            Path("/usr/local/share/fonts"), Path("/Library/Fonts"),
            Path("/System/Library/Fonts/Supplemental"), home / "Library/Fonts"]
    if sys.platform == "win32":
        dirs.append(Path(os.environ.get("WINDIR", "C:/Windows")) / "Fonts")
    return [d for d in dirs if d.is_dir()]


@lru_cache(maxsize=1)
def _font_files() -> dict[str, Path]:
    """File name -> path of the first file with that name in the font folders."""
    out: dict[str, Path] = {}
    for d in _font_dirs():
        for root, _dirs, files in os.walk(d):
            for f in files:
                out.setdefault(f, Path(root) / f)
    return out


def _style(bold: bool = False, italic: bool = False) -> str:
    return ("bold" if bold else "") + ("italic" if italic else "") or "regular"


@lru_cache(maxsize=None)
def ttf_path(bold: bool = False, italic: bool = False) -> str | None:
    """The TrueType file that measures text: Arial, else Liberation Sans, else None."""
    files = _font_files()
    style = _style(bold, italic)
    for names in (ARIAL_FILES[style], LIBERATION_FILES[style]):
        for n in names:
            if n in files:
                return str(files[n])
    return None


def measure_font() -> str:
    """The name of the font that measures text, for the run log."""
    p = ttf_path()
    if p is None:
        return "none found (estimated widths)"
    family = "Arial" if Path(p).name in ARIAL_FILES["regular"] else "Liberation Sans"
    return f"{family} ({p})"


# ---------------------------------------------------------------- matplotlib
MPL_FALLBACK = "DejaVu Sans"


def mpl_family() -> str:
    """The family name of the matplotlib panels: Arial, else Liberation Sans, else DejaVu Sans."""
    p = ttf_path()
    if p is None:
        return MPL_FALLBACK
    return "Arial" if Path(p).name in ARIAL_FILES["regular"] else "Liberation Sans"


def setup_matplotlib(rc: dict | None = None) -> dict:
    """Reset matplotlib to its defaults, then apply the font settings of the panels and rc.

    The four faces of the font are added to the font manager. The text and the mathtext use the
    font (rm, it, bf, sf), with DejaVu Sans as the glyph fallback and STIX Sans for math symbols.
    The PDF files embed the fonts as TrueType (Type 42). Returns the settings applied.
    """
    import matplotlib
    from matplotlib import font_manager as fm

    matplotlib.rcdefaults()
    family = mpl_family()
    if family != MPL_FALLBACK:
        for bold, italic in ((False, False), (True, False), (False, True), (True, True)):
            p = ttf_path(bold=bold, italic=italic)
            if p is not None:
                fm.fontManager.addfont(p)
    applied = {
        "font.family": [family, MPL_FALLBACK],
        "font.sans-serif": [family, MPL_FALLBACK],
        "mathtext.fontset": "custom",
        "mathtext.rm": family,
        "mathtext.it": f"{family}:italic",
        "mathtext.bf": f"{family}:bold",
        "mathtext.bfit": f"{family}:bold:italic",
        "mathtext.sf": family,
        "mathtext.cal": f"{family}:italic",
        "mathtext.fallback": "stixsans",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    }
    applied.update(rc or {})
    matplotlib.rcParams.update(applied)
    return applied
