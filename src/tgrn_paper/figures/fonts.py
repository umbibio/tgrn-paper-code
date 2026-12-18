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


# ---------------------------------------------------------------- reportlab (text measurement)
# Some panels measure text with reportlab (stringWidth), as in the original scripts. The font names
# are those of fig_fonts.py. Characters that the font does not have are measured with DejaVu Sans.
RL_FONT = "Arial"
RL_BOLD = "Arial-Bold"
RL_ITALIC = "Arial-Italic"
RL_BOLDITALIC = "Arial-BoldItalic"
RL_FALLBACK = {RL_FONT: "DejaVuSans", RL_BOLD: "DejaVuSans-Bold",
               RL_ITALIC: "DejaVuSans", RL_BOLDITALIC: "DejaVuSans-Bold"}
_RL_FACES = {RL_FONT: (False, False), RL_BOLD: (True, False), RL_ITALIC: (False, True),
             RL_BOLDITALIC: (True, True)}
_RL_DONE = False


def dejavu_path(bold: bool = False) -> str:
    """DejaVu Sans of the system, else the copy that comes with matplotlib."""
    name = "DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf"
    files = _font_files()
    if name in files:
        return str(files[name])
    import matplotlib
    return str(Path(matplotlib.get_data_path()) / "fonts" / "ttf" / name)


@lru_cache(maxsize=1)
def _cmap() -> frozenset:
    from fontTools.ttLib import TTFont
    p = ttf_path()
    return frozenset(TTFont(p).getBestCmap()) if p else frozenset()


def font_has(ch: str) -> bool:
    """True if the regular face of the panel font has the character ch."""
    return ord(ch) in _cmap() or ch in "\n\r\t"


def register_reportlab() -> None:
    """Register the four faces of the panel font (Arial, else Liberation Sans) with reportlab under
    the Arial names, and DejaVu Sans as the per-glyph fallback. Safe to call more than once."""
    global _RL_DONE
    if _RL_DONE:
        return
    from reportlab.lib.fonts import addMapping
    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.ttfonts import TTFont
    for name, (bold, italic) in _RL_FACES.items():
        p = ttf_path(bold=bold, italic=italic)
        if p is None:
            raise RuntimeError("Arial or Liberation Sans is needed to measure the text of the panels")
        pdfmetrics.registerFont(TTFont(name, p))
        if RL_FALLBACK[name] not in pdfmetrics.getRegisteredFontNames():
            pdfmetrics.registerFont(TTFont(RL_FALLBACK[name], dejavu_path(bold)))
    pdfmetrics.registerFontFamily(RL_FONT, normal=RL_FONT, bold=RL_BOLD, italic=RL_ITALIC,
                                  boldItalic=RL_BOLDITALIC)
    for (b, i), name in {(0, 0): RL_FONT, (1, 0): RL_BOLD, (0, 1): RL_ITALIC, (1, 1): RL_BOLDITALIC}.items():
        addMapping(RL_FONT, b, i, name)
    _RL_DONE = True


def rl_pieces(text: str, font: str) -> list[tuple[str, str]]:
    """[(segment, font)]: the characters that the font does not have go to the DejaVu fallback."""
    fb = RL_FALLBACK.get(font)
    if fb is None:
        return [(text, font)] if text else []
    out: list[list[str]] = []
    for ch in text:
        f = font if font_has(ch) else fb
        if out and out[-1][1] == f:
            out[-1][0] += ch
        else:
            out.append([ch, f])
    return [(a, b) for a, b in out]


def rl_width(text: str, font: str, size: float) -> float:
    """reportlab stringWidth with the per-glyph fallback."""
    from reportlab.pdfbase.pdfmetrics import stringWidth
    register_reportlab()
    return sum(stringWidth(t, f, size) for t, f in rl_pieces(text, font))
