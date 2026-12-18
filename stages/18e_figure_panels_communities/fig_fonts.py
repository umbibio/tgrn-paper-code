"""The names of the font module of the original figure code (scripts/fig_fonts.py), taken from
tgrn_paper.figures.fonts. The ported scripts keep their import lines unchanged.

Arial is found in the usual font folders, else Liberation Sans (the same character widths).
"""
from tgrn_paper.figures.fonts import (  # noqa: F401
    PLOTLY_FONT,
    RL_BOLD,
    RL_BOLDITALIC,
    RL_FALLBACK,
    RL_FONT,
    RL_ITALIC,
    font_has as arial_has,
    register_reportlab,
    rl_pieces,
    rl_width,
    setup_matplotlib,
    ttf_path,
)


def pil_font(size, bold=False, italic=False):
    """PIL ImageFont of the panel font at size px."""
    from PIL import ImageFont
    return ImageFont.truetype(ttf_path(bold=bold, italic=italic), size)
