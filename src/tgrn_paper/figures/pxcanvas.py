"""A plotly "pixel canvas" for the panels of Fig 1 (see src/tgrn_paper/NOTICE).

One figure whose x and y axes span the panel in layout px (y down), so each mark and label is at an
exact print position (1 px = 1/96 in). export() writes the PDF and a PNG at scale 3.2 (307 dpi).
"""
from __future__ import annotations

from pathlib import Path

import plotly.graph_objects as go

from tgrn_paper.figures import kaleido_compat  # noqa: F401
from tgrn_paper.figures.fonts import PLOTLY_FONT, ttf_path

FONT = PLOTLY_FONT
FS = 8                         # px; 8 px = 6 pt, the smallest text
COL_TEXT = "#222222"
COL_MUTED = "#666666"
IMG_SCALE = 3.2

_F: dict = {}


def text_w(s: str, size: float = FS, bold: bool = False) -> float:
    """Width of s in px, measured with the font file of fonts.ttf_path()."""
    if bold not in _F:
        path = ttf_path(bold=bold)
        if path is None:
            _F[bold] = None
        else:
            from PIL import ImageFont
            _F[bold] = ImageFont.truetype(path, 100)
    f = _F[bold]
    if f is None:
        return len(s) * size * 0.56
    return f.getlength(s) * size / 100.0


class Canvas:
    def __init__(self, w, h):
        self.w, self.h = w, h
        self.fig = go.Figure()
        self.texts = []        # (label, x0, y0, x1, y1) for the overlap checks

    # --- marks --------------------------------------------------------------
    def rect(self, x0, y0, x1, y1, fill, line=None, lw=0.6, layer="above"):
        self.fig.add_shape(type="rect", x0=x0, y0=y0, x1=x1, y1=y1, layer=layer,
                           fillcolor=fill, line=dict(color=line or "rgba(0,0,0,0)",
                                                     width=lw if line else 0))

    def line(self, x0, y0, x1, y1, color, lw=0.7, dash="solid", layer="above"):
        self.fig.add_shape(type="line", x0=x0, y0=y0, x1=x1, y1=y1, layer=layer,
                           line=dict(color=color, width=lw, dash=dash))

    def path(self, d, color, lw=0.6):
        self.fig.add_shape(type="path", path=d, layer="above",
                           line=dict(color=color, width=lw))

    def text(self, x, y, s, size=FS, anchor="left", bold=False, italic=False,
             color=COL_TEXT, angle=None, valign="middle"):
        body = f"<b>{s}</b>" if bold else s
        body = f"<i>{body}</i>" if italic else body
        kw = dict(textangle=angle) if angle else {}
        self.fig.add_annotation(x=x, y=y, xref="x", yref="y", text=body, showarrow=False,
                                xanchor=anchor, yanchor=valign, align=anchor, borderpad=0,
                                font=dict(size=size, color=color, family=FONT), **kw)
        w = text_w(s.replace("<sub>", "").replace("</sub>", ""), size, bold)
        if angle:
            self.texts.append((s, x - size / 2, y - w / 2, x + size / 2, y + w / 2))
        else:
            x0 = {"left": x, "center": x - w / 2, "right": x - w}[anchor]
            self.texts.append((s, x0, y - size / 2, x0 + w, y + size / 2))

    # --- output -------------------------------------------------------------
    def finish(self):
        ax = dict(visible=False, showgrid=False, zeroline=False, fixedrange=True)
        self.fig.update_layout(
            width=self.w, height=self.h, margin=dict(l=0, r=0, t=0, b=0),
            paper_bgcolor="white", plot_bgcolor="white", showlegend=False,
            font=dict(family=FONT, size=FS, color=COL_TEXT),
            xaxis=dict(range=[0, self.w], **ax),
            yaxis=dict(range=[self.h, 0], **ax))
        return self.fig

    def check_overlaps(self, name, tol=0.3):
        bad = []
        for i, a in enumerate(self.texts):
            for b in self.texts[i + 1:]:
                if (min(a[3], b[3]) - max(a[1], b[1]) > tol and
                        min(a[4], b[4]) - max(a[2], b[2]) > tol):
                    bad.append((a[0], b[0]))
            if a[1] < -0.5 or a[3] > self.w + 0.5 or a[2] < -0.5 or a[4] > self.h + 0.5:
                bad.append((a[0], "<canvas edge>"))
        if bad:
            print(f"  [{name}] text overlaps: {bad}")
        return bad


def export(fig: go.Figure, out: Path, base: str, scale: float = IMG_SCALE) -> list[Path]:
    """Write <base>.pdf and <base>.png (at the given scale) to out. Returns the paths."""
    out.mkdir(parents=True, exist_ok=True)
    png, pdf = out / f"{base}.png", out / f"{base}.pdf"
    fig.write_image(str(png), scale=scale)
    fig.write_image(str(pdf))
    return [pdf, png]
