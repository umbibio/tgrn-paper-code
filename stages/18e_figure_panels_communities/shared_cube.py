"""PROVISIONAL (2026-10-26): one consensus-map cube glyph for Fig 3E step 1 and Fig 5A step 1.

Idea taken from KZ's paper/py/schematics/cell_schematic_style.py (ToxoMap_Cell 055fd18, Schematic.cube):
the same tensor drawn with identical geometry in both panels, differing only in the highlighted slice.
  - factor slice (3E): one factor = a window x gene plane: thin row on the front face, the same row on the
    side face, and a translucent plane running into the depth (KZ's three-part highlight);
  - gene slice (5A): one gene = a factor x window plane part-way into the depth (translucent fill + outline).
Used by build_fingerprint_overview.py --kz-cube (Fig 3E) and build_fingerprint_schematic.py --kz-cube (Fig 5A).
Our house values are kept (px canvas, 6 pt labels, our grays, rea002 gold, pair magenta); only the glyph
is shared.  `caps` adds the A and E slabs on top of the identical R body (variant B of Fig 5A).

Works with the Canvas classes of fig3/scripts/build_fingerprint_overview.py and
fig4/scripts/build_fingerprint_schematic.py (text / rect / line / poly with the same signatures).
"""
import math

CELL = 2.0                    # px per window and per factor: front face 48 x 42 px
NX, NY = 24, 21               # windows across, factors down
DVX, DVY = 24.0, -14.0        # depth vector (genes into the page), 30 degrees
CAP = 5.0                     # A / E slab height (variant B only)
COL_FACE_TOP = "#f2f2f2"
COL_FACE_SIDE = "#e9e9e9"
COL_EDGE = "#9a9a9a"
COL_CELL = "#ededed"
COL_HOUR = "#d4d4d4"
COL_LABEL = "#52514e"
FILL_OP = 0.25                # translucent plane, both slice kinds
LINE_W = 0.8                  # slice outline, both slice kinds


def mix(hex_color, frac):
    c = [int(hex_color[i:i + 2], 16) for i in (1, 3, 5)]
    return "#" + "".join(f"{round(255 + (v - 255) * frac):02x}" for v in c)


def draw_cube(cv, x, y, factor_rows=(), gene_depth=None, color="#c2185b", labels=None, fs=8.0,
              caps=None):
    """x, y: top-left of the R front face (px, y down).  factor_rows: row indices (0 = top factor) of
    highlighted factor slices.  gene_depth in (0, 1): depth of a highlighted gene slice.  caps: None or
    [(letter, colour, frac), ...] slabs stacked on top (top first).  Returns the geometry."""
    W, H = NX * CELL, NY * CELL
    dx, dy = DVX, DVY
    ncap = len(caps) if caps else 0
    yt = y - ncap * CAP                                       # top of the whole front face
    # side and top faces
    cv.poly([(x + W, yt), (x + W + dx, yt + dy), (x + W + dx, y + H + dy), (x + W, y + H)],
            fill=COL_FACE_SIDE, line=COL_EDGE, lw=0.5)
    top_fill = mix(caps[0][1], caps[0][2]) if caps else COL_FACE_TOP
    cv.poly([(x, yt), (x + W, yt), (x + W + dx, yt + dy), (x + dx, yt + dy)], fill=top_fill, line=COL_EDGE, lw=0.5)
    for k, (_, col, frac) in enumerate(caps or []):           # cap bands on the side face
        ya, yb = yt + k * CAP, yt + (k + 1) * CAP
        cv.poly([(x + W, ya), (x + W + dx, ya + dy), (x + W + dx, yb + dy), (x + W, yb)],
                fill=mix(col, frac), line=COL_EDGE, lw=0.3)
        cv.rect(x, ya, x + W, yb, fill=mix(col, frac), line=COL_EDGE, lw=0.5)
    # R front face: every window x factor cell, 1 h lines a step darker
    cv.rect(x, y, x + W, y + H, fill="white", line=COL_EDGE, lw=0.5)
    for i in range(1, NX):
        cv.line(x + i * CELL, y, x + i * CELL, y + H, color=COL_HOUR if i % 4 == 0 else COL_CELL,
                lw=0.4 if i % 4 == 0 else 0.25)
    for j in range(1, NY):
        cv.line(x, y + j * CELL, x + W, y + j * CELL, color=COL_CELL, lw=0.25)
    for k in range(1, 6):                                     # depth lines on the top and side faces
        f = k / 6
        cv.line(x + f * dx, yt + f * dy, x + W + f * dx, yt + f * dy, color=COL_HOUR, lw=0.25)
        cv.line(x + W + f * dx, yt + f * dy, x + W + f * dx, y + H + f * dy, color=COL_HOUR, lw=0.25)
    # factor slices: front row + side row (solid) and the plane into the depth (translucent)
    for i in factor_rows:
        yi = y + i * CELL
        cv.poly([(x, yi), (x + W, yi), (x + W + dx, yi + dy), (x + dx, yi + dy)], fill=color, opacity=FILL_OP)
        cv.poly([(x, yi), (x + W, yi), (x + W + dx, yi + dy), (x + dx, yi + dy)], line=color, lw=LINE_W * 0.6)
        cv.rect(x, yi, x + W, yi + CELL, fill=color, line=color, lw=0.3, opacity=0.9)
        cv.poly([(x + W, yi), (x + W, yi + CELL), (x + W + dx, yi + CELL + dy), (x + W + dx, yi + dy)],
                fill=color, line=color, lw=0.3, opacity=0.9)
    # gene slice: one factor x window plane at depth t (whole front-face height, caps included)
    if gene_depth is not None:
        t = gene_depth
        pts = [(x + t * dx, yt + t * dy), (x + W + t * dx, yt + t * dy), (x + W + t * dx, y + H + t * dy),
               (x + t * dx, y + H + t * dy)]
        cv.poly(pts, fill=color, opacity=FILL_OP)
        cv.poly(pts, line=color, lw=LINE_W)
    # outline on top
    for pts in ([(x, yt), (x + W, yt), (x + W, y + H), (x, y + H)],
                [(x, yt), (x + dx, yt + dy), (x + W + dx, yt + dy), (x + W, yt)],
                [(x + W, yt), (x + W + dx, yt + dy), (x + W + dx, y + H + dy), (x + W, y + H)]):
        cv.poly(pts, line=COL_EDGE, lw=0.5)
    if labels:
        cv.text(x - (13 if caps else 6), y + H / 2, labels["factors"], color=COL_LABEL, angle=-90, xanchor="center",
                yanchor="middle", size=fs)
        cv.text(x + W / 2 - 6, y + H + 1.5, labels["windows"], color=COL_LABEL, xanchor="center", size=fs)
        ang = math.degrees(math.atan2(dy, dx))
        nx_, ny_ = -dy / math.hypot(dx, dy), dx / math.hypot(dx, dy)
        cv.text(x + W + 0.6 * dx + 6 * nx_, y + H + 0.6 * dy + 6 * ny_, labels["genes"], color=COL_LABEL,
                angle=ang, xanchor="center", yanchor="middle", size=fs)
    return dict(x=x, y=y, yt=yt, w=W, h=H, dx=dx, dy=dy, right=x + W + dx)
