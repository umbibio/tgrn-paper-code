"""Single source of truth for the one-page Figure 4 geometry (layout px;
1 plotly layout px = 1/96 in = 0.75 pt; artwork cap 624 x 768 px = 6.5 x 8 in).

    +------------------------+
    | A  fingerprint strip   |      FP_H px tall, full width
    +--------+---------+-----+
    | B      | C detail| D   |      middle row, TOP_H px tall
    |        | E detail| F   |      (D/F/H = IMF images, centred on C/E/G where they fit)
    |        | G detail| H   |
    +--------+---------+-----+
    | I  1x6 network strip   |      bottom row, BOTTOM_H px tall, full width
    +------------------------+

Letters as of 2026-10-17 (fig34 rework, option 1): the fingerprint schematic
is the new A, the old A-G became B-H, the old H (co-occupancy + similarity
core) was dropped and I was rebuilt as a one-row 1x6 strip. The constant names
below keep their pre-rework meaning (A_W = the community-profiles column, now
panel B) so the panel scripts did not need renaming.

Read by build_fingerprint_schematic.py (A), build_profiles.py (B, A_W x TOP_H),
build_community_detail.py (C-H), build_coreg_networks.py (I) and
build_assembled_pdf.py, so the panels are exported at exactly the size the
assembly places them at.  Every "1-page" output carries SUFFIX in its file
name; the older variants are untouched.

The CURRENT page is Figure 5 (bottom section: FP5_H, SLIDE_H, STACK5_H,
B5_H); the Figure 4 constants above (FP_H, TOP_H, BOTTOM_H, ...) still size the
old Figure 4 *_1page variants (e.g. fig4_community_profiles_prop_vote_1page).
"""

SUFFIX = "_1page"

ART_W = 624                  # 6.5 in
ART_H = 768                  # 8.0 in
ROW_GAP = 8                  # between the three rows
FP_H = 150                   # fingerprint schematic strip (A)
BOTTOM_H = 142               # network strip (I)
TOP_H = ART_H - FP_H - BOTTOM_H - 2 * ROW_GAP   # 460 px = 4.79 in (B-H row, unchanged)

# middle row widths (+ 2 gutters) = ART_W
A_W = 268                    # community profiles (panel B); was 308, 40 px moved to the IMF column (user, 2026-10-01)
DETAIL_W = 196
IMF_PX = 140                 # IMF image width, 1.46 in (was 100)
TOP_GUTTER = (ART_W - A_W - DETAIL_W - IMF_PX) / 2.0   # 10 px
STACK_GAP = 6                # between the three detail panels

# bottom row: I spans the full width
I_W = ART_W

# pre-2026-10-17 bottom row (old H | old I as a 2x3 grid, 300 px tall); kept so
# build_coreg_networks.py rebuilds those *_1page variants at their original size
OLD_BOTTOM_H = 300
OLD_H_W = 208
OLD_I_W = 408

assert TOP_H == 460
assert A_W + DETAIL_W + IMF_PX + 2 * TOP_GUTTER == ART_W
assert TOP_GUTTER >= 0 and OLD_H_W + OLD_I_W <= ART_W

# ---------------------------------------------------------------------------
# Figure 5 (this folder's figure, renumbered from Figure 4 on 2026-10-22; the
# folder and file names keep "fig4").  The old bottom strip (I) is gone; the
# middle row now has panel B as a tall left column and, on the right, the
# 8-card peak wheel (C) above the detail/IMF stack (D-I):
#
#     +------------------------+
#     | A  fingerprint strip   |      FP5_H
#     +--------+---------------+      ROW_GAP
#     | B      | C  peak wheel |      SLIDE_H  (C = SLIDE_W x SLIDE_H)
#     |        +-------+-------+      ROW_GAP
#     |        | D det.| E IMF |      STACK5_H (D/F/H detail, E/G/I IMF)
#     |        | F det.| G IMF |
#     |        | H det.| I IMF |
#     +--------+-------+-------+
#
# Promoted from the "_trial8" page on 2026-10-22: A compacted (150 -> 138 px:
# tighter line pitch, fonts unchanged), C = 8 cards + the wheel, then the C
# cards made narrower (21.5 -> 18.7 px each, C 189 -> 163 px) and those 26 px
# given back to the D/F/H stack (422 -> 448 px) so its factor labels are 6 pt
# again.  Total artwork height 765 px (as the pre-trial page), so the 15-line
# caption keeps its >= 24 pt bottom margin at a 26 pt top margin.
#
# B = A_W x B5_H: on-interval timeline (8 px/h), phase strip along its top, and
# two heat-map blocks on its right -- hyperLOPIT compartment enrichment (gray)
# | divider | functional-annotation proportions (teal), one column pitch
# (build_profiles.build_fig5b).
FP5_H = 138                                 # A
SLIDE_W = ART_W - A_W - TOP_GUTTER          # 346 px: the right column
SLIDE_H = 163                               # C: card key 10 + 8 cards x 18.7 + 7 x 0.5 px gaps
STACK5_H = 448                              # D-I detail / IMF stack (factor rows ~7.5 px, 6 pt labels)
B5_H = SLIDE_H + ROW_GAP + STACK5_H         # panel B spans C + gap + the detail stack (619 px)
B5_MARGIN_L, B5_MARGIN_R = 24, 6
B5_HEAT_GAP_PX = 8                          # timeline <-> heat map (holds the link end marker)
B5_V3_TIMELINE_PX = 96                      # 3-15 h at 8 px/h
B5_V3_DIV_PX = 4.0                          # gray block | divider | teal block
B5_V3_HEAT_PX = A_W - B5_MARGIN_L - B5_MARGIN_R - B5_V3_TIMELINE_PX - B5_HEAT_GAP_PX   # 134 px for both blocks
# the earlier single-block B (timeline 10 px/h, gray block only); no longer built,
# kept for planning/fig5b_annotation_overlay_2026-10-22/scripts/mockups.py
B5_TIMELINE_PX = 120
B5_HEAT_PX = A_W - B5_MARGIN_L - B5_MARGIN_R - B5_TIMELINE_PX - B5_HEAT_GAP_PX   # 110 px

assert SLIDE_W == DETAIL_W + IMF_PX + TOP_GUTTER
assert FP5_H + ROW_GAP + SLIDE_H + ROW_GAP + STACK5_H == 765 <= ART_H
assert FP5_H + ROW_GAP + B5_H <= ART_H
assert B5_V3_HEAT_PX == B5_HEAT_PX + (B5_TIMELINE_PX - B5_V3_TIMELINE_PX)
