"""Colors of the figure panels (see src/tgrn_paper/NOTICE).

Differential expression and regulation mode (ColorBrewer, the same in all figures):
    activated target = down in KD = blue
    repressed target = up in KD   = red
The dark pair marks direct targets. The light tints mark indirect targets (Fig 1G).
"""

ACT = "#2171b5"          # activated, down in KD
REP = "#cb181d"          # repressed, up in KD
ACT_TINT = "#c6dbef"
REP_TINT = "#fcbba1"

# Cell-cycle phases: colors and the RH phase boundaries (h) of Fig 1 and Fig 3D
PHASE_COL = {"G1a": "#4a3aa7", "G1b": "#2a78d6", "S": "#1baf7a", "M": "#eda100", "C": "#e34948"}
PHASES5 = [("G1a", 0.0, 1.6), ("G1b", 1.6, 3.7), ("S", 3.7, 4.9), ("M", 4.9, 5.6), ("C", 5.6, 6.0)]
