"""Shared style for the two figures of the note.

Colors (defined in the preamble of packets.tex):
  valA, valB, valC  elements 0, 1, 2 of F_3 (labels, entries of H, line labels ell_g)
  tySite, tyE2, tyE3, tyE4  edge types (own site, (E2), (E3), (E4)) in Figure 2
"""
S = 0.19          # side of a vertex square (cm)
D = 0.215         # pitch of vertex squares (cm)
VAL = ['valA', 'valB', 'valC']
EMPTY = 'black!12'                    # vertices not highlighted
BOX = r'black!30,rounded corners=2pt'  # frames of groups and packets
RING = r'black,line width=1.0pt'       # marked vertices
PANEL = r'font=\small\bfseries'        # panel letters
HEAD = r'\begin{tikzpicture}[x=1cm,y=1cm,font=\scriptsize]'


def square(out, x, y, color, outline=False):
    out.append(r'\fill[%s] (%.3f,%.3f) rectangle ++(%.3f,%.3f);' % (color, x, y, S, S))
    if outline:
        out.append(r'\draw[black,line width=0.7pt] (%.3f,%.3f) rectangle ++(%.3f,%.3f);' % (x, y, S, S))


def ring(out, x, y, name=None):
    """ring around the square with lower left corner (x, y), with an optional name below."""
    out.append(r'\draw[%s] (%.3f,%.3f) circle (0.17);' % (RING, x + S / 2, y + S / 2))
    if name:
        out.append(r'\node[anchor=north] at (%.3f,%.3f) {$%s$};' % (x + S / 2, y - 0.07, name))


def panel_letter(out, x, y, letter):
    out.append(r'\node[%s] at (%.2f,%.2f) {(%s)};' % (PANEL, x, y, letter))


def legend_square(color):
    return r'\tikz[baseline=-0.1ex]\fill[%s] (0,0) rectangle (%.2f,%.2f);' % (color, S, S)


def value_legend(out, x, y):
    out.append(r'\node[anchor=west] at (%.2f,%.2f) {values in $\mathbb F_3$:\ %s\,$0$\quad %s\,$1$\quad %s\,$2$};'
               % (x, y, legend_square(VAL[0]), legend_square(VAL[1]), legend_square(VAL[2])))
