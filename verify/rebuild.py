"""Rebuild all ten graph files in graphs/ from the text of the note with construction.py
and compare bit for bit; check the parameters of every file and of the complements.

Conventions (note, Section 3.2, Examples 3.7-3.9 and Table 2):
  q = 3: H = H3 of Example 3.7, directions (D0,D1,D2) = (horizontal, vertical, slope 1),
         delta(a,e) = D_{a+e mod 3}; twist: pi between packets (0,0),(1,0) is b -> -b.
  q = 4: H = H4 of Example 3.8 (Table 2), directions (D0,...,D3) = (horizontal, slope 1, vertical,
         slope -1), delta(a,e) = D_{a+e mod 4}; twist: pi = the 3-cycle (0 1 2).
  q = 5: H = field formula, directions D_k = slope k (k = 0..3), D_4 vertical,
         delta(a,e) = D_{a+e mod 5}.
Rows at packet (g,y) for packet (h,u): t*((h-g) mod (q+1) - 1) + u; column q*j + a.
"""
import sys
import time
import numpy as np
sys.path.insert(0, __import__('os').path.dirname(__file__))
from construction import build, g6decode, srg_params, packet_order, reorder, directions, Field, H3_PACKET
from gh_formula import formula

G = __import__('os').path.join(__import__('os').path.dirname(__file__), '..', 'graphs')


def table(q, order):
    """delta(a,e) = position in directions(F_{q-1}) of the note's D_{a+e mod q};
    order[k] = the note's D_k as an index into directions(F_{q-1})."""
    return [[order[(a + e) % q] for e in range(q)] for a in range(q)]


D2 = directions(Field(2))   # [(1,0),(1,1),(0,1)]
D3 = directions(Field(3))   # [(1,0),(1,1),(1,2),(0,1)]
D4 = directions(Field(4))   # [(1,0),(1,1),(1,2),(1,3),(0,1)]
CONV = {
    3: dict(H=H3_PACKET, delta=table(3, [D2.index((1, 0)), D2.index((0, 1)), D2.index((1, 1))]),
            twist={((0, 0), (1, 0)): (0, 2, 1)}),
    4: dict(H=None, delta=table(4, [D3.index((1, 0)), D3.index((1, 1)), D3.index((0, 1)), D3.index((1, 2))]),
            twist={((0, 0), (1, 0)): (1, 2, 0, 3)}),
    5: dict(H=formula(5)[0].tolist(), delta=table(5, [0, 1, 2, 3, 4]), twist=None),
}
NAMES = {3: ((153, 56, 19, 21), (153, 96, 60, 60)), 4: ((736, 195, 50, 52), (736, 540, 396, 396)),
         5: ((2425, 504, 103, 105), (2425, 1920, 1520, 1520))}


def fname(p, twist):
    return 'srg' + '_'.join(map(str, p)) + ('_twist' if twist else '') + '.g6'


def main(qs):
    ok = True
    for q in qs:
        c = CONV[q]
        for twist in (False, True):
            if twist and c['twist'] is None:
                continue
            t0 = time.time()
            A, V = build(q, perms=c['twist'] if twist else None, H=c['H'], delta=c['delta'])
            B = reorder(A, packet_order(V, q))
            p, pc = NAMES[q]
            F = g6decode(open(f'{G}/{fname(p, twist)}').read())
            Fc = g6decode(open(f'{G}/{fname(pc, twist)}').read())
            n = len(F)
            same = np.array_equal(B, F)
            comp = np.array_equal(Fc, 1 - F - np.eye(n, dtype=np.int64))
            sp, spc = srg_params(F), srg_params(Fc)
            good = same and comp and sp == p and spc == pc
            ok &= good
            print(f'q={q} {"twist" if twist else "first"}: rebuilt == {fname(p, twist)}: {same}; '
                  f'complement file: {comp}; parameters {sp} / {spc}', flush=True)
    print('ALL REBUILDS PASS' if ok else 'REBUILD FAILURE')
    return ok


if __name__ == '__main__':
    qs = [int(x) for x in sys.argv[1:]] or [3, 4, 5]
    sys.exit(0 if main(qs) else 1)
