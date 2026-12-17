"""All eighteen graph files in graphs/: parameters (exact common-neighbor counts), the
complement relation, and automorphism group orders (bliss via python-igraph)."""
import os
import sys
import numpy as np
import igraph as ig
sys.path.insert(0, os.path.dirname(__file__))
from construction import g6decode, srg_params

G = os.path.join(os.path.dirname(__file__), '..', 'graphs')
PAIRS = [((153, 56, 19, 21), (153, 96, 60, 60), ('', '_twist'), (3, 1)),
         ((351, 110, 37, 33), (351, 240, 162, 168), ('', '_twist'), (3, 1)),
         ((736, 195, 50, 52), (736, 540, 396, 396), ('', '_twist'), (4, 1)),
         ((1225, 264, 63, 55), (1225, 960, 750, 760), ('', '_twist'), (5, 1)),
         ((2425, 504, 103, 105), (2425, 1920, 1520, 1520), ('',), (None,))]
name = lambda p, suf: 'srg' + '_'.join(map(str, p)) + suf + '.g6'
ok = True
for p, pc, sufs, auts in PAIRS:
    for suf, aut in zip(sufs, auts):
        A = g6decode(open(os.path.join(G, name(p, suf))).read())
        C = g6decode(open(os.path.join(G, name(pc, suf))).read())
        n = len(A)
        comp = np.array_equal(C, 1 - A - np.eye(n, dtype=np.int64))
        sp, sc = srg_params(A), srg_params(C)
        line = f'{name(p, suf)}: {sp}, complement {sc}, complement relation {comp}'
        good = sp == p and sc == pc and comp
        if aut is not None:
            a = ig.Graph.Adjacency(A.tolist(), mode='undirected').count_automorphisms(sh='fl')
            line += f', |Aut| = {a}'
            good &= a == aut
        print(line, flush=True)
        ok &= good
print('FILES PASS' if ok else 'FILES FAIL')
sys.exit(0 if ok else 1)
