"""Test of Theorem 7.3 (rigidity and exact count at order 153) on a subfamily.

Fix the indexing of rebuild.py (q = 3).  Vary the matchings pi_{P,R} on a set E of five
external packet pairs (containing a triangle) over all 6^5 = 7776 choices, identity
elsewhere.  The theorem says two members are isomorphic exactly when they differ by
packet translations b -> b + z_P, which act on an edge P -> R (P < R) with
pi(x) = s x + u by  u -> u + z_R - s z_P.  Inside the subfamily the admissible z keep
every identity edge outside E fixed.  We compare

  * the number of orbits of these translations on the 7776 choices, with
  * the number of isomorphism classes found by bliss (python-igraph),

and the automorphism group orders.  Usage: python family153.py [workers]"""
import sys
import os
import itertools
import collections
from multiprocessing import Pool
import numpy as np
import igraph as ig
sys.path.insert(0, os.path.dirname(__file__))
from construction import build
from rebuild import CONV

q, t = 3, 2
PERMS = list(itertools.permutations(range(3)))          # 6 bijections of F_3
E = [((0, 0), (1, 0)), ((1, 0), (2, 0)), ((0, 0), (2, 0)), ((0, 0), (3, 0)), ((1, 1), (2, 1))]
PACKETS = [(g, y) for g in range(4) for y in range(2)]
ALL_EDGES = [(P, R) for P, R in itertools.combinations(PACKETS, 2) if P[0] != R[0]]


def affine(p):
    """pi(x) = s x + u over F_3."""
    u = p[0]
    s = (p[1] - u) % 3
    assert all(p[x] == (s * x + u) % 3 for x in range(3)) and s in (1, 2)
    return s, u


def predicted_classes():
    zs = []
    for z in itertools.product(range(3), repeat=8):
        zd = dict(zip(PACKETS, z))
        if all(zd[P] == zd[R] for P, R in ALL_EDGES if (P, R) not in E):
            zs.append(zd)
    seen, classes = set(), 0
    orbit_of = {}
    for choice in itertools.product(range(6), repeat=len(E)):
        if choice in seen:
            continue
        classes += 1
        orb = set()
        for zd in zs:
            img = []
            for (P, R), c in zip(E, choice):
                s, u = affine(PERMS[c])
                u2 = (u + zd[R] - s * zd[P]) % 3
                img.append(PERMS.index(tuple((s * x + u2) % 3 for x in range(3))))
            orb.add(tuple(img))
        for o in orb:
            orbit_of[o] = classes
        seen |= orb
    return classes, orbit_of, len(zs)


def blocks():
    """Adjacency of the base graph and, for each edge of E and each pi, its P x R block."""
    c = CONV[3]
    A0, V = build(3, H=c['H'], delta=c['delta'])
    pk = [None if v[0] == 'Q' else (v[1], v[2][1]) for v in V]
    idx = {P: np.array([i for i, x in enumerate(pk) if x == P]) for P in PACKETS}
    B = {}
    for e in E:
        for k, p in enumerate(PERMS):
            A, _ = build(3, perms={e: p}, H=c['H'], delta=c['delta'])
            B[e, k] = A[np.ix_(idx[e[0]], idx[e[1]])]
    return A0, idx, B


def init():
    global A0, IDX, BLK
    A0, IDX, BLK = blocks()


def canon(choice):
    A = A0.copy()
    for e, k in zip(E, choice):
        I, J = IDX[e[0]], IDX[e[1]]
        A[np.ix_(I, J)] = BLK[e, k]
        A[np.ix_(J, I)] = BLK[e, k].T
    G = ig.Graph.Adjacency(A.tolist(), mode='undirected')
    perm = G.canonical_permutation(sh='fl')
    key = hash(tuple(sorted(G.permute_vertices(perm).get_edgelist())))
    return choice, key, G.count_automorphisms(sh='fl')


if __name__ == '__main__':
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    npred, orbit_of, nz = predicted_classes()
    choices = list(itertools.product(range(6), repeat=len(E)))
    with Pool(workers, initializer=init) as pool:
        res = pool.map(canon, choices, chunksize=64)
    keys = {}
    aut = collections.Counter()
    for choice, key, a in res:
        keys.setdefault(key, set()).add(orbit_of[choice])
        aut[a] += 1
    consistent = all(len(v) == 1 for v in keys.values())
    print(f'subfamily: {len(choices)} choices on {len(E)} edges; admissible translations {nz}')
    print(f'predicted classes (translation orbits) {npred}; bliss classes {len(keys)}; '
          f'each bliss class is one orbit: {consistent}')
    print('automorphism group orders', dict(sorted(aut.items())))
    ok = consistent and npred == len(keys)
    print('FAMILY153 PASS' if ok else 'FAMILY153 FAIL')
    sys.exit(0 if ok else 1)
