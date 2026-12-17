"""Random members of the coordinate model (note, Section 3.2 and Theorem 3.3).

  * q = 3, 4: random matchings together with random row and column bijections and random
    line labels (lines through the origin keep label 0); every member must be strongly
    regular with the parameters of Theorem 3.3;
  * q = 3 with the fixed indexing of Example 3.7: N random choices of the 24 matchings are
    classified with bliss (python-igraph); the note reports that 2000 of them are pairwise
    non-isomorphic with trivial automorphism group.

Usage: python random_members.py [N]   (default N = 200)."""
import sys
import os
import random
import collections
import igraph as ig
sys.path.insert(0, os.path.dirname(__file__))
from construction import build, random_perms, srg_params
from rebuild import CONV

N = int(sys.argv[1]) if len(sys.argv) > 1 else 200
ok = True
for q, count, expect in ((3, 10, (153, 56, 19, 21)), (4, 3, (736, 195, 50, 52))):
    for seed in range(count):
        rng = random.Random(seed)
        A, _ = build(q, perms=random_perms(q, rng), rng=rng)
        p = srg_params(A)
        ok &= p == expect
    print(f'q={q}: {count} members with random bijections, labels and matchings: all {expect}: {ok}', flush=True)

c = CONV[3]
seen = set()
aut = collections.Counter()
for s in range(N):
    rng = random.Random(1000 + s)
    A, _ = build(3, perms=random_perms(3, rng), H=c['H'], delta=c['delta'])
    G = ig.Graph.Adjacency(A.tolist(), mode='undirected')
    seen.add(tuple(sorted(G.permute_vertices(G.canonical_permutation(sh='fl')).get_edgelist())))
    aut[G.count_automorphisms(sh='fl')] += 1
print(f'q=3 fixed indexing: {N} random members, {len(seen)} isomorphism classes, '
      f'automorphism group orders {dict(aut)}')
ok &= len(seen) == N
print('RANDOM PASS' if ok else 'RANDOM FAIL')
sys.exit(0 if ok else 1)
