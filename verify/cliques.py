"""Theorem 6.2 on the graph files (coordinate model; also the 1225-vertex files, Section 7.4): the maximum cliques have size q^2, and an edge lies in
no q^2-clique exactly when it joins two different groups.  Groups are read off the
vertex numbering of the files (packet order: q^2 t^2 consecutive vertices per group,
Q last).  Also counts the q^2-cliques, the vertex multiplicities and, as an
isomorphism invariant, the number of edges in exactly a given number of 4-cliques.
Uses python-igraph.  Usage: python cliques.py [all]  ('all' adds the 2425-vertex file)."""
import sys
import os
import collections
import itertools
import numpy as np
import igraph as ig
sys.path.insert(0, os.path.dirname(__file__))
from construction import g6decode

G = os.path.join(os.path.dirname(__file__), '..', 'graphs')
FILES = [(3, 'srg153_56_19_21.g6', 63), (3, 'srg153_56_19_21_twist.g6', 63),
         (4, 'srg736_195_50_52.g6', 300), (4, 'srg736_195_50_52_twist.g6', 300),
         (5, 'srg1225_264_63_55.g6', None), (5, 'srg1225_264_63_55_twist.g6', None)]
if 'all' in sys.argv[1:]:
    FILES.append((5, 'srg2425_504_103_105.g6', None))

ok = True
for q, name, four in FILES:
    A = g6decode(open(os.path.join(G, name)).read())
    n = len(A)
    t = q - 1
    if n == 1225:      # order of construct/triples1225: Q first, then six groups of 200
        group = [-1 if i < 25 else (i - 25) // 200 for i in range(n)]
    else:              # coordinate model: groups of q^2 t^2 vertices, Q last
        group = [i // (q * q * t * t) if i < n - q * q else -1 for i in range(n)]
    Gr = ig.Graph.Adjacency(A.tolist(), mode='undirected')
    assert Gr.clique_number() == q * q
    C = Gr.maximal_cliques(min=q * q, max=q * q)
    cov = collections.Counter()
    vm = collections.Counter()
    for c in C:
        vm.update(c)
        cov.update((min(a, b), max(a, b)) for a, b in itertools.combinations(c, 2))
    edges = [tuple(sorted(e.tuple)) for e in Gr.es]
    unc = [e for e in edges if cov[e] == 0]
    cross = [e for e in edges if group[e[0]] != group[e[1]] and -1 not in (group[e[0]], group[e[1]])]
    exact = set(unc) == set(cross)
    line = (f'{name}: clique number {q*q}; {len(C)} cliques of size {q*q}; vertex multiplicities '
            f'{dict(collections.Counter(vm[v] for v in range(n)))}; uncovered edges {len(unc)} '
            f'= edges between groups: {exact}')
    if four is not None:
        nb = [set(Gr.neighbors(v)) for v in range(n)]
        hist = collections.Counter()
        for a, b in edges:
            com = nb[a] & nb[b]
            hist[sum(len(nb[x] & com) for x in com) // 2] += 1
        line += f'; edges in exactly {four} four-cliques: {hist[four]}'
    print(line, flush=True)
    ok &= exact
print('CLIQUES PASS' if ok else 'CLIQUES FAIL')
sys.exit(0 if ok else 1)
