"""Optional automorphism checks using python-igraph and its Bliss backend."""
from itertools import combinations
import igraph as ig
from verify import N, ROOT, read6, check


for name, expected in (('srg736_195_50_52.g6', 4), ('twist_195.g6', 1)):
    rows = read6(ROOT/name)
    G = ig.Graph(N, [(i,j) for i,j in combinations(range(N),2) if rows[i]>>j & 1])
    order = G.count_automorphisms()
    print('Automorphism group order', order)
    check(order == expected, 'unexpected order')
    if order == 4:
        for t in [1,2,3]:
            p = [i ^ t if i < 720 else i for i in range(N)]
            check(all(((rows[i] >> j) & 1) == ((rows[p[i]] >> p[j]) & 1)
                      for i,j in combinations(range(N),2)), 'translation')
        print('All three nonidentity translations on the last coordinate verified')
