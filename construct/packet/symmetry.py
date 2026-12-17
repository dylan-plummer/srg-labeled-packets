"""Optional checks with python-igraph, separate from the counting proof."""
import igraph as ig
from itertools import combinations
from verify import read, check

for suffix,expected in [('',3),('_twist',1)]:
    R = read('srg153_56_19_21'+suffix+'.g6',153)
    G = ig.Graph(153, [(i,j) for i,j in combinations(range(153),2) if R[i]>>j & 1])
    order = G.count_automorphisms()
    check(order==expected, 'automorphism group')
    print('Bliss automorphism group order', order)
    if order == 3:
        p = [(i//3)*3+(i+1)%3 if i < 144 else i for i in range(153)]
        check(all((R[p[i]]>>p[j]&1) == (R[i]>>j&1) for i,j in combinations(range(153),2)),
              'translation')
        print('Uniform translation on the final symbol generates this group')
