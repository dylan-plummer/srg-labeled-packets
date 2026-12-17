"""Optional independent readback with NetworkX and a group check with Bliss."""
from pathlib import Path
import networkx as nx
import igraph as ig
import numpy as np
import build


def check(twist):
    suffix = '_twist' if twist else ''
    def read(stem):
        return nx.read_graph6(Path(__file__).with_name(stem+suffix+'.g6'))
    g, c = read('srg1225_264_63_55'), read('srg1225_960_750_760')
    a = build.graph(twist)
    assert np.array_equal(nx.to_numpy_array(g),a)
    assert np.array_equal(nx.to_numpy_array(c),1-np.eye(len(a))-a)
    print(('Twist' if twist else 'Base'), 'and complement agree with NetworkX.')
    G = ig.Graph(n=len(g), edges=list(g.edges()))
    order = G.count_automorphisms()
    print('  Bliss group order',order)
    assert order == (1 if twist else 5)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Please run with assertions enabled.')
    print('igraph',ig.__version__, 'NetworkX',nx.__version__)
    check(False)
    check(True)
