"""Build two 736-vertex graphs and their complements. Requires NumPy and NetworkX."""
from pathlib import Path
import networkx as nx
import numpy as np

ROOT = Path(__file__).resolve().parent
H = np.loadtxt(ROOT / 'gh.txt', dtype=int)
V = np.arange(16)
a, b = V // 4, V % 4


def direction(g):
    # 0,1,2,3 represent 0,1,z,1+z, with z^2=z+1.
    if g == 4:
        return b
    zb = np.array([0, 2, 3, 1])[b]
    return a ^ ((g & 1) * b) ^ ((g >> 1) * zb)


def mul9(x, y):
    r, t = divmod(x, 3)
    v, w = divmod(y, 3)
    return 3*((r*w+t*v) % 3) + (t*w-r*v) % 3


def sub9(x, y):
    return 3*((x//3-y//3) % 3) + (x-y) % 3


def measurement(g, i, h, j):
    row = 3*((h-g) % 5-1) + j//3
    return b ^ H[row, (i % 3)*4+a]


def graph(twist=False, matchings=None):
    """Use one map per packet pair (g,t,h,u), g<h. Unspecified maps are identities."""
    maps = dict(matchings or {})
    if twist:
        maps[0,0,1,0] = (1,2,0,3)
    for (g,t,h,u), perm in maps.items():
        if not (0 <= g < h < 5 and t in range(3) and u in range(3)
                and sorted(perm) == list(range(4))):
            raise ValueError('invalid packet pair or matching')
    powers = [1]
    for _ in range(7):
        powers.append(mul9(powers[-1], 4))  # multiply by 1+i
    assert len(set(powers)) == 8 and powers[4] == 2
    sites = np.arange(736).reshape(46, 16)
    G = np.zeros((736, 736), dtype=int)

    def add(i, j, M):
        G[np.ix_(sites[i], sites[j])] = M
        G[np.ix_(sites[j], sites[i])] = M.T

    for u in range(46):
        add(u, u, 1-np.eye(16, dtype=int))
    for u in range(45):
        g, i = divmod(u, 9)
        add(u, 45, a[:, None] == direction(g)[None, :])
        for v in range(u):
            h, j = divmod(v, 9)
            if g == h:
                M = (a[:, None]+a[None, :]) % 4 == powers.index(sub9(i, j)) % 4
            else:
                p = measurement(g, i, h, j)
                q = measurement(h, j, g, i)
                key = (h, j//3, g, i//3)
                if key in maps:
                    q = np.array(maps[key])[q]
                M = p[:, None] == q[None, :]
            add(u, v, M)
    return G


def save(A, k, lam, mu, filename):
    I = np.eye(736, dtype=int)
    assert np.array_equal(A, A.T) and not A.diagonal().any()
    assert np.isin(A, [0, 1]).all() and (A.sum(1) == k).all()
    assert np.array_equal(A @ A, (k-mu)*I + (lam-mu)*A + mu)
    nx.write_graph6(nx.from_numpy_array(A), ROOT / filename, header=False)
    print('Wrote', filename)


if __name__ == '__main__':
    for twist in [False, True]:
        A = graph(twist)
        save(A, 195, 50, 52, 'twist_195.g6' if twist else 'srg736_195_50_52.g6')
        save(1-np.eye(736, dtype=int)-A, 540, 396, 396,
             'twist_540.g6' if twist else 'srg736_540_396_396.g6')
