"""Standalone graph6 verifier using only Python's standard library."""
from collections import Counter
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(name):
    raw = (HERE/name).read_bytes()
    print(name, sha256(raw).hexdigest())
    assert raw.endswith(b'\n')
    data = [v-63 for v in raw[:-1]]
    assert all(0 <= v <= 63 for v in data) and data[0] == 63
    n = (data[1]<<12) + (data[2]<<6) + data[3]
    assert n == 351 and len(data) == 4+(n*(n-1)//2+5)//6
    bits = ((v>>k)&1 for v in data[4:] for k in reversed(range(6)))
    rows = [0]*n
    for j in range(n):
        for i in range(j):
            if next(bits):
                rows[i] |= 1<<j
                rows[j] |= 1<<i
    assert not any(bits)
    return rows


def check(name, k, lam, mu):
    G = read(name)
    n = len(G)
    assert all(v.bit_count() == k and not (v>>i)&1 for i,v in enumerate(G))
    counts = Counter()
    for i, row in enumerate(G):
        for j in range(i):
            edge = (row>>j)&1
            common = (row&G[j]).bit_count()
            assert common == (lam if edge else mu), (i,j,edge,common)
            counts[edge,common] += 1
    print(f'  {n} vertices of degree {k}. {counts[1,lam]} edges with {lam} common neighbors each.')
    print(f'  {counts[0,mu]} nonedges with {mu} common neighbors each. {sum(counts.values())} pairs checked.')
    return G


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Please run with assertions enabled.')
    for suffix in ('', '_twist'):
        G = check('srg351_110_37_33'+suffix+'.g6',110,37,33)
        C = check('srg351_240_162_168'+suffix+'.g6',240,162,168)
        assert all((x^y) == (1<<351)-1-(1<<i) for i,(x,y) in enumerate(zip(G,C)))
        print('Exact complement check passed.')
