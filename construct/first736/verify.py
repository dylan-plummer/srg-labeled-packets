"""Independent standard-library verification of all four files and the construction."""
from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import factorial
from pathlib import Path

ROOT = Path(__file__).resolve().parent
N = 736
MASK = (1 << N) - 1


def check(ok, message):
    if not ok:
        raise ValueError(message)


def read6(path):
    data = path.read_bytes()
    print(path.name, 'SHA256', sha256(data).hexdigest())
    line = data.rstrip(b'\r\n')
    check(all(63 <= b <= 126 for b in line), 'non-graph6 character')
    q = [b - 63 for b in line]
    check(q[0] == 63 and q[1] < 63, 'expected medium order')
    n = q[1] * 4096 + q[2] * 64 + q[3]
    check(n == N and len(q) == 4 + (n*(n-1)//2 + 5)//6, 'length')
    bits = ((v >> k) & 1 for v in q[4:] for k in reversed(range(6)))
    rows = [0] * n
    for j in range(n):
        for i in range(j):
            if next(bits):
                rows[i] |= 1 << j
                rows[j] |= 1 << i
    check(not any(bits), 'padding')
    return rows


def verify_srg(rows, target):
    k, lam, mu = target
    check(all(v.bit_count() == k and not (v >> i & 1)
              for i, v in enumerate(rows)), 'valencies or loops')
    counts = Counter()
    for i, j in combinations(range(N), 2):
        e = rows[i] >> j & 1
        check(e == (rows[j] >> i & 1), 'asymmetry')
        t = (rows[i] & rows[j]).bit_count()
        check(t == (lam if e else mu), (i, j, t))
        counts[e, t] += 1
    print('SRG', (N, k, lam, mu), 'pair counts', dict(counts))


def check_ingredients_and_labels(G, twist):
    h = [list(map(int, r.split())) for r in (ROOT/'gh.txt').read_text().splitlines()]
    check(len(h) == 12 and all(len(row) == 12 and set(row) <= set(range(4))
                               for row in h), 'GH dimensions')
    for arr in (h, list(zip(*h))):
        for r, s in combinations(arr, 2):
            check(Counter(x ^ y for x, y in zip(r, s)) == dict.fromkeys(range(4), 3),
                  'unbalanced GH pair')
    # In F_9, the nonzero elements modulo +/-1 are four directions.
    # The representatives 1, 1+i, -i, 1-i have logarithms 0,1,2,3 modulo 4.
    dirs = [(0, 1), (1, 1), (2, 0), (2, 1)]
    slopes = [[0, 0, 0, 0], [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2]]
    def point(z):
        v, b = divmod(z, 4)
        u, a = divmod(v, 4)
        g, i = divmod(u, 9)
        return g, i//3, i%3, a, b
    for v, w in combinations(range(N), 2):
        g, i, j, a, b = point(v)
        k, r, s, c, d = point(w)
        if (g,i,j) == (k,r,s):
            ok = True
        elif k == 5:
            ok = (d if g == 4 else c ^ slopes[g][d]) == a
        elif k == g:
            x, y = dirs[(a+c)%4]
            ok = ((r-i)*y - (s-j)*x) % 3 == 0
        else:
            p = b ^ h[3*((k-g)%5-1)+r][4*j+a]
            q = d ^ h[3*((g-k)%5-1)+i][4*s+c]
            if twist and (g,i,k,r) == (0,0,1,0):
                p = (1,2,0,3)[p]
            ok = p == q
        check(ok == bool(G[v] >> w & 1), ('construction mismatch', v, w))
    print('GH differences and all labelled adjacencies verified')


def cliques(rows, pool, need, path=()):
    if not need:
        yield path
        return
    while pool.bit_count() >= need:
        lo = pool & -pool
        pool ^= lo
        i = lo.bit_length()-1
        yield from cliques(rows, pool & rows[i], need-1, path+(i,))


def clique_census(G):
    vertex, edge = Counter(), Counter()
    for c in cliques(G, MASK, 16):
        vertex.update(c)
        edge.update(combinations(c, 2))
    e = Counter(edge.values())
    e[0] = N*195//2 - len(edge)
    print('16-cliques', sum(vertex.values())//16, 'vertex multiplicities',
          dict(Counter(vertex.values())), 'edge multiplicities', dict(e))
    check(Counter(vertex.values()) == {4:720,16:16}, 'vertex census')
    check(e == {0:51840,1:18720,4:1200}, 'edge census')
    check(all((edge[i,j] == 0) == (j < 720 and i//144 != j//144)
              for i,j in combinations(range(N),2) if G[i]>>j & 1), 'cross edges')
    j = next(j for j in range(144, 160) if G[0] >> j & 1)
    check(not edge[0, j], 'uncovered edge')
    print('Uncovered edge', (0,j))


def edge_statistic(G):
    # Each edge of the common-neighbor graph extends {i,j} to a K4.
    answer = 0
    for i,j in combinations(range(N),2):
        if not (G[i] >> j & 1):
            continue
        remaining = G[i] & G[j]
        count = 0
        while remaining:
            bit = remaining & -remaining
            remaining ^= bit
            count += (G[bit.bit_length()-1] & remaining).bit_count()
        answer += count == 300
    print('Edges in exactly 300 four-cliques', answer)
    return answer


def audit(filename, complement, twist):
    G = read6(ROOT / filename)
    D = read6(ROOT / complement)
    check(D == [MASK ^ (1 << i) ^ r for i, r in enumerate(G)], 'complement')
    verify_srg(G, (195, 50, 52))
    verify_srg(D, (540, 396, 396))
    check_ingredients_and_labels(G, twist)
    clique_census(G)
    result = edge_statistic(G)
    check(result == (2363 if twist else 2428), 'incorrect four-clique statistic')
    return result


if __name__ == '__main__':
    stat1 = audit('srg736_195_50_52.g6', 'srg736_540_396_396.g6', False)
    stat2 = audit('twist_195.g6', 'twist_540.g6', True)
    check(stat1 != stat2, 'inconclusive invariant')
    denom = factorial(16)*factorial(5)*36**10
    lower = (24**75 + denom - 1)//denom
    check(lower > 10**72, 'arithmetic of family bound')
    print('Ceiling of the lower bound in the proof', lower)
