"""Section 5 of the note (order 351), built from the text with randomized free choices
(direction pairing, packet identification, row orders, cell numberings, table signs,
label permutations).  Checks srg(351,110,37,33), the core facts of Lemma 5.1, the
marked triangles of Proposition 6.4, and non-isomorphism of random members."""
import itertools
import random
import sys
import numpy as np
import igraph as ig
sys.path.insert(0, __import__('os').path.dirname(__file__))
from construction import g6decode

H = [[0, 0, 0, 0, 0, 0], [0, 0, 1, 1, 2, 2], [0, 1, 0, 2, 1, 2],
     [0, 1, 2, 0, 2, 1], [0, 2, 1, 2, 0, 1], [0, 2, 2, 1, 1, 0]]
Qf = lambda x: (x[0] ** 2 + x[1] ** 2 + x[2] ** 2 - x[3] ** 2) % 3
X = list(itertools.product(range(3), repeat=4))


def build(seed):
    rng = random.Random(seed)
    dirs = []
    for a in X:
        if any(a) and next(c for c in a if c) == 1 and Qf(a) != 0:
            dirs.append(a)
    assert len(dirs) == 30
    rng.shuffle(dirs)
    pairs = [(dirs[2 * i], dirs[2 * i + 1]) for i in range(15)]
    # packets <-> nonzero vectors of F_2^4 (= F_4^2); groups = F_4-lines; triples = other binary lines
    F4mul = lambda a, b: 0 if 0 in (a, b) else [1, 2, 3][([1, 2, 3].index(a) + [1, 2, 3].index(b)) % 3]
    vecs = [(u, v) for u in range(4) for v in range(4) if (u, v) != (0, 0)]
    rng.shuffle(vecs)
    pk = {vec: i for i, vec in enumerate(vecs)}                 # packet index of an F_4^2 vector
    group = {}
    for vec in vecs:
        line = frozenset((F4mul(c, vec[0]), F4mul(c, vec[1])) for c in (1, 2, 3))
        group[pk[vec]] = line
    groups = set(group.values())
    assert len(groups) == 5
    xor = lambda p, r: (p[0] ^ r[0], p[1] ^ r[1])
    triples = set()
    for p, r in itertools.combinations(vecs, 2):
        tr = frozenset((p, r, xor(p, r)))
        if tr not in groups:
            triples.add(tr)
    triples = [tuple(pk[v] for v in tr) for tr in triples]
    assert len(triples) == 30
    # vertices
    V = [('X', x) for x in X]
    for P in range(15):
        for half in range(2):
            for s in range(3):
                for b in range(3):
                    V.append(('O', P, half, s, b))
    idx = {v: i for i, v in enumerate(V)}
    n = len(V)
    A = np.zeros((n, n), dtype=np.int64)
    for i, j in itertools.combinations(range(81), 2):
        d = tuple((X[i][k] - X[j][k]) % 3 for k in range(4))
        if Qf(d) == 0:
            A[i, j] = A[j, i] = 1
    dot = lambda a, x: (a[0] * x[0] + a[1] * x[1] + a[2] * x[2] - a[3] * x[3]) % 3   # B(a, x)
    for v in V[81:]:
        _, P, half, s, b = v
        a = pairs[P][half]
        for j, x in enumerate(X):
            if dot(a, x) == s:
                A[idx[v], j] = A[j, idx[v]] = 1
    # packet-local edges: cells are cliques; the two halves completely joined
    for P in range(15):
        for v, w in itertools.combinations([u for u in V[81:] if u[1] == P], 2):
            if v[2] != w[2] or v[3] == w[3]:
                A[idx[v], idx[w]] = A[idx[w], idx[v]] = 1
    # labels: per packet, 6 cells (half, s) -> columns, triples through P -> rows, sign, cell numbering
    through = {P: [tr for tr in triples if P in tr] for P in range(15)}
    assert all(len(v) == 6 for v in through.values())
    col = {P: dict(zip([(h, s) for h in range(2) for s in range(3)], rng.sample(range(6), 6))) for P in range(15)}
    row = {P: dict(zip(through[P], rng.sample(range(6), 6))) for P in range(15)}
    sign = {P: rng.choice((1, 2)) for P in range(15)}
    cellperm = {(P, h, s): rng.sample(range(3), 3) for P in range(15) for h in range(2) for s in range(3)}
    outperm = {(P, tr): rng.sample(range(3), 3) for P in range(15) for tr in through[P]}

    def label(v, tr):
        _, P, h, s, b = v
        val = (cellperm[P, h, s][b] + sign[P] * H[row[P][tr]][col[P][(h, s)]]) % 3
        return outperm[P, tr][val]
    for tr in triples:
        for P, R in itertools.combinations(tr, 2):
            for v in [u for u in V[81:] if u[1] == P]:
                for w in [u for u in V[81:] if u[1] == R]:
                    if label(v, tr) == label(w, tr):
                        A[idx[v], idx[w]] = A[idx[w], idx[v]] = 1
    return A


def params(A):
    n = len(A)
    A2 = np.rint(A.astype(np.float64) @ A.astype(np.float64)).astype(np.int64)
    return n, set(A.sum(1).tolist()), set(A2[A == 1].tolist()), set(A2[(A == 0) & ~np.eye(n, dtype=bool)].tolist())


def core_facts():
    """Lemma 5.1: (a) no totally isotropic 2-space, (b) |N[x] cap X(a,s)| = 9 or 6,
    (c) number of nonisotropic directions a with a.d = 0 is 12 or 9."""
    zeros = [x for x in X if Qf(x) == 0]
    dirs = [a for a in X if any(a) and next(c for c in a if c) == 1 and Qf(a) != 0]
    dot = lambda a, x: (a[0] * x[0] + a[1] * x[1] + a[2] * x[2] - a[3] * x[3]) % 3   # B(a, x)
    Bf = lambda x, y: (x[0]*y[0] + x[1]*y[1] + x[2]*y[2] - x[3]*y[3]) % 3
    ti = any(Bf(u, v) == 0 and Qf(u) == 0 and Qf(v) == 0 and any(u) and any(v)
             and len({tuple((c*u[i] + e*v[i]) % 3 for i in range(4)) for c in range(3) for e in range(3)}) == 9
             for u in zeros for v in zeros)
    sizes = set()
    for x in X:
        for a in dirs:
            for s_ in range(3):
                inter = sum(1 for z in zeros if dot(a, tuple((x[i] + z[i]) % 3 for i in range(4))) == s_)
                sizes.add((dot(a, x) == s_, inter))
    counts = set()
    for d in X:
        if any(d):
            counts.add((Qf(d) == 0, sum(1 for a in dirs if dot(a, d) == 0)))
    return len(zeros), len(dirs), ti, sorted(sizes), sorted(counts)


def marked(A):
    n = len(A)
    M = A + np.eye(n, dtype=np.int64)
    nb = [set(np.nonzero(A[i])[0]) for i in range(n)]
    cnt = [0] * n
    for i in range(n):
        for j in nb[i]:
            if j > i:
                for k in nb[i] & nb[j]:
                    if k > j and int((M[i] * M[j] * M[k]).sum()) == 39:
                        for x in (i, j, k):
                            cnt[x] += 1
    return sorted(set(cnt[:81])), sorted(set(cnt[81:]))


if __name__ == '__main__':
    ok = True
    nz, nd, ti, sizes, counts = core_facts()
    print('quadric: zeros', nz, 'nonisotropic directions', nd, 'totally isotropic plane', ti)
    print('  (x in X(a,s), |N[x] cap X(a,s)|):', sizes)
    print('  (Q(d)=0, #directions a with a.d=0):', counts)
    ok &= (nz, nd, ti) == (21, 30, False) and sizes == [(False, 6), (True, 9)] and counts == [(False, 9), (True, 12)]
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    keys = set()
    for seed in range(N):
        A = build(seed)
        p = params(A)
        ok &= p == (351, {110}, {37}, {33})
        G = ig.Graph.Adjacency(A.tolist(), mode='undirected')
        keys.add(tuple(sorted(G.permute_vertices(G.canonical_permutation(sh='fl')).get_edgelist())))
        if seed == 0:
            core = params(A[:81, :81])
            mk = marked(A)
            print('core parameters', core, '; marked triangles per core vertex', mk[0], 'per outer vertex', mk[1])
            ok &= core == (81, {20}, {1}, {6}) and mk == ([10], [1])
    print(f'{N} random members: all srg(351,110,37,33): {ok}; isomorphism classes {len(keys)}')
    ok &= len(keys) == N
    print('QUADRIC351 PASS' if ok else 'QUADRIC351 FAIL')
    sys.exit(0 if ok else 1)
