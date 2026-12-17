"""Construction 3.2 and Theorem 3.3 of the note (clique cores: blown-up quadrangles), built
from the text; Proposition 6.4 for H(3,4) (no spread); random members of order 1225.

Data: q (prime power), lam >= 1, B >= 2 with t = q-1 = lam*(B-1);
  * Q = AG(2,q), groups g = 0..q (parallel classes, ell_g);
  * for each group a generalized quadrangle S of order (t, lam) with a line L whose q
    points are labeled by F_q (point labeled a <-> line ell_g = a of Q);
    each point off L becomes a cell of q vertices (b in F_q);
  * an arbitrary partition of the q*t*lam cells of a group into t packets of q*lam cells;
  * a B-GDD on the (q+1)*t packets with the groups as groups;
  * a generalized Hadamard matrix GH(q, lam) of order q*lam over (F_q,+);
  * at every packet a bijection rows <-> blocks through it, columns <-> its cells, and
    at every (packet, block) incidence a permutation of the labels.
Edges: Q clique; (c,d) ~ (g,x,b) iff x is collinear with the L-point ell_g(c,d);
same group: the blow-up of the collinearity graph (same cell or collinear points);
packets in a common block: equal labels.
Prediction: srg with n = q^2(1+(q+1)t lam), k+1 = q^2+q(q+1)t lam,
  common closed neighbours = mu + kappa*e,  mu = q(1+q lam), kappa = q(t - lam).
"""
import itertools
import random
import sys
import numpy as np
sys.path.insert(0, __import__('os').path.dirname(__file__))
from gh_formula import GF, formula


# ---------------------------------------------------------------- quadrangles
def proj_points(F, dim):
    pts = []
    for v in itertools.product(range(F.q), repeat=dim):
        if any(v):
            lead = next(x for x in v if x)
            inv = next(y for y in range(1, F.q) if F.mul[lead, y] == 1)
            w = tuple(int(F.mul[inv, x]) for x in v)
            if w not in pts:
                pts.append(w)
    return pts


def form_graph(F, pts, form):
    n = len(pts)
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        for j in range(i + 1, n):
            if form(pts[i], pts[j]) == 0:
                A[i, j] = A[j, i] = 1
    return A


def W(qq):
    """symplectic quadrangle W(qq), order (qq,qq)."""
    F = GF(qq)
    pts = proj_points(F, 4)
    def f(x, y):
        s = 0
        for a, b, sign in ((0, 1, 1), (1, 0, -1), (2, 3, 1), (3, 2, -1)):
            term = int(F.mul[x[a], y[b]])
            s = int(F.add[s, term]) if sign == 1 else int(F.add[s, F.neg[term]])
        return s
    return form_graph(F, [p for p in pts], f)


def H34():
    """Hermitian quadrangle H(3,4), order (4,2): h(x,y) = sum x_i y_i^2 over F_4."""
    F = GF(4)
    pts = [p for p in proj_points(F, 4)]
    sq = lambda z: int(F.mul[z, z])
    h = lambda x, y: int(np.bitwise_xor.reduce([int(F.mul[a, sq(b)]) for a, b in zip(x, y)]))
    pts = [p for p in pts if h(p, p) == 0]
    return form_graph(F, pts, h)


def Q43():
    """parabolic quadrangle Q(4,3), order (3,3): x0^2 + x1x2 + x3x4 = 0."""
    F = GF(3)
    pts = [p for p in proj_points(F, 5)
           if (p[0] * p[0] + p[1] * p[2] + p[3] * p[4]) % 3 == 0]
    Bf = lambda x, y: (2 * x[0] * y[0] + x[1] * y[2] + x[2] * y[1] + x[3] * y[4] + x[4] * y[3]) % 3
    return form_graph(F, pts, Bf)


def grid(s):
    """GQ(s,1): the (s+1) x (s+1) grid."""
    pts = [(i, j) for i in range(s + 1) for j in range(s + 1)]
    n = len(pts)
    A = np.zeros((n, n), dtype=np.int64)
    for a in range(n):
        for b in range(n):
            if a != b and (pts[a][0] == pts[b][0] or pts[a][1] == pts[b][1]):
                A[a, b] = 1
    return A


def check_gq(A, s, t):
    n = len(A)
    assert n == (s + 1) * (s * t + 1), (n, s, t)
    A2 = A @ A
    assert set(A.sum(1)) == {s * (t + 1)}
    assert set(A2[A == 1]) == {s - 1}
    off = (A == 0) & ~np.eye(n, dtype=bool)
    assert set(A2[off]) == {t + 1}


def a_line(A, s):
    """a line: a clique of size s+1 through vertex 0 (common neighbours of an edge)."""
    j = int(np.nonzero(A[0])[0][0])
    common = [x for x in np.nonzero(A[0] * A[j])[0]]
    L = [0, j] + [int(x) for x in common]
    assert len(L) == s + 1 and all(A[a, b] for a in L for b in L if a != b)
    return L


# ---------------------------------------------------------------- GDD by exact cover
def gdd(groups, B, rng):
    """blocks of size B, one point from each of B distinct groups, covering every
    cross pair exactly once (Algorithm X with random order)."""
    pts = [p for gp in groups for p in gp]
    gid = {p: i for i, gp in enumerate(groups) for p in gp}
    pairs = {frozenset((a, b)) for a in pts for b in pts if gid[a] < gid[b]}
    cands = [blk for blk in itertools.combinations(pts, B) if len({gid[p] for p in blk}) == B]
    cover = {}
    for blk in cands:
        cover[blk] = [frozenset(pr) for pr in itertools.combinations(blk, 2)]
    by_pair = {pr: [] for pr in pairs}
    for blk, prs in cover.items():
        for pr in prs:
            by_pair[pr].append(blk)
    sol, used = [], set()
    sys.setrecursionlimit(10000)

    def rec():
        if len(used) == len(pairs):
            return True
        best = None
        for pr in pairs:
            if pr in used:
                continue
            opts = [b for b in by_pair[pr] if not any(x in used for x in cover[b])]
            if best is None or len(opts) < len(best[1]):
                best = (pr, opts)
                if len(opts) <= 1:
                    break
        pr, opts = best
        rng.shuffle(opts)
        for b in opts:
            sol.append(b)
            used.update(cover[b])
            if rec():
                return True
            used.difference_update(cover[b])
            sol.pop()
        return False
    assert rec()
    return sol


# ---------------------------------------------------------------- GH(q, lam)
def gh(q, lam):
    F = GF(q)
    if lam == 1:
        H = np.array([[int(F.mul[i, j]) for j in range(q)] for i in range(q)])
    elif lam == q - 1:
        H, _ = formula(q)
    elif (q, lam) == (5, 2):
        inv = lambda z: next(y for y in range(1, 5) if (z * y) % 5 == 1)
        rows = []
        for x in range(5):
            rows.append([(x * y - x * x * inv(4 * a)) % 5 for a in (1, 2) for y in range(5)])
        for x in range(5):
            rows.append([(a * (y + x * inv(2)) ** 2) % 5 for a in (1, 2) for y in range(5)])
        H = np.array(rows)
    else:
        raise ValueError((q, lam))
    from gh_formula import is_GH
    assert is_GH(np.array(H), F), (q, lam)
    return np.array(H), F


# ---------------------------------------------------------------- the graph
def build(q, lam, B, S, seed=0):
    rng = random.Random(seed)
    t = q - 1
    assert t == lam * (B - 1)
    F = GF(q)
    H, _ = gh(q, lam)
    m = q * lam
    s_pts = len(S)
    L = a_line(S, t)
    offL = [x for x in range(s_pts) if x not in L]
    groups = list(range(q + 1))
    # Q labels
    Qpts = [(c, d) for c in range(q) for d in range(q)]
    def ell(g, c, d):
        return d if g == q else int(F.add[c, F.mul[g, d]])
    Lperm = {g: rng.sample(L, q) for g in groups}         # symbol a -> point of L
    # packets: random partition of off-L points into t packets of m cells
    packets = {}
    for g in groups:
        cells = offL[:]
        rng.shuffle(cells)
        for u in range(t):
            packets[g, u] = cells[u * m:(u + 1) * m]
    P_list = list(packets)
    blocks = gdd([[(g, u) for u in range(t)] for g in groups], B, rng)
    through = {P: [b for b in blocks if P in b] for P in P_list}
    assert all(len(v) == m for v in through.values())
    row = {P: dict(zip(through[P], rng.sample(range(m), m))) for P in P_list}
    col = {P: dict(zip(packets[P], rng.sample(range(m), m))) for P in P_list}
    perm = {(P, b): rng.sample(range(q), q) for P in P_list for b in through[P]}
    # vertices
    V = [('Q', c, d) for c, d in Qpts]
    for P in P_list:
        for x in packets[P]:
            for bb in range(q):
                V.append(('G', P, x, bb))
    idx = {v: i for i, v in enumerate(V)}
    n = len(V)
    A = np.zeros((n, n), dtype=np.int8)
    Qn = q * q
    A[:Qn, :Qn] = 1
    for v in V[Qn:]:
        _, (g, u), x, bb = v
        i = idx[v]
        for j, (_, c, d) in enumerate(V[:Qn]):
            if S[x, Lperm[g][ell(g, c, d)]]:
                A[i, j] = A[j, i] = 1
    ordinary = V[Qn:]
    for v, w in itertools.combinations(ordinary, 2):
        (_, P, x, b1), (_, R, y, b2) = v, w
        if P[0] == R[0]:
            e = x == y or S[x, y] == 1
        else:
            (blk,) = [b for b in through[P] if R in b]
            lv = perm[P, blk][int(F.add[b1, H[row[P][blk], col[P][x]]])]
            lw = perm[R, blk][int(F.add[b2, H[row[R][blk], col[R][y]]])]
            e = lv == lw
        if e:
            A[idx[v], idx[w]] = A[idx[w], idx[v]] = 1
    np.fill_diagonal(A, 0)
    return A.astype(np.int64)


def params(A):
    n = len(A)
    Af = A.astype(np.float64)
    A2 = np.rint(Af @ Af).astype(np.int64)
    k = set(A.sum(1).tolist())
    lam = set(A2[A == 1].tolist())
    mu = set(A2[(A == 0) & ~np.eye(n, dtype=bool)].tolist())
    return n, k, lam, mu


def predicted(q, lam):
    t = q - 1
    n = q * q * (1 + (q + 1) * t * lam)
    K = q * q + q * (q + 1) * t * lam
    mu = q * (1 + q * lam)
    kappa = q * (t - lam)
    return n, K - 1, mu + kappa - 2, mu


def spreads(S, q):
    """number of partitions of the points of S into cliques of size q (q-cliques of a GQ are lines)."""
    n = len(S)
    lines = set()
    for i in range(n):
        for j in np.nonzero(S[i])[0]:
            L = frozenset([i, int(j)] + [int(x) for x in np.nonzero(S[i] * S[j])[0]])
            if len(L) == q:
                lines.add(L)
    lines = list(lines)
    def rec(cov):
        if len(cov) == n:
            return 1
        p = min(set(range(n)) - cov)
        return sum(rec(cov | L) for L in lines if p in L and not (L & cov))
    return len(lines), rec(frozenset())


if __name__ == '__main__':
    import igraph as ig
    cases = [(3, 1, 3, 'grid(2)', lambda: grid(2), (2, 1)),
             (3, 2, 2, 'W(2)', lambda: W(2), (2, 2)),
             (4, 1, 4, 'grid(3)', lambda: grid(3), (3, 1)),
             (4, 3, 2, 'W(3)', lambda: W(3), (3, 3)),
             (4, 3, 2, 'Q(4,3)', Q43, (3, 3)),
             (5, 2, 3, 'H(3,4)', H34, (4, 2))]
    nrand = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    ok = True
    for q, lam, B, name, mk, order in cases:
        S = mk()
        check_gq(S, *order)
        for seed in range(2):
            A = build(q, lam, B, S, seed)
            n, k, l, mu = params(A)
            good = (n, k, l, mu) == (predicted(q, lam)[0], {predicted(q, lam)[1]}, {predicted(q, lam)[2]}, {predicted(q, lam)[3]})
            ok &= good
            print(f'q={q} tau={lam} B={B} S={name} seed {seed}: srg{predicted(q, lam)} {good}', flush=True)
    S = H34()
    nl, ns = spreads(S, 5)
    print(f'H(3,4): {nl} lines, {ns} spreads')
    ok &= ns == 0
    keys = set()
    for seed in range(nrand):
        A = build(5, 2, 3, S, seed=100 + seed)
        G = ig.Graph.Adjacency(A.tolist(), mode='undirected')
        keys.add(tuple(sorted(G.permute_vertices(G.canonical_permutation(sh='fl')).get_edgelist())))
    print(f'{nrand} random members of order 1225: {len(keys)} isomorphism classes')
    ok &= len(keys) == nrand
    print('GQ_FAMILY PASS' if ok else 'GQ_FAMILY FAIL')
    sys.exit(0 if ok else 1)
