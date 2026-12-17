"""Independent implementation of the coordinate model in note/packets.tex (Section 3.2),
written from the text, for q = 3 and q = 4 (and the degenerate q = 2).

Ingredients (Section 3.2 of the note):
  * Q: the affine plane AG(2,q) over F_q; its q+1 parallel classes are the groups.
    The line of class g through p has a symbol ell_g(p); lines through the origin get 0.
  * Sigma: the affine plane AG(2,m), m = q-1, whose points are the sites of a group.
  * an oval O = {w_a} of q = m+1 points of Sigma, no three collinear; delta(a,e) is the
    direction of w_e - w_a (a != e), delta(a,a) the remaining direction at w_a.
  * packets: the lines of Sigma of direction delta(0,0);
  * a generalized Hadamard matrix H of order q*m over S = (F_q,+);
  * bijections rho_P (external packets -> rows) and kappa_P (cells -> columns);
  * permutations pi_{P,R} of S with pi_{R,P} = pi_{P,R}^{-1}.
Only the standard library and numpy are used.
"""
import itertools
import random
import numpy as np


# ---------------------------------------------------------------- finite fields
class Field:
    """F_p (p prime) or F_4 = {0,1,z,1+z} encoded 0,1,2,3 with z^2 = z+1."""
    def __init__(self, q):
        self.q = q
        if q == 4:
            exp = [1, 2, 3]
            log = {1: 0, 2: 1, 3: 2}
            self.add = [[a ^ b for b in range(4)] for a in range(4)]
            self.mul = [[0 if 0 in (a, b) else exp[(log[a] + log[b]) % 3]
                         for b in range(4)] for a in range(4)]
        else:
            assert q in (2, 3, 5, 7, 11, 13, 17)
            self.add = [[(a + b) % q for b in range(q)] for a in range(q)]
            self.mul = [[(a * b) % q for b in range(q)] for a in range(q)]
        self.neg = [next(y for y in range(q) if self.add[x][y] == 0) for x in range(q)]

    def sub(self, a, b):
        return self.add[a][self.neg[b]]


# ---------------------------------------------------------------- affine planes
def directions(F):
    """The q+1 directions of AG(2,F) as normalized vectors."""
    q = F.q
    return [(1, s) for s in range(q)] + [(0, 1)]


def direction_of(F, u):
    """Normalized direction of a nonzero vector u of F^2."""
    x, y = u
    if x == 0:
        return (0, 1)
    inv = next(t for t in range(1, F.q) if F.mul[x][t] == 1)
    return (1, F.mul[y][inv])


def ell_labels(F):
    """ell[g][p] for the q+1 parallel classes of AG(2,q); the line through the
    origin of every class gets label 0.  Class g < q: lines c + g*d = const;
    class q: lines d = const (as in the note's example)."""
    q = F.q
    pts = [(c, d) for c in range(q) for d in range(q)]
    ell = []
    for g in range(q + 1):
        if g < q:
            ell.append({(c, d): F.add[c][F.mul[g][d]] for (c, d) in pts})
        else:
            ell.append({(c, d): d for (c, d) in pts})
    return pts, ell


def oval_labels(Fm, W):
    """delta[a][e] (index into directions(Fm)) from the oval W = [w_0,...,w_{q-1}]."""
    D = directions(Fm)
    q = len(W)
    assert q == Fm.q + 1
    delta = [[None] * q for _ in range(q)]
    for a in range(q):
        seen = set()
        for e in range(q):
            if e != a:
                u = (Fm.sub(W[e][0], W[a][0]), Fm.sub(W[e][1], W[a][1]))
                assert u != (0, 0)
                delta[a][e] = D.index(direction_of(Fm, u))
                seen.add(delta[a][e])
        assert len(seen) == q - 1, 'three oval points collinear'
        (rest,) = set(range(len(D))) - seen
        delta[a][a] = rest
    for a in range(q):
        assert sorted(delta[a]) == list(range(q))
        for e in range(q):
            assert delta[a][e] == delta[e][a]
    return delta


# ---------------------------------------------------------------- GH matrices
H4 = [list(map(int, r.split())) for r in """
0 0 0 0 0 0 0 0 0 0 0 0
0 3 2 3 2 2 0 3 1 1 0 1
0 3 3 2 1 0 2 0 1 3 1 2
0 0 3 1 2 1 2 2 0 1 3 3
0 1 0 3 1 2 3 2 2 0 1 3
0 1 3 0 3 3 2 1 2 2 0 1
0 3 1 1 0 3 3 2 1 2 2 0
0 0 1 3 3 2 1 1 0 3 2 2
0 2 2 1 1 3 0 1 3 0 3 2
0 2 0 2 3 1 3 0 3 1 2 1
0 1 2 2 0 1 1 3 2 3 3 0
0 2 1 0 2 0 1 3 3 2 1 3""".strip().splitlines()]

H3 = [[0, 0, 0, 0, 0, 0],
      [0, 0, 2, 1, 1, 2],
      [0, 1, 1, 0, 2, 2],
      [0, 1, 2, 2, 0, 1],
      [0, 2, 0, 1, 2, 1],
      [0, 2, 1, 2, 1, 0]]

H2 = [[0, 0], [0, 1]]

GH = {2: H2, 3: H3, 4: H4}

# default ovals (the note's choice; for q = 4 these are w_0..w_3 of the original proof)
OVAL = {3: [(0, 0), (1, 1), (0, 1)], 4: [(0, 0), (1, 1), (0, 2), (2, 1)]}


def is_GH(H, F):
    """rows and columns: every difference of two distinct lines takes each value n/q times."""
    n, q = len(H), F.q
    for M in (H, [list(c) for c in zip(*H)]):
        for r1, r2 in itertools.combinations(range(n), 2):
            cnt = [0] * q
            for c in range(n):
                cnt[F.sub(M[r1][c], M[r2][c])] += 1
            if cnt != [n // q] * q:
                return False
    return True


# ---------------------------------------------------------------- the graph
def build(q, perms=None, H=None, oval=None, rng=None, delta=None):
    """Adjacency matrix and vertex list.

    perms: dict {(P, R): tuple} for packets P < R in different groups (P=(g,t)),
           missing pairs use the identity.
    rng:   if given, rho_P, kappa_P and the line labels away from the origin are
           randomized (the proof allows arbitrary choices).
    delta: optional q x q table of direction indices (into directions(F_m)),
           symmetric with every row a permutation; default: from the oval."""
    F = Field(q)
    m = q - 1
    H = H or GH[q]
    assert len(H) == q * m and is_GH(H, F)
    pts, ell = ell_labels(F)
    if rng is not None:                       # relabel lines not through the origin
        for g in range(q + 1):
            lines = {}
            for p in pts:
                lines.setdefault(ell[g][p], []).append(p)
            others = [lab for lab, L in lines.items() if (0, 0) not in L]
            newlab = others[:]
            rng.shuffle(newlab)
            mp = dict(zip(others, newlab))
            assert ell[g][(0, 0)] == 0
            mp[0] = 0
            ell[g] = {p: mp[ell[g][p]] for p in pts}
    if m == 1:                                # q = 2: Sigma is a single point
        sites = [(0, 0)]
        delta = None
        packets_of = {(0, 0): 0}
        sites_in_packet = {0: [(0, 0)]}
    else:
        Fm = Field(m)
        D = directions(Fm)
        if delta is None:
            delta = oval_labels(Fm, oval or OVAL[q])
        for a in range(q):
            assert sorted(delta[a]) == list(range(q))
            assert all(delta[a][e] == delta[e][a] for e in range(q))
        sites = [(x, y) for x in range(m) for y in range(m)]
        pdir = D[delta[0][0]]
        # packets: lines of direction pdir; index them 0..m-1
        packets_of, sites_in_packet = {}, {}
        for s in sites:
            line = frozenset((Fm.add[s[0]][Fm.mul[r][pdir[0]]], Fm.add[s[1]][Fm.mul[r][pdir[1]]])
                             for r in range(m))
            key = min(line)
            packets_of[s] = key
        keys = sorted(set(packets_of.values()))
        packets_of = {s: keys.index(k) for s, k in packets_of.items()}
        for s in sites:
            sites_in_packet.setdefault(packets_of[s], []).append(s)
    groups = range(q + 1)
    packets = [(g, t) for g in groups for t in range(m)]
    # row and column bijections
    rho, kappa = {}, {}
    for P in packets:
        g, t = P
        ext = [(h, u) for h in groups if h != g for u in range(m)]
        if rng is None:
            rho[P] = {(h, u): m * (((h - g) % (q + 1)) - 1) + u for (h, u) in ext}
        else:
            rows = list(range(q * m))
            rng.shuffle(rows)
            rho[P] = dict(zip(ext, rows))
        cells = [(s, a) for s in sites_in_packet[t] for a in range(q)]
        if rng is None:
            kappa[P] = {(s, a): q * j + a for j, s in enumerate(sites_in_packet[t]) for a in range(q)}
        else:
            cols = list(range(q * m))
            rng.shuffle(cols)
            kappa[P] = dict(zip(cells, cols))
    V = [('Q', p) for p in pts]
    for g in groups:
        for s in sites:
            for a in range(q):
                for b in range(q):
                    V.append(('G', g, s, a, b))
    n = len(V)
    A = np.zeros((n, n), dtype=np.int64)
    perms = perms or {}

    def label(P, R, v):
        _, g, s, a, b = v
        return F.add[b][H[rho[P][R]][kappa[P][(s, a)]]]

    dirtab = {}
    if delta is not None:
        Fm = Field(m)
        Dm = directions(Fm)
        for s in sites:
            for t2 in sites:
                if s != t2:
                    u = (Fm.sub(t2[0], s[0]), Fm.sub(t2[1], s[1]))
                    dirtab[s, t2] = Dm.index(direction_of(Fm, u))

    def same_line(s, t, d):
        return delta is not None and dirtab[s, t] == d

    for i in range(n):
        v = V[i]
        for k in range(i + 1, n):
            w = V[k]
            if v[0] == 'Q' and w[0] == 'Q':
                e = True
            elif v[0] == 'Q' or w[0] == 'Q':
                p, x = (v[1], w) if v[0] == 'Q' else (w[1], v)
                e = x[3] == ell[x[1]][p]
            else:
                _, g, s, a, b = v
                _, h, s2, a2, b2 = w
                if g == h:
                    e = s == s2 or same_line(s, s2, delta[a][a2])
                else:
                    P, R = (g, packets_of[s]), (h, packets_of[s2])
                    lv, lw = label(P, R, v), label(R, P, w)
                    if P < R:
                        pi = perms.get((P, R), tuple(range(q)))
                        e = pi[lv] == lw
                    else:
                        pi = perms.get((R, P), tuple(range(q)))
                        e = pi[lw] == lv
            if e:
                A[i, k] = A[k, i] = 1
    return A, V


def random_perms(q, rng):
    m = q - 1
    pr = {}
    for g in range(q + 1):
        for h in range(g + 1, q + 1):
            for t in range(m):
                for u in range(m):
                    p = list(range(q))
                    rng.shuffle(p)
                    pr[((g, t), (h, u))] = tuple(p)
    return pr


def packet_order(V, q):
    """Permutation to the vertex numbering of the packet construction files:
    ordinary vertices lexicographic in (g, y, j, a, b) for the site (j, y),
    then the vertices (c, d) of Q in lexicographic order."""
    t = q - 1
    out = []
    for v in V:
        if v[0] == 'Q':
            c, d = v[1]
            out.append((q + 1) * t * t * q * q + q * c + d)
        else:
            _, g, (j, y), a, b = v
            out.append(((g * t + y) * t + j) * q * q + q * a + b)
    return np.array(out)


def reorder(A, order):
    B = np.zeros_like(A)
    B[np.ix_(order, order)] = A
    return B


def bundle_order(V, q):
    """Permutation to the vertex numbering of construct/graph.py (q = 4):
    ordinary vertex 16*(9g+3t+j)+4a+b with site (j,t), Q vertex 720+4c+d."""
    out = []
    for v in V:
        if v[0] == 'Q':
            c, d = v[1]
            out.append(720 + 4 * c + d)
        else:
            _, g, (j, t), a, b = v
            out.append(16 * (9 * g + 3 * t + j) + 4 * a + b)
    return np.array(out)


# ---------------------------------------------------------------- utilities
def srg_params(A):
    n = len(A)
    deg = set(A.sum(1).tolist())
    if len(deg) != 1:
        return None
    Af = A.astype(np.float64)
    A2 = np.rint(Af @ Af).astype(np.int64)       # exact: entries < 2^53
    off = ~np.eye(n, dtype=bool)
    lam = set(A2[(A == 1)].tolist())
    mu = set(A2[(A == 0) & off].tolist())
    if len(lam) == 1 and len(mu) == 1:
        return (n, deg.pop(), lam.pop(), mu.pop())
    return None


def g6decode(s):
    s = s.strip()
    d = [ord(c) - 63 for c in s]
    if d[0] == 63:
        n = (d[1] << 12) | (d[2] << 6) | d[3]
        d = d[4:]
    else:
        n = d[0]
        d = d[1:]
    bits = [(x >> (5 - i)) & 1 for x in d for i in range(6)]
    A = np.zeros((n, n), dtype=np.int64)
    p = 0
    for j in range(1, n):
        for i in range(j):
            if bits[p]:
                A[i, j] = A[j, i] = 1
            p += 1
    return A


def g6encode(A):
    n = len(A)
    head = [chr(126), chr(63 + (n >> 12 & 63)), chr(63 + (n >> 6 & 63)), chr(63 + (n & 63))] if n > 62 else [chr(63 + n)]
    bits = [int(A[i, j]) for j in range(1, n) for i in range(j)]
    bits += [0] * (-len(bits) % 6)
    body = [chr(63 + int(''.join(map(str, bits[p:p + 6])), 2)) for p in range(0, len(bits), 6)]
    return ''.join(head + body)

# the explicit GH(6) over F_3 of Example 3.7
H3_PACKET = [[0, 0, 0, 0, 0, 0],
             [0, 0, 1, 1, 2, 2],
             [0, 1, 0, 2, 1, 2],
             [0, 1, 2, 0, 2, 1],
             [0, 2, 1, 2, 0, 1],
             [0, 2, 2, 1, 1, 0]]
