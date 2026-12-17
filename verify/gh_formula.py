"""The field formula for GH(q, q-1) (note, Proposition 4.1), with an independent
implementation of finite fields GF(p^e).  Elements are integers whose base-p digits
are the coefficients of the polynomial basis 1, z, z^2, ...; for GF(4) this is the
encoding 0, 1, z, 1+z used throughout.

    H[(x,i),(y,j)] = y(1+f(i))                if x = 0
                   = x(1+f(j))                if y = 0
                   = x + y + f(i + u_x u_y) f(j)   otherwise,

with f: GF(t) -> GF(q)^*, f(i) = i+1 on the integer encoding, u_x = f^{-1}(x).
Rows and columns are indexed by (x,i) in GF(q) x GF(t), lexicographically.

Usage: python gh_formula.py [qmax]   (checks all consecutive prime-power pairs q, q-1
with q <= qmax, default 17; q = 32 takes about a minute)."""
import sys
import numpy as np

IRRED = {4: [1, 1, 1], 8: [1, 1, 0, 1], 9: [2, 2, 1], 16: [1, 1, 0, 0, 1],
         27: [1, 2, 0, 1], 32: [1, 0, 1, 0, 0, 1], 64: [1, 1, 0, 0, 0, 0, 1],
         128: [1, 1, 0, 0, 0, 0, 0, 1], 256: [1, 0, 1, 1, 1, 0, 0, 0, 1]}
# coefficient lists from the constant term up: z^2+z+1, z^3+z+1, z^2+2z+2, z^4+z+1,
# z^3+2z+1, z^5+z^2+1, z^6+z+1, z^7+z+1, z^8+z^4+z^3+z^2+1


def prime_power(n):
    for p in range(2, n + 1):
        if n % p == 0:
            e, m = 0, n
            while m % p == 0:
                m //= p
                e += 1
            return (p, e) if m == 1 else None
    return None


class GF:
    def __init__(self, q):
        self.q = q
        self.p, self.e = prime_power(q)
        p, e = self.p, self.e
        digits = [[(x // p ** k) % p for k in range(e)] for x in range(q)]
        enc = lambda d: sum(c * p ** k for k, c in enumerate(d))
        self.add = np.array([[enc([(a + b) % p for a, b in zip(digits[x], digits[y])])
                              for y in range(q)] for x in range(q)], dtype=np.int64)
        if e == 1:
            self.mul = np.array([[(x * y) % p for y in range(q)] for x in range(q)], dtype=np.int64)
        else:
            f = IRRED[q]
            assert len(f) == e + 1 and f[-1] == 1

            def pmul(a, b):
                r = [0] * (2 * e - 1)
                for i, x in enumerate(a):
                    for j, y in enumerate(b):
                        r[i + j] = (r[i + j] + x * y) % p
                for d in range(2 * e - 2, e - 1, -1):     # reduce by z^e = -f_0 - ... - f_{e-1} z^{e-1}
                    c = r[d]
                    if c:
                        r[d] = 0
                        for k in range(e):
                            r[d - e + k] = (r[d - e + k] - c * f[k]) % p
                return r[:e]
            self.mul = np.array([[enc(pmul(digits[x], digits[y])) for y in range(q)]
                                 for x in range(q)], dtype=np.int64)
            # irreducibility: no zero divisors
            assert all((self.mul[x, 1:] != 0).all() for x in range(1, q))
        self.neg = np.array([int(np.where(self.add[x] == 0)[0][0]) for x in range(q)])


def formula(q):
    t = q - 1
    Fq, Ft = GF(q), GF(t)
    f = lambda i: i + 1                     # GF(t) -> GF(q)^*
    u = lambda x: x - 1                     # inverse of f on nonzero x
    idx = [(x, i) for x in range(q) for i in range(t)]
    H = np.zeros((q * t, q * t), dtype=np.int64)
    for r, (x, i) in enumerate(idx):
        for c, (y, j) in enumerate(idx):
            if x == 0:
                H[r, c] = Fq.mul[y, Fq.add[1, f(i)]]
            elif y == 0:
                H[r, c] = Fq.mul[x, Fq.add[1, f(j)]]
            else:
                z = Ft.add[i, Ft.mul[u(x), u(y)]]
                H[r, c] = Fq.add[Fq.add[x, y], Fq.mul[f(int(z)), f(j)]]
    return H, Fq


def is_GH(H, F):
    """Every difference of two distinct rows (and columns) takes each value equally often."""
    n, q = H.shape[0], F.q
    for M in (H, H.T):
        for r in range(n - 1):
            D = F.add[M[r][None, :], F.neg[M[r + 1:]]]          # M[r] - M[s] for s > r
            cnt = np.zeros((D.shape[0], q), dtype=np.int64)
            for val in range(q):
                cnt[:, val] = (D == val).sum(1)
            if not (cnt == n // q).all():
                return False
    return True


if __name__ == '__main__':
    qmax = int(sys.argv[1]) if len(sys.argv) > 1 else 17
    for q in range(3, qmax + 1):
        if prime_power(q) and prime_power(q - 1) and (q in IRRED or prime_power(q)[1] == 1) \
                and (q - 1 in IRRED or prime_power(q - 1)[1] == 1):
            H, F = formula(q)
            print(f'q={q:3d} t={q-1:3d} order {q*(q-1):4d}: GH over (GF({q}),+)', is_GH(H, F), flush=True)
