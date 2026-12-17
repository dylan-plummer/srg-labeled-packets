"""Exact arithmetic for the counting statements of the note (Section 7).

  * parameters of Theorem 1.1 (d = 2) and their basic identities for every consecutive
    prime-power pair q, q-1 with q <= 257, and of the other members in Remark 8.1;
  * the exact count at order 153 (Theorem 7.3) and Corollary 7.4;
  * the lower bounds of Theorem 7.1 at q = 3, 4, 5, with the collineation factor
    |AGammaL(2,q)| in place of (q^2)!(q+1)!, and the earlier weaker forms for comparison.
"""
from fractions import Fraction as Fr
from math import factorial as fact, comb, isqrt, ceil


def prime_power(n):
    for p in range(2, n + 1):
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            return (p, e) if n == 1 else None


def params(q):
    t = q - 1
    n = q * q * (1 + (q + 1) * t * t)
    k = q * q - 1 + q * (q + 1) * t * t
    mu = q * q + q * t * t
    return n, k, mu - 2, mu


def check_params(q):
    n, k, lam, mu = params(q)
    t, m = q - 1, q * (q - 1)
    assert k * (k - lam - 1) == (n - k - 1) * mu                       # srg feasibility
    assert (k + 1) * k == mu * (n - 1)                                  # symmetric design
    assert k + 1 - mu == m * m                                          # M^2 = m^2 I + mu J
    r, s = m - 1, -m - 1                                                # eigenvalues
    f = Fr(-(k + (n - 1) * s), r - s)
    assert f.denominator == 1
    assert Fr(k, -s) == q * q - 1                                       # Delsarte clique size q^2
    assert n == q * q * (q ** 3 - q * q - q + 2) and k + 1 == q * (q ** 3 - q * q + 1) and mu == q * (q * q - q + 1)
    return n, k, lam, mu, r, s, int(f), n - 1 - int(f)


def collineations(q):
    """|AGammaL(2,q)| = q^2 |GL(2,q)| e for q = p^e."""
    p, e = prime_power(q)
    return q * q * (q * q - 1) * (q * q - q) * e


def bound_variable_rows(q, qfactor):
    """Theorem 7.1: ((m-1)!)^B (q!)^(E-B) / (qfactor (t!)^(4(q+1)))."""
    t, m = q - 1, q * (q - 1)
    B = (q + 1) * t
    E = B * m // 2
    return Fr(fact(m - 1) ** B * fact(q) ** (E - B), qfactor * fact(t) ** (4 * (q + 1)))


def bound_matchings_only(q, qfactor):
    """Matchings varied, row orders fixed: (q!)^E / (qfactor (t!)^(4(q+1)) (q!)^B)."""
    t, m = q - 1, q * (q - 1)
    B = (q + 1) * t
    E = B * m // 2
    return Fr(fact(q) ** E, qfactor * fact(t) ** (4 * (q + 1)) * fact(q) ** B)


def sci(x):
    x = Fr(x)
    s = str(int(x))
    return f'{s[0]}.{s[1:4]}e{len(s) - 1}' if len(s) > 4 else s


if __name__ == '__main__':
    print('Theorem 1.1 parameters (n, k, lambda, mu; r, s; f, g):')
    for q in range(3, 258):
        if prime_power(q) and prime_power(q - 1):
            print(f'  q={q:3d}:', check_params(q))
    print()
    c3 = 2 ** 7 * 3 ** 17
    c1 = (2 ** 24 - 2 ** 7) * 3 ** 16
    total = c3 + c1
    assert total * 3 ** 8 == 2 ** 7 * 3 ** 24 * 3 + (2 ** 24 - 2 ** 7) * 3 ** 24   # orbit counting
    print(f'Theorem 7.3: classes with group C3 {c3}, trivial group {c1}, total {total}')
    print()
    for q in (3, 4, 5):
        naive = fact(q * q) * fact(q + 1)
        col = collineations(q)
        print(f'q={q}: |AGammaL(2,{q})| = {col}')
        print(f'   matchings only,  (q^2)!(q+1)! : {sci(bound_matchings_only(q, naive))};'
              f'  |AGammaL| : {sci(bound_matchings_only(q, col))}')
        print(f'   variable rows,   (q^2)!(q+1)! : {sci(bound_variable_rows(q, naive))};'
              f'  |AGammaL| : {sci(bound_variable_rows(q, col))}')
    b153 = Fr(fact(6) ** 8 * 6 ** 24, 48 * 4 ** 4 * 3 ** 8)
    print(f'Corollary 7.4, q=3 with the rigidity of Section 7.2 (variable rows): {sci(b153)}  (ceil {ceil(b153)})')
    print('ceil of the q=4 variable-row bound with |AGammaL(2,4)|:', ceil(bound_variable_rows(4, collineations(4))))
    print('ceil of the q=5 variable-row bound with |AGammaL(2,5)|:', sci(ceil(bound_variable_rows(5, collineations(5)))))
    # consistency with the two source packages
    assert ceil(Fr(24 ** 90, fact(16) * fact(5) * 36 ** 10 * 24 ** 15)) == 3572870545621944620911495827383836793540102435974027565443540324567016392
    assert ceil(bound_matchings_only(4, fact(16) * fact(5))) == ceil(Fr(24 ** 90, fact(16) * fact(5) * 36 ** 10 * 24 ** 15))
    # Theorem 7.5 (order 351)
    b351 = Fr(fact(30) * (2 * fact(6) * 6 ** 5) ** 15 * 36 ** 30, 233280 * 360 * 2 ** 15 * 6 ** 90)
    assert b351 == Fr(fact(30) * 155520 ** 15, 233280 * 360)
    assert 233280 == 81 * 2 * 1440 and 1440 == 2 * 9 * (9 + 1) * (9 - 1)       # |GO^-(4,3)| = 2 q^2 (q^2+1)(q^2-1)
    assert 360 == 180 * 2                                                    # |Gamma L(2,4)|
    print(f'Theorem 7.5: {sci(b351)} (ceil {ceil(b351)})')
    assert b351 > Fr(237, 100) * 10 ** 102
    # Theorem 1.1 / Remark 8.1: general clique-core parameters
    def gen(q, tau):
        t = q - 1
        n = q * q * (1 + (q + 1) * t * tau)
        mu = q * (1 + q * tau)
        kappa = q * (t - tau)
        k = q * q - 1 + q * (q + 1) * t * tau
        lam = mu - 2 + kappa
        assert k * (k - lam - 1) == (n - k - 1) * mu
        return n, k, lam, mu
    for q, tau in ((3, 2), (4, 3), (5, 2), (5, 4), (9, 4), (17, 4), (3, 1), (4, 1)):
        print(f'  clique core q={q} tau={tau}: srg{gen(q, tau)}')
    assert gen(5, 2) == (1225, 264, 63, 55) and gen(9, 4) == (26001, 2960, 367, 333) and gen(17, 4)[0] == 333217
    print('BOUNDS PASS')
