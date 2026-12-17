"""Lemma 7.2 at order 153, by exhaustion over all row and column permutations.

For the explicit H (Example 3.7) find all (r, c, eps), r, c in Sym(6), eps in {1, 2}, with
    H[r(i)][c(j)] = eps*H[i][j] + rho_i + gamma_j   (mod 3)  for some rho, gamma,
i.e. the second differences of H[r(i)][c(j)] - eps*H[i][j] vanish.  Checks:
  (a) the 21 sums of two columns (with repetition) are distinct, also for rows;
  (b) every r admits at most one (c, eps), and every c at most one (r, eps);
  (c) for c = identity the only solution is (identity, 1), and for c = interchange of the
      two triples of columns it is (r, eps) = ((1 5), 2), which does not preserve the row
      pairs {0,1}, {2,3}, {4,5}."""
import itertools
import sys
import os
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from construction import H3_PACKET

H = np.array(H3_PACKET)
cols = [tuple(H[:, j]) for j in range(6)]
sums = {tuple((np.array(cols[i]) + np.array(cols[j])) % 3) for i, j in itertools.combinations_with_replacement(range(6), 2)}
rsums = {tuple((H[i] + H[j]) % 3) for i, j in itertools.combinations_with_replacement(range(6), 2)}
print('(a) distinct column pair sums:', len(sums), '; row pair sums:', len(rsums))
P = [np.array(p) for p in itertools.permutations(range(6))]
sol = []
for ri, r in enumerate(P):
    Hr = H[r]
    for eps in (1, 2):
        K0 = (-eps * H) % 3
        for ci, c in enumerate(P):
            K = (Hr[:, c] + K0) % 3
            if not ((K - K[:, :1] - K[:1, :] + K[0, 0]) % 3).any():
                sol.append((ri, ci, eps))
from collections import Counter
byr = Counter(s[0] for s in sol)
byc = Counter(s[1] for s in sol)
print('(b) solutions', len(sol), '; max per r', max(byr.values()), '; max per c', max(byc.values()))
ident = tuple(range(6))
swap = (3, 4, 5, 0, 1, 2)
for name, c in (('identity', ident), ('interchange of triples', swap)):
    ci = [tuple(p) for p in P].index(c)
    found = [(tuple(int(x) for x in P[s[0]]), s[2]) for s in sol if s[1] == ci]
    print(f'(c) c = {name}: solutions (r as image list, eps) {found}')
ok = len(sums) == 21 and len(rsums) == 21 and max(byr.values()) == 1 and max(byc.values()) == 1
ci_id = [tuple(p) for p in P].index(ident)
ci_sw = [tuple(p) for p in P].index(swap)
ok &= [(tuple(int(x) for x in P[s[0]]), s[2]) for s in sol if s[1] == ci_id] == [(ident, 1)]
ok &= [(tuple(int(x) for x in P[s[0]]), s[2]) for s in sol if s[1] == ci_sw] == [((0, 5, 2, 3, 4, 1), 2)]
print('RIGIDITY153 PASS' if ok else 'RIGIDITY153 FAIL')
sys.exit(0 if ok else 1)
