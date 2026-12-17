"""Find GH(4,3) over the Klein four-group. Requires Python 3.10+."""
from itertools import combinations
from pathlib import Path

# Bit masks of the minus signs of a normalized Paley matrix of order 12.
residues = {i*i % 11 for i in range(11)}
low = [0] + [sum(2 << j for j in range(11) if (i-j) % 11 in residues)
             for i in range(11)]
assert all((v ^ w).bit_count() == 6 for v, w in combinations(low, 2))

# The high bit and the XOR of the two bits must also encode Hadamard matrices.
half = [sum(1 << i for i in subset) for subset in combinations(range(1,12),6)]
choices = [[v for v in half if (v ^ row).bit_count() == 6] for row in low]


def solve(prefix, domains):
    i = len(prefix)
    if i == 12:
        return prefix
    for x in domains[i]:
        reduced = domains[:i+1]
        for j in range(i+1,12):
            other = x ^ low[i] ^ low[j]
            legal = [y for y in domains[j]
                     if (x ^ y).bit_count() == (other ^ y).bit_count() == 6]
            if not legal:
                break
            reduced.append(legal)
        else:
            answer = solve(prefix+[x], reduced)
            if answer:
                return answer


if __name__ == '__main__':
    high = solve([0], choices)
    assert high
    rows = [[((a >> j) & 1) + 2*((b >> j) & 1) for j in range(12)]
            for a,b in zip(low, high)]
    for arr in (rows, list(zip(*rows))):
        for u,v in combinations(arr,2):
            assert sorted(x ^ y for x,y in zip(u,v)) == sorted(list(range(4))*3)
    data = ''.join(' '.join(map(str, row))+'\n' for row in rows)
    Path(__file__).with_name('gh.txt').write_text(data)
    print(data, end='')
