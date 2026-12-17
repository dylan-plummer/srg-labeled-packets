"""Exact automorphism certificates, using only the Python standard library."""
from verify import read


def members(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def colors(keys):
    index = {}
    return [index.setdefault(key,len(index)) for key in keys]


def refine(N, col):
    while True:
        new = colors((col[i],tuple(sorted(col[j] for j in row))) for i,row in enumerate(N))
        if len(set(new)) == len(set(col)):
            return new
        col = new


def certificate(suffix):
    rows = read('srg351_110_37_33'+suffix+'.g6')
    n = len(rows)
    neighbors = [list(members(r)) for r in rows]
    # Every edge gets the sorted degrees of its common-neighbor subgraph.
    labels = [[] for _ in rows]
    index = {}
    for i, row in enumerate(neighbors):
        for j in row:
            if j >= i:
                break
            mask = rows[i] & rows[j]
            shape = tuple(sorted((rows[v] & mask).bit_count() for v in members(mask)))
            label = index.setdefault(shape, len(index))
            labels[i].append(label)
            labels[j].append(label)
    start = colors(tuple(sorted(v)) for v in labels)
    col = refine(neighbors,start)
    print('  Edge types',len(index),'initial vertex classes',len(set(start)),
          'stable classes',len(set(col)),flush=True)
    orbit = [i for i in range(n) if col[i] == col[81]]
    fixed = refine(neighbors,colors((c,i==81) for i,c in enumerate(col)))
    print('  Class of vertex 81',orbit,'classes after individualizing 81',len(set(fixed)))
    assert len(set(fixed)) == n
    # Thus the stabilizer is trivial. Match the upper bound by explicit permutations.
    shift = list(range(81)) + [81+(v-81)//3*3+(v+1)%3 for v in range(81,n)]
    assert sorted(shift) == list(range(n))
    preserves = all((rows[shift[i]] >> shift[j]) & 1 for i,row in enumerate(neighbors) for j in row)
    if preserves:
        assert len(orbit) == 3 and [shift[j] for j in range(81,84)] == [82,83,81]
        print('  Full group cyclic of order three.')
        return 3
    assert len(orbit) == 1
    print('  Full group trivial.')
    return 1


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Please run with assertions enabled.')
    assert certificate('') == 3
    assert certificate('_twist') == 1
    print('The graphs are nonisomorphic.')
