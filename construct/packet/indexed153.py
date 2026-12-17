"""One representative per isomorphism class for the fixed indexing on page 3."""
from itertools import combinations, product
from pathlib import Path

PACKETS = list(product(range(4), range(2)))
EDGES = [(p,r) for p,r in combinations(PACKETS,2) if p[0] != r[0]]
TREE = [(PACKETS[0],r) for r in PACKETS[2:]]+[(PACKETS[1],PACKETS[2])]
CHORDS = [e for e in EDGES if e not in TREE]
C3 = 2**7 * 3**17
TOTAL = C3 + 2**7 * (2**17-1) * 3**16


def matchings(index):
    """Return the 24 permutations in the format of build.graph."""
    if not 0 <= index < TOTAL:
        raise ValueError(f'index outside [0,{TOTAL})')
    if index < C3:
        tree, word = divmod(index, 3**17)
        defects = 0
    else:
        signs,word = divmod(index-C3, 3**16)
        dm,tree = divmod(signs, 2**7)
        defects = dm+1
    # Vertex signs are potentials for the tree signs, with root potential +1.
    pot = {p: (-1 if (tree<<1)>>i & 1 else 1) for i,p in enumerate(PACKETS)}
    first = (defects & -defects).bit_length()-1
    maps = {}
    for p,r in EDGES:
        s = pot[p]*pot[r]
        u = 0
        if (p,r) in CHORDS:
            h = CHORDS.index((p,r))
            if defects>>h & 1:
                s = -s
            if h != first:
                word,u = divmod(word,3)
        maps[p+r] = tuple((s*x+u)%3 for x in range(3))
    assert not word
    return maps


def index_of(maps):
    """Recover the index from arbitrary matching data in the same fixed indexing."""
    if set(maps)-{p+r for p,r in EDGES}:
        raise ValueError('unknown edge')
    signs, offsets = {}, {}
    for p,r in EDGES:
        a,b,c = maps.get(p+r,(0,1,2))
        if sorted((a,b,c)) != [0,1,2]:
            raise ValueError('invalid label permutation')
        signs[p,r] = 1 if (b-a)%3==1 else -1
        offsets[p,r] = a
    # Kill all tree offsets by solving z_r=s*z_p-u from root z=0.
    pot = {PACKETS[0]:1}
    z = {PACKETS[0]:0}
    for p,r in TREE:
        s,u = signs[p,r],offsets[p,r]
        if p in pot:
            pot[r],z[r] = s*pot[p], (s*z[p]-u)%3
        else:
            pot[p],z[p] = s*pot[r], (s*(z[r]+u))%3
    tree = sum(1<<i for i,p in enumerate(PACKETS[1:]) if pot[p]<0)
    word = defects = shift = 0
    power = 1
    for h,(p,r) in enumerate(CHORDS):
        s = signs[p,r]
        u = (offsets[p,r]+z[r]-s*z[p])%3
        delta = (pot[r]-s*pot[p])%3
        if delta:
            if not defects:
                shift = (-u*delta)%3
                defects = 1<<h
                continue
            defects |= 1<<h
        word += ((u+delta*shift)%3)*power
        power *= 3
    if not defects:
        return tree*3**17+word
    return C3+((defects-1)*128+tree)*3**16+word


def self_test():
    from random import Random
    rng = Random(153)
    for i in [0,1,C3-1,C3,C3+1,TOTAL-1]+[rng.randrange(TOTAL) for _ in range(1000)]:
        data = matchings(i)
        assert index_of(data)==i
        z = {p:rng.randrange(3) for p in PACKETS}
        changed = {p+r:tuple((data[p+r][(x-z[p])%3]+z[r])%3 for x in range(3))
                   for p,r in EDGES}
        assert index_of(changed)==i
    print('Round trips and translations passed for 1006 indices')
    print('Identity index',index_of({}))
    print('One-change example index',index_of({(0,0,1,0):(0,2,1)}))
    print('First asymmetric index',C3,'last index',TOTAL-1)


if __name__=='__main__':
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('index', type=int, nargs='?')
    p.add_argument('-o', '--output', type=Path)
    args = p.parse_args()
    if args.index is None:
        self_test()
    else:
        from build import graph, encode
        path = args.output or Path(f'graph153_{args.index}.g6')
        data = encode(graph(3,matchings(args.index)))
        path.write_bytes(data)
        print(path)
