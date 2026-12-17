"""Check the ingredients of the counting proof and recover the inputs on examples."""
from itertools import combinations, product, permutations
from math import factorial
from collections import Counter
import numpy as np
from build import H, graph, parameters, quadric, schedule
from verify import read


def arithmetic():
    Hset = set(map(tuple,H))
    for x in H:
        assert (set(map(tuple,(H+x)%3)) == Hset) == (not x.any())
        assert set(map(tuple,(x-H)%3)) != Hset
    for i,j in combinations(range(1,6),2):
        assert np.count_nonzero((H[i]+H[j])%3) == 3
    # Count frames for the two possible multipliers over F3.
    V = np.array(list(product(range(3),repeat=4)))
    polar = (V * [1,1,1,-1]) @ V.T % 3
    def frames(part, multiplier):
        if len(part) == 4:
            return 1
        value = multiplier if len(part) < 3 else -multiplier
        return sum(frames(part+[i],multiplier) for i in np.flatnonzero(quadric(V)==value%3)
                   if not polar[i,part].any())
    core = 81*sum(frames([],m) for m in (1,2))
    assert core == 233280
    # Permutations of the binary vector space preserving all lines are linear.
    # Check the spread stabilizer by enumerating images of the four basis vectors.
    def rot(v):
        w = [0,2,3,1]
        return 4*w[v//4]+w[v%4]
    def spread(v):
        return min(v,rot(v),rot(rot(v)))
    sch = 0
    for i,j,k,l in permutations(range(1,16),4):
        if spread(i)!=spread(j) or spread(k)!=spread(l) or spread(i)==spread(k):
            continue
        f = [u^v for u in (0,k,l,k^l) for v in (0,i,j,i^j)]
        if all(spread(f[x])==spread(f[rot(x)]) for x in range(1,16)):
            sch += 1
    assert sch == 360
    labeled = factorial(30)*(2*6**5*factorial(6))**15 * 36**30
    upper = core * sch * 2**15 * 6**90
    bound,rem = divmod(labeled,upper)
    assert not rem and bound==factorial(30)*155520**15//(core*sch) and bound>10**102
    print('Core action bound',core,'schedule action bound',sch)
    print('Labeled graphs',labeled)
    print('Upper bound per isomorphism class',upper)
    print('Lower bound on classes',bound)


def recover(A):
    # Identify the substructures from adjacency alone. Sort only after identifying.
    n = len(A)
    assert np.array_equal(A@A,77*np.eye(n,dtype=int)+4*A+33)
    closed = [sum(1<<int(j) for j in np.flatnonzero(row)) | (1<<i)
              for i,row in enumerate(A)]
    count = Counter()
    triangles = []
    for i in range(n):
        for y in np.flatnonzero(A[i,:i]):
            j = int(y)
            mask = closed[i] & closed[j]
            candidates = mask & ((1<<j)-1)
            while candidates:
                bit = candidates & -candidates
                candidates -= bit
                k = bit.bit_length()-1
                if mask & closed[k] == mask:
                    triangles.append((k,j,i))
                    count.update((i,j,k))
    assert Counter(count.values()) == {1:270,10:81}
    core = sorted(v for v in count if count[v]==10)
    cells = sorted(t for t in triangles if all(count[x]==1 for x in t))
    assert len(cells) == 90 and len(set(sum(cells,()))) == 270
    D = A[np.ix_(sum(cells,()),sum(cells,()))].reshape(90,3,90,3).sum(axis=(1,3))
    slots = sorted(set(tuple(np.flatnonzero((row==9))) for row in D))
    # A cell is joined completely to all three cells on the opposite side.
    assert len(slots)==30 and all(len(s)==3 for s in slots)
    packets = sorted(set(tuple(sorted((s,tuple(np.flatnonzero(D[s[0]]==9))))) for s in slots))
    assert len(packets)==15
    vertices = np.array([sum((cells[c] for c in a+b),()) for a,b in packets])
    blocks = A[np.ix_(vertices.ravel(),vertices.ravel())].reshape(15,18,15,18).transpose(0,2,1,3)
    triples = set()
    for p in range(15):
        classes = {}
        for q in range(15):
            if q==p or not blocks[p,q].any():
                continue
            rel = blocks[p,q] @ blocks[p,q].T
            classes.setdefault(rel.tobytes(),[]).append(q)
        assert len(classes)==6
        for pair in classes.values():
            assert len(pair)==2
            triples.add(tuple(sorted([p]+pair)))
    # At this point use the original vertex order to recover the labeled inputs.
    assert core == list(range(81)) and np.array_equal(vertices.ravel(),np.arange(81,351))
    assert sorted(triples) == schedule()
    V = np.array(list(product(range(3),repeat=4)))
    normals = np.array([v for v in V if quadric(v) and next(x for x in v if x)==1])
    lookup = {tuple((V@v)%3 == 1):i for i,v in enumerate(normals)}
    order = np.array([lookup[tuple(A[core,81+9*i+3])] for i in range(30)])
    phi = np.zeros((15,6,3),int)
    signs = np.zeros(15,int)
    rows = np.zeros((15,6),int)
    maps = np.zeros((30,3,3),int)
    records = [[] for _ in range(15)]
    for t,tri in enumerate(sorted(triples)):
        p = tri[0]
        maps[t,0] = np.arange(3)
        for u,q in enumerate(tri[1:],1):
            maps[t,u] = blocks[p,q,:3,:3].argmax(axis=0)
        for p in tri:
            q = next(q for q in tri if q!=p)
            rel = blocks[p,q] @ blocks[p,q,:3,:].T
            records[p].append(rel.argmax(axis=1).reshape(6,3))
    for p in range(15):
        rec = np.array(records[p])
        found = 0
        for sign in (1,-1):
            for anchor in rec:
                candidate = (rec-anchor)%3 * sign % 3
                if not (candidate==candidate[:,:,:1]).all():
                    continue
                h = list(map(tuple,H))
                vals = list(map(tuple,candidate[:,:,0]))
                if set(h)==set(vals):
                    found += 1
                    phi[p] = anchor
                    signs[p] = sign
                    rows[p] = [h.index(q) for q in vals]
        assert found == 1
    return order,phi,signs,rows,maps


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Please run with assertions enabled.')
    arithmetic()
    for seed in [None, *range(10)]:
        for twist in ([False,True] if seed is None else [False]):
            args = parameters(twist,seed)
            A = graph(choices=args)
            if seed is None:
                data = read('srg351_110_37_33'+('_twist' if twist else '')+'.g6')
                assert np.array_equal(A, [[(v>>j)&1 for j in range(351)]for v in data])
            recovered = recover(A)
            assert all(np.array_equal(x,y) for x,y in zip(args,recovered))
            print('Recovered all choices for seed',seed,'twist',twist)
