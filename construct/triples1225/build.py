"""Construct a graph on 1225 vertices from a quadrangle and a triple system."""
from pathlib import Path
from itertools import product, combinations
import numpy as np

HERE = Path(__file__).resolve().parent


def quadrangle():
    # GF(4) = GF(2)[w]/(w^2+w+1), in order 0,1,w,w+1.
    prod = np.array([[0,0,0,0], [0,1,2,3], [0,2,3,1], [0,3,1,2]])
    points = [p for p in product(range(4), repeat=4)
              if sum(bool(x) for x in p) in (2, 4) and next(x for x in p if x) == 1]
    points.sort(key=lambda p: (p[0] != p[1] or p[2] != p[3], p))
    P = np.array(points)
    X = prod[P[:,None,:], prod[P,P][None,:,:]]
    T = (np.bitwise_xor.reduce(X, axis=-1) == 0).astype(int)
    assert T.shape == (45,45) and np.all(T[:5,:5] == 1)
    assert np.all(T.sum(1) == 13) and np.all(T@T == 8*np.eye(45) + 2*T + 3)
    return T


def triples():
    # Delete point 0 from STS(13), then replace every point by two.
    blocks = sorted(tuple(sorted((i+d)%13 for d in base))
                    for i in range(13) for base in [(0,1,4), (0,2,7)])
    pairs = [b[1:] for b in blocks if 0 in b]
    assert sorted(x for pair in pairs for x in pair) == list(range(1,13))
    key = {x: 4*g + 2*i for g,pair in enumerate(pairs) for i,x in enumerate(pair)}
    triangles = sorted(tuple(sorted((key[x]+i, key[y]+j, key[z]+(i^j))))
                       for x,y,z in blocks if x != 0 for i,j in product(range(2),repeat=2))
    edges = sorted(e for tr in triangles for e in combinations(tr,2))
    assert edges == [(i,j) for i,j in combinations(range(24),2) if i//4 != j//4]
    return triangles


def table():
    # Columns are (a,y), with a running through a square and a nonsquare.
    H = np.array([[x*y - x*x*pow(4*a,-1,5) if i == 0 else a*(y + 3*x)**2
                   for a in [1,2] for y in range(5)] for i in range(2) for x in range(5)]) % 5
    for i,j in combinations(range(10),2):
        assert np.all(np.bincount((H[i]-H[j])%5,minlength=5) == 2)
    return H


def graph(twist=False):
    T, H = quadrangle(), table()
    M = np.zeros((1225,1225),dtype=np.int32)
    # Q = F5^2 followed by six groups, each with four packets of ten cells of five.
    M[:25,:25] = 1
    x,y = np.divmod(np.arange(25),5)
    u = np.arange(200)//5 + 5
    for g in range(6):
        I = slice(25+200*g,25+200*(g+1))
        direction = (x+g*y)%5 if g < 5 else y
        M[I,I] = T[u[:,None],u]
        M[:25,I] = T[direction[:,None],u]
        M[I,:25] = M[:25,I].T
    used = [0]*24
    for index,tri in enumerate(triples()):
        labels = {}
        for p in tri:
            labels[p] = (H[used[p],np.arange(50)//5] + np.arange(50)%5)%5
            used[p] += 1
        if twist and index == 0:
            p = tri[0]
            labels[p] = np.array([1,0,2,3,4])[labels[p]]
        for p,q in combinations(tri,2):
            I,J = [slice(25+50*i,25+50*(i+1)) for i in (p,q)]
            M[I,J] = labels[p][:,None] == labels[q]
            M[J,I] = M[I,J].T
    assert used == [10]*24
    assert np.array_equal(M,M.T) and np.all(M.diagonal() == 1)
    np.fill_diagonal(M,0)
    return M


def save(A, name):
    n = len(A)
    i,j = np.tril_indices(n,-1)
    bits = np.pad(A[i,j], (0, (-len(i)) % 6))
    head = bytes([126, 63+(n>>12), 63+((n>>6)&63), 63+(n&63)])
    data = (63 + bits.reshape(-1,6) @ np.array([32,16,8,4,2,1])).astype('uint8')
    (HERE/name).write_bytes(head + data.tobytes() + b'\n')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Please run with assertions enabled.')
    for twist in (False, True):
        A = graph(twist)
        # Every entry is an integer, and all dot products are at most 1225.
        assert np.all(A.sum(1) == 264)
        assert np.array_equal(A@A, 209*np.eye(1225,dtype=int) + 8*A + 55)
        suffix = '_twist' if twist else ''
        save(A, 'srg1225_264_63_55'+suffix+'.g6')
        save(1-A-np.eye(len(A),dtype=int), 'srg1225_960_750_760'+suffix+'.g6')
        print('Exact matrix identity passed for', 'twisted' if twist else 'base', 'graph.')
