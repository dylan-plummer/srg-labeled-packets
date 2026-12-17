"""Deterministic construction from the elliptic quadric over F3 and lines of PG(3,2)."""
from itertools import product, combinations
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent

H = np.array([
    [0,0,0,0,0,0],
    [0,0,1,1,2,2],
    [0,1,0,2,1,2],
    [0,1,2,0,2,1],
    [0,2,1,2,0,1],
    [0,2,2,1,1,0],
])


def schedule():
    # Multiply both coordinates of F4^2 by w. Integers are base 4 with
    # digits 0, 1, w, w+1, where w^2=w+1. Addition is binary XOR.
    def rotate(v):
        m = [0,2,3,1]
        return 4*m[v//4] + m[v%4]
    points = range(1,16)
    spread = sorted({tuple(sorted((v, rotate(v), rotate(rotate(v))))) for v in points})
    index = {v:3*g+j for g,row in enumerate(spread) for j,v in enumerate(row)}
    assert sorted(index.values()) == list(range(15))
    triples = sorted({tuple(sorted((index[x],index[y],index[x^y])))
                      for x,y in combinations(points,2) if index[x]//3 != index[y]//3})
    assert sorted(e for t in triples for e in combinations(t,2)) == [
        (x,y) for x,y in combinations(range(15),2) if x//3 != y//3]
    return triples


def quadric(x):
    return ((x*x) @ np.array([1,1,1,-1])) % 3


def parameters(twist=False, seed=None):
    """With seed=None choose the published instance, otherwise sample the family."""
    rng = np.random.default_rng(seed) if seed is not None else None
    if twist and rng is not None:
        raise ValueError('Use either twist or a seed.')
    def perm(n):
        return rng.permutation(n) if rng is not None else np.arange(n)
    phi = np.array([[np.arange(3)]+[perm(3) for _ in range(5)] for _ in range(15)])
    signs = rng.choice([-1,1],15) if rng is not None else np.ones(15,dtype=int)
    rows = np.array([perm(6) for _ in range(15)])
    maps = np.array([[np.arange(3),perm(3),perm(3)] for _ in range(30)])
    if twist:
        # Negating both later labels is equivalent to negating the first alone.
        maps[0,1:] = (-maps[0,1:])%3
    return perm(30),phi,signs,rows,maps


def graph(twist=False, seed=None, choices=None):
    """Supply a tuple as in parameters() to control all the construction choices."""
    if choices is not None and (twist or seed is not None):
        raise ValueError('Explicit choices override the sampling interface.')
    order,phi,signs,rows,maps = parameters(twist,seed) if choices is None else choices
    for array,shape in [(order,(30,)),(phi,(15,6,3)),(rows,(15,6)),(maps,(30,3,3))]:
        if array.shape != shape or not np.all(np.sort(array,axis=-1) == np.arange(shape[-1])):
            raise ValueError('Invalid permutations')
    if signs.shape != (15,) or not np.all(np.abs(signs)==1):
        raise ValueError('Invalid signs')
    if not (np.all(phi[:,0] == np.arange(3)) and np.all(maps[:,0] == np.arange(3))):
        raise ValueError('The first cell and first packet must have identity permutations.')
    for i,j in combinations(range(6),2):
        assert np.bincount((H[i]-H[j])%3).tolist() == [2,2,2]
        assert np.bincount((H[:,i]-H[:,j])%3).tolist() == [2,2,2]
    P = np.array(list(product(range(3),repeat=4)))
    normals = np.array([v for v in P if quadric(v) and next(x for x in v if x) == 1])
    assert normals.shape == (30,4)
    A = np.zeros((351,351),dtype=np.int32)
    A[:81,:81] = quadric(P[:,None]-P[None,:]) == 0
    # Each packet comprises a pair of directions. A cell is a level set
    # label in one direction and has three copies in the outer graph.
    values = (P @ normals[order].T)%3
    r = np.arange(270)
    A[:81,81:] = values[:,r//9] == (r//3)%3
    A[81:,:81] = A[:81,81:].T
    A[81:,81:] = ((r[:,None]//3 == r//3) |
                   ((r[:,None]//18 == r//18) & (r[:,None]//9 != r//9)))
    count = [0]*15
    for t,tri in enumerate(schedule()):
        labels = {}
        cell,b = np.divmod(np.arange(18),3)
        for u,p in enumerate(tri):
            row = rows[p,count[p]]
            value = (phi[p,cell,b] + signs[p]*H[row,cell])%3
            labels[p] = maps[t,u,value]
            count[p] += 1
        for p,q in combinations(tri,2):
            I,J = [slice(81+18*x,81+18*(x+1)) for x in (p,q)]
            A[I,J] = labels[p][:,None] == labels[q]
            A[J,I] = A[I,J].T
    assert count == [6]*15
    assert np.all(A.diagonal()==1) and np.array_equal(A,A.T)
    np.fill_diagonal(A,0)
    return A


def save(A,name):
    n = len(A)
    i,j = np.tril_indices(n,-1)
    bits = np.pad(A[i,j],(0,(-len(i))%6))
    head = bytes([126,63+(n>>12),63+((n>>6)&63),63+(n&63)])
    code = (63+bits.reshape(-1,6) @ np.array([32,16,8,4,2,1])).astype('uint8')
    (HERE/name).write_bytes(head+code.tobytes()+b'\n')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    for twist in (False,True):
        A = graph(twist)
        residual = A@A-77*np.eye(351,dtype=int)-4*A-33
        print('twist',twist,'degrees',np.unique(A.sum(1),return_counts=True))
        print('residual',np.unique(residual,return_counts=True))
        assert np.all((A==0)|(A==1)) and np.all(A.sum(1)==110) and np.all(residual==0)
        suffix = '_twist' if twist else ''
        save(A,'srg351_110_37_33'+suffix+'.g6')
        save(1-A-np.eye(len(A),dtype=int),'srg351_240_162_168'+suffix+'.g6')
