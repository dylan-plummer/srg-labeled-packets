"""Build the packet graphs on 153, 736 and 2425 vertices using NumPy."""
from itertools import combinations, product
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent


def plus(n, x, y):
    return x ^ y if n == 4 else (x + y) % n


def times(n, x, y):
    if n == 4:
        # Symbols 0,1,z,1+z with z^2=z+1.
        return ((0,0,0,0), (0,1,2,3), (0,2,3,1), (0,3,1,2))[x][y]
    return x*y % n


def difference_table(q):
    """Field formula. Both fields must be among 2,3,4,5 in this implementation."""
    if q not in (3,4,5):
        raise ValueError('field arithmetic implemented here for q = 3, 4, 5')
    t = q-1
    def entry(x, i, y, j):
        if x == 0:
            return times(q, y, plus(q, 1, i+1))
        if y == 0:
            return times(q, x, plus(q, 1, j+1))
        z = plus(t, i, times(t, x-1, y-1))
        return plus(q, plus(q, x, y), times(q, z+1, j+1))
    indices = list(product(range(q), range(t)))
    return np.array([[entry(*v,*w) for w in indices] for v in indices])


def graph(q, matchings=None, row_orders=None, use_formula=False):
    """Unspecified label permutations and row assignments are identities.

    Keys (g,t,h,u), g<h, denote maps from packet (g,t) to packet (h,u).
    The keys for row_orders are the source packets (g,t).
    """
    if q not in (3,4,5):
        raise ValueError(q)
    t = q-1
    m = q*t
    H = (difference_table(q) if use_formula or q == 5 else
         np.loadtxt(ROOT/f'H{q}.txt', dtype=int))
    perms = dict(matchings or {})
    orders = dict(row_orders or {})
    packets = list(product(range(q+1), range(t)))
    for (g,y,h,w), p in perms.items():
        if ((g,y) not in packets or (h,w) not in packets or g >= h
                or sorted(p) != list(range(q))):
            raise ValueError('bad matching')
    for p, order in orders.items():
        if p not in packets or sorted(order) != list(range(m)):
            raise ValueError('bad row order')

    # Site (g,y,j) has coordinates (j,y) in the affine plane of order t.
    sites = list(product(range(q+1), range(t), range(t)))
    special = len(sites)
    d = q*q
    n = d*(special+1)
    M = np.zeros((n,n), dtype=np.int32)
    a,b = np.divmod(np.arange(d), q)

    def put(i, j, block):
        I,J = slice(i*d,(i+1)*d),slice(j*d,(j+1)*d)
        M[I,J],M[J,I] = block,block.T

    def label(g,y,j,h,w):
        row = t*((h-g) % (q+1)-1)+w
        row = orders.get((g,y),range(m))[row]
        return plus(q,b,H[row,q*j+a])

    # D_0 horizontal, D_1 vertical for q=3. Match the original 736 ordering.
    slope_order = {3:[0,None,1],4:[0,1,None,2],5:[0,1,2,3,None]}[q]
    dirs = {(times(t,r,1),times(t,r,s)) if s is not None else (0,r): idx
            for idx,s in enumerate(slope_order) for r in range(1,t)}
    for i in range(special+1):
        put(i,i,np.ones((d,d),dtype=int))
    for i,(g,y,j) in enumerate(sites):
        ell = b if g == q else plus(q,a,np.array([times(q,g,int(x)) for x in b]))
        put(i,special,a[:,None] == ell[None,:])
    for (i,(g,y,j)),(l,(h,w,k)) in combinations(enumerate(sites),2):
        if h == g:
            delta = (j^k,y^w) if t == 4 else ((j-k)%t,(y-w)%t)
            block = (a[:,None]+a[None,:]) % q == dirs[delta]
        else:
            p = label(g,y,j,h,w)
            p = np.array(perms.get((g,y,h,w),range(q)))[p]
            block = p[:,None] == label(h,w,k,g,y)[None,:]
        put(i,l,block)
    assert np.array_equal(M,M.T) and np.all(np.diag(M)==1)
    assert np.all(M.sum(axis=1) == d+q*(q+1)*t*t)
    # Matrix products for the two small orders. verify.py checks all sizes exactly.
    if q < 5:
        assert np.array_equal(M@M, m*m*np.eye(n,dtype=int)+d+q*t*t)
    np.fill_diagonal(M,0)
    return M


def filename(q, twist=False, complement=False):
    n = q*q*(1+(q+1)*(q-1)**2)
    k = q*q-1 + q*(q+1)*(q-1)**2
    mu = q*q+q*(q-1)**2
    if complement:
        return f'srg{n}_{n-1-k}_{n-2*k+mu-2}_{n-2*k+mu-2}'+('_twist' if twist else '')+'.g6'
    return f'srg{n}_{k}_{mu-2}_{mu}'+('_twist' if twist else '')+'.g6'


def encode(Z):
    n = len(Z)
    edges = Z[np.tril_indices(n,-1)].astype(np.uint8)
    digits = np.pad(edges,(0,(-len(edges))%6)).reshape(-1,6)
    data = digits @ np.array([32,16,8,4,2,1], dtype=np.uint8)
    header = bytes([126,63+(n>>12),63+(n>>6&63),63+(n&63)])
    return header+(data+63).tobytes()+b'\n'


def save(q,twist=False):
    changes = {(0,0,1,0): {3:(0,2,1),4:(1,2,0,3)}[q]} if twist else {}
    A = graph(q, changes)
    for comp in [False, True]:
        f = filename(q,twist,comp)
        Z = (1-np.eye(len(A),dtype=np.int32)-A) if comp else A
        (ROOT/f).write_bytes(encode(Z))
        print(f, int(Z.sum()//2))
    if q == 3 and not twist:
        lines = [' '.join(map(str,sorted([i,*np.flatnonzero(row)]))) for i,row in enumerate(A)]
        (ROOT/'design153_57_21.txt').write_text('\n'.join(lines)+'\n')


if __name__ == '__main__':
    for q in (3,4,5):
        if q == 5:
            np.savetxt(ROOT/'H5.txt',difference_table(5),fmt='%d')
        save(q)
        if q < 5:
            save(q,True)
