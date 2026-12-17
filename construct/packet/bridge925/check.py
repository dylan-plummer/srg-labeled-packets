"""Exact checks for the two-packet reduction at (925,384,158,160). Python 3.10+."""
from itertools import combinations, combinations_with_replacement as multisets, permutations
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
import networkx as nx
import sympy as sp
import numpy as np
from math import isqrt, lcm, comb

V = range(5)
E = list(combinations(V,2))
PERMS = [tuple(E.index(tuple(sorted((p[i],p[j])))) for i,j in E) for p in permutations(V)]
A = (0,0,15,15,15,0,15,15,0,0)
B = (0,10,10,10,10,10,10,5,5,5)
C = (3,3,12,12,15,6,6,6,6,6)
D = (5,5,5,15,10,10,5,10,5,5)
TWIN = (0,0,0,30,15,15,0,15,0,0)
profiles = [A,B,C,D]
if not __debug__:
    raise RuntimeError('Keep assertions enabled')


def orbit(x):
    return {tuple(x[i] for i in p) for p in PERMS}


def candidates(cap):
    # Exhaust regular weighted K5s. Sort the first vertex's incident weights.
    seen = set()
    for a,b,c,d in multisets(range(2*cap+1),4):
        if a+b+c+d != 2*cap:
            continue
        for e in range(2*cap-b+1):
            for f in range(2*cap-c+1):
                g = 2*cap-a-e-f
                if not 0 <= g <= 2*cap-d:
                    continue
                # Last three vertices form a triangle with prescribed degrees.
                u,v,w = 2*cap-b-e, 2*cap-c-f, 2*cap-d-g
                if (u+v+w)%2:
                    continue
                h = (u+v-w)//2
                i,j = u-h,v-h
                if min(h,i,j)<0 or max(h,i,j)>2*cap:
                    continue
                x = a,b,c,d,e,f,g,h,i,j
                if x in seen:
                    continue
                seen.update(y for y in orbit(x) if y[0]<=y[1]<=y[2]<=y[3])
                yield x


def gram(x):
    G = [[18 if i==j else 0 for j in V] for i in V]
    for (i,j),a in zip(E,x):
        G[i][j] = G[j][i] = a-12
    return G


def inverse(G):
    A = [list(map(Fraction,row[:4]))+[Fraction(i==j) for j in range(4)]
         for i,row in enumerate(G[:4])]
    for i in range(4):
        assert A[i][i]>0
        A[i] = [a/A[i][i] for a in A[i]]
        for j in range(4):
            if j!=i:
                A[j] = [a-A[j][i]*b for a,b in zip(A[j],A[i])]
    return [x[4:] for x in A]


def projection(profile):
    U = inverse(gram(profile))
    d = lcm(*(u.denominator for line in U for u in line))
    U = [[int(u*d) for u in line] for line in U]
    W = [[15*int(i in p)-6 for i in range(4)] for p in E]
    T = [[sum(a*b for a,b in zip(z,row)) for row in U] for z in W]
    return d, [[sum(a*b for a,b in zip(z,w)) for w in W] for z in T]


def possible(profile,required=None):
    if max(profile)==30:return 4
    d,G = projection(profile)
    I = [i for i,a in enumerate(profile) if a]
    R = [18*d-G[i][i] for i in range(10)]
    if any(R[i]<0 for i in I):
        return 0
    options = {}
    for i,j in multisets(I,2):
        choices = {v for k in range(-12,19)
                   if (v:=R[i]*R[j]-(k*d-G[i][j])**2)>=0}
        if not choices:
            return 1
        options[i,j] = options[j,i] = choices
    # One rational square class for all nonzero squared areas.
    tests = [s for (i,j),s in options.items() if i<j and 0 not in s]
    for i in I:
        if R[i]>0:
            tests.append(set.union(*(options[i,j] for j in I))-{0})
    tests.sort(key=len)
    assert tests
    valid = [a for a in tests[0] if all(any(isqrt(a*b)**2==a*b for b in s) for s in tests[1:])]
    if required:
        assert valid and all(isqrt(required*a)**2==required*a for a in valid)
    return 3 if valid else 2


def rank_two(R):
    # Exact PSD test of rank at most two by symmetric elimination.
    for k in range(2):
        if any(R[i][i]<0 for i in V):
            return False
        i = next((i for i in V if R[i][i]),None)
        if i is None:
            break
        R = [[R[i][i]*R[a][b]-R[a][i]*R[i][b] for b in V] for a in V]
    return not any(any(row) for row in R)


cycles = sorted(set.union(*(orbit(x) for x in candidates(1))) | orbit((2,0,0,0,0,0,0,1,1,1)))


def fit(a,b):
    d,U = projection(a)
    for Z in cycles:
        if any(u>v for u,v in zip(Z,a)):
            continue
        I = [i for i,cnt in enumerate(Z) for _ in range(cnt)]
        for x in orbit(b):
            G = gram(x)
            R = [[G[i][j]*d-U[I[i]][I[j]] for j in V] for i in V]
            if rank_two(R):
                yield Z,x


def profile_checks():
    F = Counter()
    survivors = []
    for p in candidates(15):
        stage = possible(p)
        F[stage] += 1
        if stage >= 3:
            survivors.append(p)
    print('Profiles and first failing test: 0 norm, 1 area, 2 square class, 3 pass',sorted(F.items()))
    assert sorted(survivors)==[TWIN,A,B,C,D]
    assert len(cycles)==22
    pair = [[len(list(fit(a,b))) for b in profiles+[TWIN]] for a in profiles]
    print('Compatibility matrix A,B,C,D versus A,B,C,D,T',pair)
    assert pair==[[0,0,30,0,0],[0,0,12,0,0],[12,4,0,0,10],[0,0,0,0,3]]


def mark(p):
    return next(i for i in V if sorted(a for e,a in zip(E,p) if i in e)==[3,3,12,12])


def packing():
    X = sorted(orbit(C))
    Y = sorted(orbit(A)|orbit(B)|orbit(TWIN))
    assert (len(X),len(Y))==(30,32)
    def tuples(size):
        for indices in multisets(range(len(X)),size):
            sums = tuple(sum(x) for x in zip(*(X[i] for i in indices))) if size else (0,)*10
            yield indices, tuple(v%5 for v in sums)
    for r in range(1,7):
        H = defaultdict(list)
        for left,s in tuples(r//2):
            H[s].append(left)
        reps = set()
        count = Counter()
        for right,s in tuples(r-r//2):
            for left in H[tuple(-v%5 for v in s)]:
                if left and left[-1]>right[0]:
                    continue
                T = [X[i] for i in left+right]
                collisions = sum(comb(k,2) for k in Counter(mark(p) for p in T).values())
                count[collisions] += 1
                if r==6:
                    reps.add(min(tuple(sorted(tuple(t[j] for j in p)for t in T))for p in PERMS))
        print('Number of C profiles',r,'cell counts',dict(sorted(count.items())))
        if r in [1,2,4]:
            assert not count
        if r==3:
            assert set(count)=={0}
        if r==5:
            assert min(count)>=6
        if r==6:
            assert len(reps)==10
            for rep in sorted(reps):
                six(rep)


def supports(a,sf):
    """Enumerate the candidate residual vectors after a fixed nonzero vector."""
    assert possible(a,sf)==3
    d,U = projection(a)
    R = [18*d-U[i][i] for i in range(10)]
    r = next(i for i in range(10) if R[i]>0)
    W = []
    for i in range(10):
        for k in range(-12,19):
            if 12<=k<=17:
                continue
            x = k*d-U[i][r]
            u = R[r]*R[i]-x*x
            if u>=0 and u%sf==0 and isqrt(u//sf)**2==u//sf:
                for y in sorted({isqrt(u//sf),-isqrt(u//sf)}):
                    W.append((i,x,y))
    def dot(v,w):
        i,x,y = v
        j,t,z = w
        return U[i][j]*R[r]+x*t+sf*y*z
    K = d*R[r]
    H = [[dot(v,w) for w in W] for v in W]
    adj = nx.Graph()
    adj.add_nodes_from(range(len(W)))
    adj.add_edges_from((i,j) for i,j in combinations(range(len(W)),2)
                       if H[i][j]%K==0 and -12*K<=H[i][j]<=11*K)
    root = W.index((r,R[r],0))
    for c in nx.find_cliques(adj,nodes=[root]):
        if len(set(W[i][0] for i in c))==10:
            yield sp.Matrix([[H[i][j]//K for j in c] for i in c])


def canonical(B):
    # Test full Gram equality up to permutation with the model on thirteen types.
    sides = list(product(V, range(3)))
    Y = E + [0,1,2]
    def entry(p,j,v):
        neighbor = (p in v) if isinstance(v,tuple) else ((p==0)!=(j==v))
        return 15*int(neighbor)-6
    L = sp.Matrix([[entry(*x,y) for y in Y] for x in sides])
    model = L.T*L/45
    def gr(M):
        G=nx.Graph()
        G.add_nodes_from(range(M.rows))
        for i,j in combinations(range(M.rows),2):
            G.add_edge(i,j,k=M[i,j])
        return G
    em = nx.algorithms.isomorphism.categorical_edge_match('k',None)
    match = nx.algorithms.isomorphism.GraphMatcher(gr(B),gr(model),edge_match=em)
    assert match.is_isomorphic()
    p = match.mapping
    assert B==model.extract([p[i] for i in range(13)],[p[i] for i in range(13)])

    # Force all multiplicities, allowing zero at this step.
    I = B.rref()[1]
    assert len(I)==6
    Q = B.extract(I,range(13))
    A6 = B.extract(I,I)
    coeff = sp.Matrix([list(Q[:,j]*Q[:,j].T) for j in range(13)]).T
    mult = sp.Matrix([3 if p[i]<4 else 6 if p[i]<10 else 9 for i in range(13)])
    assert coeff.rank()==13 and coeff*mult==225*sp.Matrix(list(A6))
    other = set()
    inv = A6.inv()
    for row in product([-6,9],repeat=6):
        v = sp.Matrix([row])*inv
        if (v*sp.Matrix(row))[0]==18:
            vec=tuple(v*Q)
            if set(vec)<={9,-6}:
                other.add(vec)
    assert len(other)==15
    full = L.extract(range(15),[p[i] for i in range(13)])
    assert other=={tuple(full[i,:]) for i in range(15)}
    coeff = sp.Matrix([list(full[i,:].T*full[i,:]) for i in range(15)]).T
    assert coeff.rank()==15 and coeff*(5*sp.ones(15,1))==225*sp.Matrix(list(B))


def six(rep):
    def residual(x):
        a = mark(x)
        t = [0]*5
        t[a] = 3
        left = [i for i in V if i!=a and x[E.index(tuple(sorted((i,a))))]==12]
        assert len(left)==2
        t[left[0]],t[left[1]] = 1,2
        return t
    H = np.array([residual(x) for x in rep],dtype=int)
    pairs = np.array([[(3*(i%3==j%3)-1)*(1 if (i<3)==(j<3) else -1)
                       for j in range(6)] for i in range(6)])
    for t,x in zip(H,rep):
        assert all(9+3*pairs[t[i],t[j]]==m for (i,j),m in zip(E,x))
    choices = np.array(list(product(range(6),repeat=6)),dtype=int)
    # For vertices in different cells the total centered inner product is 0.
    good = (pairs[choices[:,:,None],H[None,:,:]].sum(axis=1)%5==2).all(axis=1)
    choices = choices[good]
    tri = np.array([[1,0],[-1,1],[0,-1],[-1,0],[1,-1],[0,1]])
    P = np.column_stack((tri[choices].reshape(len(choices),12),5*(choices>=3)-1))
    cols = P[:,:,None]*P[:,None,:]
    target = np.diag(300*np.ones(18,dtype=int))
    target[:12,:12] = np.kron(np.eye(6,dtype=int),np.array([[2,-1],[-1,2]]))*25
    upper = np.triu_indices(18)
    M = sp.Matrix(cols[:,upper[0],upper[1]].T.tolist())
    rhs = sp.Matrix(target[upper].tolist())
    pivots = M.row_join(rhs).to_DM().rref()[1]
    print('Words',len(choices),'rank',len(pivots)-1,'augmented rank',len(pivots),flush=True)
    assert pivots[-1]==len(choices)


if __name__=='__main__':
    profile_checks()
    assert not list(supports(D,35))
    fits=list(supports(C,2))
    assert len(fits)==4
    for G in fits:
        canonical(G)
    print('Every surviving matrix has the model form up to independent row and column permutations')
    packing()
