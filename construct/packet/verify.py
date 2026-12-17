"""Independent verification by bit sets. Standard Python 3.10+ only."""
from itertools import combinations, product, permutations
from pathlib import Path
from collections import Counter
from math import factorial
from hashlib import sha256

ROOT = Path(__file__).resolve().parent


def check(value, info):
    if not value:
        raise ValueError(info)


def read(name, n):
    buf = (ROOT/name).read_bytes()
    print(name, sha256(buf).hexdigest())
    payload = buf.rstrip(b'\r\n')
    check(all(63 <= z <= 126 for z in payload), 'non-graph6 symbol')
    d = [z-63 for z in payload]
    check(d[0] == 63 and d[1] < 63 and (d[1]<<12)+(d[2]<<6)+d[3] == n, 'order')
    check(len(d) == 4+(n*(n-1)//2+5)//6, 'length')
    bits = ((z>>k) & 1 for z in d[4:] for k in range(5,-1,-1))
    sets = [0]*n
    for j in range(n):
        for i in range(j):
            if next(bits):
                sets[j] |= 1<<i
                sets[i] |= 1<<j
    check(not any(bits), 'padding')
    return sets


def verify_srg(G, params):
    n,k,lam,mu = params
    check(all((R>>i)&1==0 and R.bit_count()==k for i,R in enumerate(G)), 'degree')
    pairs = 0
    for i,j in combinations(range(n),2):
        edge = G[i]>>j & 1
        c = (G[i]&G[j]).bit_count()
        if c != (lam if edge else mu):
            raise ValueError((i,j,edge,c))
        pairs += edge
    print('Verified',params,'edges',pairs,'nonedges',n*(n-1)//2-pairs)


def table(q):
    H = [list(map(int,L.split())) for L in (ROOT/f'H{q}.txt').read_text().splitlines()]
    D = q*(q-1)
    check(len(H)==D and all(len(r)==D and set(r)<=set(range(q)) for r in H),q)
    for arr in (H,list(zip(*H))):
        for x,y in combinations(arr,2):
            vals = [(a^b if q==4 else (a-b)%q) for a,b in zip(x,y)]
            check(Counter(vals)==dict.fromkeys(range(q),q-1),'Hadamard')
    print('Row and column balance checked for q =',q)
    return H


def check_labels153(G,H,twist):
    # Direct adjacency rule in F2^2, with external classes tabulated per packet.
    V = list(product(range(4),range(2),range(2),range(3),range(3)))
    V += [(4,0,0,c,d) for c,d in product(range(3),repeat=2)]
    for v,w in combinations(range(153),2):
        g,y,j,a,b = V[v]
        h,u,i,c,d = V[w]
        if g == h:
            eq = (j,y)==(i,u) or ((j^i,y^u)==[(1,0),(0,1),(1,1)][(a+c)%3])
        elif h == 4:
            eq = [c,(c+d)%3,(c-d)%3,d][g] == a
        else:
            neighbors = [[1,2,3],[2,3,0],[3,0,1],[0,1,2]]
            s = b+H[2*neighbors[g].index(h)+u][3*j+a]
            z = d+H[2*neighbors[h].index(g)+y][3*i+c]
            eq = ((-s if twist and (g,y,h,u)==(0,0,1,0) else s)-z)%3==0
        check(eq==bool(G[v]>>w & 1),('label',v,w))


def indices(mask):
    while mask:
        bit = mask & -mask
        mask -= bit
        yield bit.bit_length()-1


def cliques(G, U, k):
    if not k:
        yield ()
        return
    for i in indices(U):
        if U.bit_count() < k:
            break
        U ^= 1<<i
        for rest in cliques(G,U&G[i],k-1):
            yield (i,)+rest


def census(G,twist):
    C = list(cliques(G,(1<<153)-1,9))
    check(len(C)==57,'9-cliques')
    counts = Counter(edge for c in C for edge in combinations(c,2))
    hist = Counter()
    for i,j in combinations(range(153),2):
        if not (G[i]>>j & 1):
            continue
        check((counts[i,j]==0)==(j<144 and i//36!=j//36),('coverage',i,j))
        common = G[i]&G[j]
        e = sum((common&G[k]).bit_count() for k in indices(common))//2
        hist[e] += 1
    check(hist[63]==(830 if twist else 828),'4-cliques')
    print('9-cliques',len(C),'uncovered edges',4284-len(counts),'edges in 63 four-cliques',hist[63])


def design(G):
    lines = (ROOT/'design153_57_21.txt').read_text().splitlines()
    B = [list(map(int,line.split())) for line in lines]
    check(len(B)==153 and all(row==list(indices(G[i]|1<<i)) for i,row in enumerate(B)),'blocks')
    check(Counter(p for row in B for p in combinations(row,2))==
          dict.fromkeys(combinations(range(153),2),21),'lambda')
    print('Verified symmetric 2-(153,57,21) design, all points absolute')


def counts(H):
    # Independently recover the allowed row maps from the 6 x 6 matrix.
    def compatible(r,c,e):
        return all((H[r[i]][c[j]]-H[r[0]][c[j]]-H[r[i]][c[0]]+H[r[0]][c[0]]
                    -e*H[i][j])%3==0 for i,j in product(range(6),repeat=2))
    ident = tuple(range(6))
    flip = (3,4,5,0,1,2)
    for c,expected in [(ident,(ident,1)), (flip,((0,5,2,3,4,1),2))]:
        good = [(r,e) for r in permutations(ident) for e in (1,2) if compatible(r,c,e)]
        check(good==[expected], 'rigidity')
    check(H==[list(x) for x in zip(*H)] and not any(H[0]),'normal form')
    for i,j in product(range(1,6),repeat=2):
        check(sum(a*b for a,b in zip(H[i],H[j]))%3==2-(i==j),'Gram matrix')
    c3 = 2**7*3**17
    trivial = (2**24-2**7)*3**16
    print('Fixed row assignments, C3',c3,'trivial',trivial,'total',trivial+c3)
    raw = factorial(6)**8 * 6**24
    print('Variable row assignments, q=3 lower bound',raw//(48*4**4*3**8))
    print('Variable row assignments, q=4 lower bound',
          24**75*factorial(11)**15//(factorial(16)*factorial(5)*36**10))


if __name__ == '__main__':
    for q, params, dual in [(3,(153,56,19,21),(153,96,60,60)),
                            (4,(736,195,50,52),(736,540,396,396)),
                            (5,(2425,504,103,105),(2425,1920,1520,1520))]:
        H = table(q)
        n = params[0]
        for twist in ([False,True] if q<5 else [False]):
            def filename(t):
                return 'srg'+'_'.join(map(str,t))+('_twist' if twist else '')+'.g6'
            G = read(filename(params),n)
            K = read(filename(dual),n)
            check(all((G[i]^K[i])==((1<<n)-1)^(1<<i) for i in range(n)), 'complement')
            verify_srg(G,params)
            verify_srg(K,dual)
            if q==3:
                check_labels153(G,H,twist)
                census(G,twist)
                if not twist:
                    design(G)
                    counts(H)
