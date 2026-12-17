"""Verify the local 35-point graph and one pair of 75-point packets. No dependencies."""
from itertools import combinations

if not __debug__:
    raise RuntimeError('Keep assertions enabled')


def gram(T):
    return [[sum(x*y for x,y in zip(a,b)) for b in T] for a in T]


def regular_blocks(T, size, k, diagonal=None):
    for i,row in enumerate(T):
        for j in range(0,len(T),size):
            goal = diagonal if diagonal is not None and j//size == i//size else k
            assert sum(row[j:j+size]) == goal


def local():
    # Pairs of complementary 4-subsets of an 8-set, using the representative through 7.
    subsets = [set((*e,7)) for e in combinations(range(7),3)]
    spread = [[0,31,32,33,34],[1,5,9,10,11],[2,3,12,22,27],[4,18,21,23,24],
              [6,8,13,20,29],[7,17,26,28,30],[14,15,16,19,25]]
    indices = sum(spread,[])
    assert sorted(indices)==list(range(35))
    T = [[int(i==j or len(subsets[i]&subsets[j])%2) for j in indices] for i in indices]
    regular_blocks(T,5,2,5)
    assert gram(T)==[[8+9*(i==j) for i in indices] for j in indices]
    print('Order 35 local matrix, seven 5-cliques, closed square 9I+8J')
    return T


def example():
    X = [[(0,i),(1,i),(2,i),(3,(i+1)%3),(4,(i+2)%3)] for i in range(3)]*5
    Y = [[(p,(p+d)%5) for p in range(5)] for d in (1,2)]*3
    Y += [[0,1,2,(1,2),(3,4)], [0,1,2,(1,3),(2,4)], [0,1,2,(1,4),(2,3)]]*3
    def edge(p,i,y):
        return int(p in y) if isinstance(y,tuple) else int((p==0)!=(i==y))
    L = [[edge(p,i,y) for y in sum(Y,[])] for p,i in sum(X,[])]
    regular_blocks(L,5,2)
    regular_blocks(list(zip(*L)),5,2)
    # With Z=5L-2J, check ZZ^t Z = 75^2 Z.
    Z = [[5*a-2 for a in row] for row in L]
    assert sum(a*a for row in Z for a in row)==6*75**2
    for i,row in enumerate(gram(Z)):
        for j,col in enumerate(zip(*Z)):
            assert sum(u*v for u,v in zip(row,col))==75**2*Z[i][j]
    print('Order 75 link, all cell degrees two, centered rank six, singular values 15')
    return L


if __name__=='__main__':
    local()
    example()
