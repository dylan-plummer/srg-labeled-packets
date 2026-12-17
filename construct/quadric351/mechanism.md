# Why the packet construction transfers

The 153 and 736 graphs used pairs of packets. The 1225 and 351 graphs use triples. The same spectral calculation explains all four choices and gives a filter for future searches.

## Packet lemma

Write $M=I+A$. Keep a core and partition the remaining vertices into packets, each with $m$ cells of $q$ vertices. Select a collection of $d$-subsets of packets with $d\ge2$. Each packet occurs in $m$ subsets and each packet pair occurs at most once. In each packet use one labeling per incident subset, with the following properties.

1. Each label in a $q$-set occurs once per cell.
2. Any two labelings on that packet take every ordered pair of values exactly $m/q$ times.

For example take a generalized Hadamard matrix of order $m$ over a group of order $q$. Use the rows for the labelings and the columns for the cells. The vertex coordinate within a cell is translated by its table entry. Independent output permutations are harmless.

Across each scheduled pair use equality of labels for its unique subset. For every other pair of cells take the entire block of $M$ constant, including the diagonal blocks. Require core-to-cell entries to be constant on each cell for each fixed core vertex. The core itself can be arbitrary.

**Lemma.** The subspace of vectors vanishing on the core and summing to zero in each cell is invariant under $M$. On it the spectrum consists of $m(d-1)$ and $-m$. Each scheduled subset contributes multiplicities $q-1$ and $(d-1)(q-1)$ respectively.

**Proof.** In a fixed packet and for a fixed labeling, pull back zero-sum functions on the $q$ labels. This gives a $(q-1)$-space of vectors with zero cell sums. Different labelings give orthogonal spaces by the ordered pair condition. Their $m$ spaces exhaust the $m(q-1)$ dimensions of cell contrasts. A scheduled matching acts by $m$ times the identification between the two spaces for that subset, since each label occurs $m$ times. It annihilates all the other spaces by orthogonality. The constant blocks also annihilate all cell contrasts. Grouping by scheduled subset gives the direct sum of $m(J_d-I_d)$ acting on the $d$ copies of each label space. This proves the lemma.

It remains to check the action on vectors constant on cells, with arbitrary core coordinates. Replace each matching block by $J_q/q$ for this check. For a regular graph of degree $k$ this action on the subspace orthogonal to the all-ones vector must also have its eigenvalues in $\{m(d-1),-m\}$. These two checks suffice by the spectral characterization of strongly regular graphs.

## Reading the parameters backwards

If the restricted adjacency eigenvalues are $r,s$ with $r>0>s+1$, then $m=-s-1$ and $d=1+(r+1)/m$. In the complete multipartite schedule with $L$ groups of $p$ packets each, $(L-1)p=m(d-1)$. Thus a cell size $q$ and factorization of $m(d-1)$ predict the core size $h=n-Lpmq$.

| $(n,k)$ | $r,s$ | $m$ | $d$ | $q$ | $L$ | $p$ | $h$ |
|---|---|---:|---:|---:|---:|---:|---:|
| 153, 56 | 5, −7 | 6 | 2 | 3 | 4 | 2 | 9 |
| 736, 195 | 11, −13 | 12 | 2 | 4 | 5 | 3 | 16 |
| 1225, 264 | 19, −11 | 10 | 3 | 5 | 6 | 4 | 25 |
| 351, 110 | 11, −7 | 6 | 3 | 3 | 5 | 3 | 81 |

The last row breaks the earlier pattern $h=q^2$. Its core carries a graph of its own.

## How to recognize the core at 351

Try an 81-point regular core with closed adjacency $R$. Assign to each of the 90 outer cells a hyperplane of size 27, using 30 directions and three levels per direction. Write $W$ for the $81\times90$ incidence matrix. Each core point sees 90 outer vertices, so $R$ has row sum 21. Each outer vertex sees 27 core points and 72 vertices outside its group, leaving 12 local vertices in its closed neighborhood. This suggests four local cells per vertex. Pair the directions, putting one pair in each packet, and take the closed cell adjacency $T$ to be 15 copies of $I_6+A(K_{3,3})$.

The desired equation is $M^2=72I+6M+33J$. Its core-to-cell block gives
$$RW+3WT+24J=6W+33J.$$
Each opposite half of a packet is a partition of the core, so $WT=W+J$. Consequently $RW=3W+6J$. All 30 direction spaces must therefore be in the $+3$ eigenspace of $R$ on zero-sum vectors. They use 60 dimensions. On the other 20 dimensions the core equation forces eigenvalues $12$ or $-6$ because $W^T$ vanishes there. The trace $81=21+60\cdot3+20(-6)$ forces all twenty to be $-6$. This predicts a strongly regular core with parameters $(81,20,1,6)$, precisely the [Brouwer–Haemers graph](https://aeb.win.tue.nl/drg/graphs/Brouwer-Haemers.html). Its elliptic quadric supplies exactly the requisite thirty nonisotropic directions.

The lemma is a sufficient construction principle subject to the residual check. Failure of the arithmetic or nonexistence of one of the ingredients excludes only the proposed construction.
