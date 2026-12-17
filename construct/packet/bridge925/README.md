# A limit of the packet construction at order 925

This is a **family exclusion** for (925,384,158,160). The graph question remains open. An order-35 local matrix and an individual order-75 link both exist. This note proves that the links cannot be assembled when each group is split into two packets and the contributions of different external packets are orthogonal, as they are in the 153 and 736 constructions. It says nothing against cancellation between distinct links or a single packet per group.

## Why these numbers

Suppose the closed matrix has clique sites of size $q^2$, with $pq$ neighbors per other site. Write $v$ for the number of sites, and require $M^2=d^2I+\mu J$. The site quotient gives $d=q(q-p)$. Taking the trace on differences within sites gives
\[
 (v-1)pq(q^2-pq)=(q^2-1)d^2.
\]
One distinguished site and $q+1$ groups of equal size would therefore give $(q-1)(q-p)/p$ sites per group. At $q=5,p=2$ this is six, $v=37$ and $d=15$. We need $M^2=225I+160J$.

Use the distinguished 25-clique $Q$ and the six affine coordinates of the plane of order five as in the main construction. Each of the six groups has 30 cells of size five. In one group together with $Q$, split $Q$ into its five coordinate fibers. On the resulting 35 cells use the matrix $T$ from [check_blocks.py](check_blocks.py), replacing ones by complete blocks and zeros by empty blocks. It has $T^2=9I+8J$, seven diagonal $J_5$ blocks, and degree two in every other block. Use its first diagonal block for $Q$.

Between different groups use degree two in every $5\times5$ block. The desired identity on the space of functions constant on ordinary cells, with arbitrary values on $Q$, is automatic. To check this, replace external blocks by $(2/5)J_5$ and call the result $M_0$. On a group and $Q$, the local contribution to a row inner product is 85 for the same cell and 40 for different cells. For two distinct points of $Q$ the total is $25+(85-25)+5(40-25)=160$, and a diagonal entry of the square there is $25+6(85-25)=385$. A point in $Q$ and an ordinary point give $40+5\cdot60(2/5)=160$. In one ordinary group add $5\cdot150(2/5)^2=120$ to the local product. Between groups obtain $4+2\cdot75(2/5)+4\cdot150(2/5)^2=160$. Hence
\[
 M_0^2=225P+160J,
\]
where $P$ projects onto this space. The centered external matrices kill that space. Their sum, placed in the corresponding blocks of a symmetric matrix, must therefore square to $225(I-P)$.

## The extra hypothesis

In each group form two packets of 15 cells each. For packets in distinct groups require a binary $75\times75$ matrix $L$ with row and column sums two in each cell pair. Its centered version is $U=L-(2/5)J$, used transposed in reverse. At each packet the ranges of the ten incident centered matrices, oriented with that packet on the row side, must be mutually orthogonal. This is the extra hypothesis. It is equivalent to requiring the product along each two-link path with distinct endpoints to vanish on its own.

The diagonal square identity at each packet says $\sum UU^T=225(I-P_{\rm cells})$. Orthogonality forces each nonzero singular value of $U$ to be 15. As its squared Frobenius norm is 1,350, it has rank six. The example in [check_blocks.py](check_blocks.py) passes these individual tests.

## Classifying the cell profiles

Take a singular value decomposition $U=15VW^T$ with six orthonormal columns in each factor. Write $X=15V,Y=15W$. Both sets of 75 row vectors are tight with frame operator $225I_6$, and sum to zero in each cell. Each has squared norm 18, since $XX^T=LL^T-12J$ and similarly for the columns. Cross inner products $XY^T=15L-6J$ take values 9 and $-6$.

For a cell of five vectors on one side define its profile as the ten pairwise intersection sizes in the uncentered matrix, ordered lexicographically on the unordered pairs of $0,\ldots,4$. Each opposite vertex chooses a pair of members of the cell. Hence the profile counts the occurrences of each pair. Each entry lies between 0 and 30 inclusive, since two members can share **both** neighbors in a cell. Each weighted degree is 30. We keep possible twins.

The computational argument in [check.py](check.py) uses exact arithmetic. The following describes what it enumerates and why it suffices. The anchor is a cell on either side.

1. Enumerate weighted graphs on five points with all degrees 30, up to permutation. Sort the weights at the first vertex, choose two remaining weights at the second, and solve the remaining triangle by its degrees. This gives 6,037 profiles. In lexicographic pair order the profile Gram matrix has diagonal 18 and off-diagonal values given by the profile minus 12. When an entry is 30 the profile is a double point and a triangle, called T below. For all other profiles the first four vectors are independent, checked by exact positive pivots.
2. Project each opposite vertex onto the span of the anchor. Its type is an edge $e$ of the profile, and its four inner products are $w_e=15\mathbf1_e-6\mathbf1$ restricted to the first four coordinates. If the first four Gram matrix is $G$, the projected inner product is $P_{ef}=w_e^TG^{-1}w_f$. Put $R_e=18-P_{ee}$. A type of positive multiplicity requires $R_e\ge0$. The remaining vectors are in a plane. For two residuals of types $e,f$ their squared parallelogram area must be
\[
 R_e R_f-(k-P_{ef})^2,\qquad k\in\{-12,\ldots,18\}.
\]
The residual Gram matrix is rational, and all nonzero squared areas have the same rational square class. Indeed, the coordinates of all vectors in any residual basis of two vectors are rational by Gram inversion. The residuals span the plane by tightness. Each nonzero residual must make positive area with some other residual. Test these conditions, comparing square classes by a perfect-square test on products after clearing a common denominator. The surviving profiles, up to permutation, are

| Name | Ten weights |
|---|---|
| A | 0 0 15 15 15 0 15 15 0 0 |
| B | 0 10 10 10 10 10 10 5 5 5 |
| C | 3 3 12 12 15 6 6 6 6 6 |
| D | 5 5 5 15 10 10 5 10 5 5 |
| T | 0 0 0 30 15 15 0 15 0 0 |

3. An opposite cell specifies a degree-two multigraph on the five anchor points, a cycle or a triangle with a doubled edge on the other two points. There are 22 choices. Order its five vertices by the chosen pairs and try every permutation of its profile. Subtract their projected Gram matrix and require a positive semidefinite remainder of rank at most two. In particular A or B forces every opposite cell to have profile C.
4. To treat C and D, fix one residual of nonzero norm squared $R_r$. For each type $i$ and prospective inner product $k$ with the fixed vector, form $x=k-P_{ir}$ and $z=\pm\sqrt{(R_iR_r-x^2)/s}$, where the only surviving square class $s$ is 2 for C and 35 for D. Take just the rational solutions, using a common denominator. The residual dot product is $(xx'+szz')/R_r$. Full vectors on the same side are either identical or have inner product at most 11. Indeed, if distinct, some vector on the other side separates them by 15, so their squared distance is at least $225/18$ by Cauchy–Schwarz. Keep distinct vector pairs with integral inner product from $-12$ through 11. Enumerate all maximal cliques of these options containing the fixed vector and all ten types. Any feasible support lies inside one of these cliques. D gives none and C gives four.
5. If neither C nor D occurs then only T can occur by step 3. In that case the two equal rows of each cell must connect to the two equal columns of every opposite cell. The local block has a unique complete 2-by-2 component and a six-cycle. Thus the distinguished 30 rows have all neighbors in the 30 distinguished columns, and vice versa. This gives a singular value 30 on differences from the mean, impossible.

## What every surviving link must look like

The following description is up to transposition and arbitrary permutations on the two sides. The cell partitions are still to be imposed.

* On side X take the 15 types $(p,j)$, $0\le p<5$, $0\le j<3$, each five times.
* On side Y take each pair of the five $p$ symbols three times if it contains 0 and six times otherwise. Also take each of three colors nine times.
* An X type sees a pair when the pair contains $p$. It sees a color $i$ when exactly one of $p=0$ and $i=j$ holds.

To certify this independently of guessing the model, use each of the four maximal cliques above. Its 13-by-13 Gram matrix $B$ agrees with the Y template above after a permutation, which the program finds and directly verifies. Choose six basis indices $I$, write $Q=B_{I,*}$, and let $A_6=B_{I,I}$. Tightness implies
\[
 Q\,\operatorname{diag}(m)\,Q^T=225 A_6 .
\]
The program checks full column rank of the coefficient matrix for these 13 multiplicities and verifies that the template multiplicities solve it. This includes zero as a possible multiplicity a priori. To recover X, enumerate the $2^6$ possible vectors of cross inner products with the basis, test norm 18 by $A_6^{-1}$, and require inner products from $\{-6,9\}$ with all of Y. Exactly the stated 15 types survive. For their cross matrix $F=15L_{\rm types}-6J$, the equation $F^T\operatorname{diag}(m')F=225B$ again has full column rank and forces all multiplicities to be five.

## Packing at a packet

Every X cell contains one of each $p$, by the degree-two requirement against every Y pair. The cell has one marked vertex $p=0$. Write $s_p=-1$ there and $+1$ elsewhere. Against the three Y colors, degree two says that the three ordinary color counts after subtracting the single marked color indicator must be $(1,1,1)$. Thus exactly two ordinary vertices share the marked color and the other two have the two remaining colors. The centered inner product between two X vertices is
\[
 15[p=p']-3+3s_p s_{p'}(3[j=j']-1).
\]
Inside a cell this yields one of the 30 permutations of C after adding 12. The marked vertex is recognized by weights $3,3,12,12$. Every Y-side centered inner product is $-12\bmod 5$ directly from the model, even for equal vectors.

At a packet let $r$ of its ten links use the X side. For two vertices in one cell, the sum of the ten centered inner products is $-45$ by the required square. Thus the $r$ C profiles sum to zero modulo five. For $1\le r\le6$ enumerate unordered lists with repetitions of the 30 profiles by matching half-sums mod five. The counts for $r=1,\ldots,6$ are $0,0,10,0,90,500$.

The five $p$ classes on each X side give all their contrasts in that link's range, by testing against Y pairs. Thus two X links have orthogonal contrasts and each pair of marked classes meets in exactly $15^2/75=3$ vertices. At $r=3$ the surviving cell patterns never have a collision of marks. At $r=5$ every cell has at least six pairs of coinciding marks, for at least 90 in total, whereas $3\binom52=30$ are required.

At $r=6$ there are ten patterns up to cell permutation and link permutation. For each pattern fix the three colors independently in each X link so that the marked color is 0 and the singletons are in index order. Represent any vertex by a word in six signed ternary symbols $(s_i,j_i)$. For any two vertices in the packet their ten centered products sum to a multiple of five, whether in the same cell, in different cells or equal. Using the X formula and the four Y contributions, this requires
\[
 \sum_{i=1}^6 s_i s_i'(3[j_i=j_i']-1)\equiv 2\pmod5 .
\]
Test all $6^6$ words against the five fixed words. For each surviving word concatenate the six signed vectors $s_i e_{j_i}$ with $e_0=(1,0)$, $e_1=(-1,1)$, $e_2=(0,-1)$, followed by the six mark contrasts $5[s_i=-1]-1$. These 18 coordinates lie in the corresponding link ranges by the X formula. Their summed outer products on the 75 vertices must have six blocks $25\left(\begin{smallmatrix}2&-1\\-1&2\end{smallmatrix}\right)$ and a block $300I_6$, with zeros elsewhere. This follows within each link from the 15 equal type multiplicities, and across links by orthogonality. Even arbitrary rational word multiplicities cannot meet these equations. The augmented rank exceeds the coefficient rank by one in all ten cases, checked over the rationals.

It follows that $r=0$ or $r\ge7$ at every packet. Two packets with $r=0$ cannot be external to one another. At most two can have $r=0$, whereas the other ten would require at least 70 X sides. There are only 60 packet pairs, each with one X side. This proves the exclusion.

Run `python check_blocks.py` and `python check.py` in this directory with Python 3.10+, NumPy, SymPy and NetworkX. The latter prints the exact ranks and profile counts in [checks.txt](checks.txt). No SAT or numerical infeasibility verdict is used.
