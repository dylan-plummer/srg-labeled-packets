# Strongly regular graphs with parameters (736,195,50,52)

[The four-page proof](construction.pdf) is self-contained. Pages 1–2 prove existence without a search. Pages 3–4 prove that the construction is nongeometric and gives more than 3.57 × 10^72 pairwise nonisomorphic graphs. The latter bound only varies the 90 permutations between packets. The proof source is [construction.tex](construction.tex).

[Brouwer's table for orders 701–750](https://aeb.win.tue.nl/graphs/srg/srgtab701-750.html) lists this parameter set with a question mark as of 17 December 2026. The associated partial geometry pg(15,12,4) remains a separate question.

## Graphs

Each file contains one uncompressed graph6 line without a header. The second graph changes only one matching of four labels, applying the cycle (0 1 2) from packet (0,0) to packet (1,0). The degree-540 graphs are the respective complements, with parameters (736,540,396,396).

| Representative | Degree 195 | Degree 540 | Edges lying in exactly 300 four-cliques at degree 195 | Automorphism group order |
|---|---|---|---:|---:|
| Identity | [Graph](srg736_195_50_52.g6) | [Complement](srg736_540_396_396.g6) | 2,428 | 4 |
| One change | [Graph](twist_195.g6) | [Complement](twist_540.g6) | 2,363 | 1 |

The four-clique statistic distinguishes the graphs directly. The optional group computations use Bliss through python-igraph. On the first graph the four automorphisms add a fixed symbol to every ordinary last coordinate by XOR and fix the distinguished site pointwise.

## Independent verification

Run the following in the extracted directory using Python 3.10 or later. Only the standard library is needed for verification.

```sh
python verify.py
```

[verify.py](verify.py) decodes the graph6 files directly, checks complementation, degrees, symmetry, and all 270,480 unordered vertex pairs in each graph. It verifies the differences of the matrix in [gh.txt](gh.txt) in both directions and tests all labelled adjacencies against the affine-plane construction. It also enumerates the 16-cliques of each degree-195 graph, checks that exactly the cross-group edges are uncovered, and computes the four-clique statistic. The final arithmetic check evaluates the family bound proved on page 4. [checks.txt](checks.txt) records the output.

Each example has 196 cliques of size 16 and exactly 51,840 edges in none of them. Each degree-195 graph has 71,760 edges with 50 common neighbors each and 198,720 nonedges with 52 each.

## Regeneration

Run these commands in a copy to regenerate the matrix and overwrite the four graph files. The graph builder uses NumPy and NetworkX. It checks the adjacency identities using integer matrix products. The optional last command requires python-igraph and produces the results in [symmetry.txt](symmetry.txt).

```sh
python gh.py
python graph.py
python verify.py
python symmetry.py
```

[gh.py](gh.py) starts with a normalized real Paley matrix of order 12. It finds a second normalized sign matrix for which both the second matrix and the entrywise product are Hadamard. The two sign bits then give the displayed generalized Hadamard matrix over the Klein four-group. The supplied matrix suffices to use the construction.

[graph.py](graph.py) encodes ordinary vertices as `16*(9*g+3*t+j)+4*a+b` with site coordinates `(j,t)` and the distinguished vertices as `720+4*c+d`. The builder encodes the affine direction by the discrete logarithm of a nonzero site difference modulo four in F9 with generator 1+i and i² = −1. The independent verifier uses collinearity over F3 directly.

To choose other permutations, use a dictionary keyed by `(g,t,h,u)` with `g<h`. Each value lists the four images of 0,1,2,3. Omitted pairs use the identity.

```python
from graph import graph, save

A = graph(matchings={(0,0,1,0): (1,2,0,3), (1,2,4,1): (0,1,3,2)})
save(A, 195, 50, 52, 'another.g6')
```

[SHA256SUMS](SHA256SUMS) covers the distributed proof, code, data and logs. Run `sha256sum -c SHA256SUMS` in the extracted directory to check them.
