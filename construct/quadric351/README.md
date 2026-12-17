# Strongly regular graphs on 351 vertices from an elliptic quadric

**Parameters (351,110,37,33) and (351,240,162,168).** The [proof](quadric351.pdf) constructs the graphs by hand and proves a lower bound of **more than 2.37 × 10¹⁰² isomorphism classes** at each of these two complementary parameter sets. None of these examples is vertex-transitive. The [packet lemma](mechanism.md) explains how the same calculation leads to the earlier 153, 736 and 1225 constructions.

[Brouwer’s table](https://aeb.win.tue.nl/graphs/srg/srgtab351-400.html) displayed a question mark for this row on 17 December 2026. The campaign ledger of 15 December also retained the row. A search for the parameter sets found no prior construction. Priority remains subject to other work that may be unpublished or unindexed. In particular this result concerns degree 110, distinct from the other parameter sets on 351 vertices.

## Examples

| Graph | Complement | Full automorphism group |
|---|---|---|
| [Base](srg351_110_37_33.g6) | [Base complement](srg351_240_162_168.g6) | Cyclic of order 3 |
| [Twist](srg351_110_37_33_twist.g6) | [Twist complement](srg351_240_162_168_twist.g6) | Trivial |

Each graph6 file contains one graph. In zero-based order, vertices 0 through 80 are the core in lexicographic order on the four-dimensional ternary space. The remaining 270 vertices consist of 15 packets of 18, each split into two directions, three levels per direction and three vertices per level. The within-cell coordinate varies fastest. The base graph uses the 30 lexicographically ordered nonisotropic normals with first nonzero entry 1. The twist interchanges the two nonzero labels at the first packet of the first triple only. Equivalently, interchange those labels in both other packets of that triple.

## Verification

The following checks require only Python 3 and the two scripts. Run them from this directory with assertions enabled.

```sh
python -S verify.py
python -S distinguish.py
```

The [standalone verifier](verify.py) reads the graph6 bytes, counts common neighbors by bit intersections on all 61,425 unordered pairs per graph, and compares each complement bit for bit. See [checks.txt](checks.txt). The [group certificate](distinguish.py) colors edges by the sorted degrees within their common-neighbor subgraph, colors vertices by incident edge colors, and refines by neighbor colors. Every step respects automorphisms. In the base graph the color class of vertex 81 has size three, and singling out 81 makes every color class a singleton. Thus the stabilizer is trivial. The script verifies a cyclic shift of order three. In the twisted graph the partition is already discrete. See [groups.txt](groups.txt).

With NumPy installed, run the following commands to regenerate the four graph6 files and audit the family. The builder overwrites those files deterministically.

```sh
python build.py
python audit_family.py
```

The [builder](build.py) checks the full integer adjacency identity. The [family audit](audit_family.py) checks the finite counts behind the multiplicity argument and recovers the input choices from the two examples and ten extra instances. See [family.txt](family.txt). The general proof is in the PDF. To generate further graphs, call `build.graph(seed=1234)` or edit the tuple returned by `build.parameters()` and pass it to `build.graph(choices=...)`. The tuple contains the direction order, cell permutations, packet signs, row orders and label permutations in that order. Sampling does not guarantee pairwise nonisomorphism.

The optional `python symmetry.py` reads the files with NetworkX and checks both automorphism group orders with igraph's Bliss implementation. See [symmetry.txt](symmetry.txt). Use `sha256sum -c SHA256SUMS` to check the archive contents. The PDF source is [quadric351.tex](quadric351.tex).
