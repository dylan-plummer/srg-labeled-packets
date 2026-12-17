# Two nonisomorphic strongly regular graphs on 1225 vertices

The [three-page proof](triples.pdf) constructs graphs with parameters **(1225,264,63,55)** and proves that none in this construction can be a point graph of a partial geometry pg(24,10,5). Existence of such a geometry remains a separate question. The complementary parameters are **(1225,960,750,760)**. [Brouwer's table](https://aeb.win.tue.nl/graphs/srg/srgtab1201-1250.html) marked the row with a question mark when checked on 17 December 2026. The campaign ledger of 15 December also retained the row. A search by parameters turned up no prior realization. This is a statement of the checks made, not a guarantee about unpublished results.

The step beyond the earlier constructions on 153 and 736 vertices is to match labels around **triples of packets**. Two packets from different groups have a unique third packet that gives ten common neighbors to an adjacent pair and zero to a nonadjacent pair. Every other packet outside their two groups contributes exactly two. This realizes the coefficient 10 of the closed adjacency matrix in its square. The triple schedule uses a Steiner triple system of order 13. The only local graph needed is the Hermitian quadrangle on 45 points with one chosen line.

| Graph6 file | Automorphism group | Number of distinct edge colors |
|---|---|---:|
| [Base](srg1225_264_63_55.g6) | Cyclic of order 5 | 30,423 |
| [Twist](srg1225_264_63_55_twist.g6) | Trivial | 113,376 |

The edge color is the degree multiset in the subgraph on the common neighbors of the two endpoints. Their different numbers prove nonisomorphism. [Base complement](srg1225_960_750_760.g6) and [twist complement](srg1225_960_750_760_twist.g6) have the same respective groups. All four graph6 files contain one graph each, in the same vertex order.

## Reproduce

Run the following in this directory. Python 3.12 was used. Keep assertions enabled.

```sh
python -S verify.py
python -S distinguish.py
```

Both programs use only the standard library. The first decodes the files independently of the construction, tests degrees and common-neighbor counts on every pair, and compares complements. The second gives exact certificates of the two group orders using invariant color classes, individualization and an explicit generator. See [checks.txt](checks.txt) and [groups.txt](groups.txt).

To regenerate the graph6 files use `python build.py` with NumPy. This overwrites the four graph files deterministically. The builder also tests the integer adjacency equation for both examples. The optional `python symmetry.py` uses NetworkX for a second readback and igraph's Bliss implementation to check both group orders. See [symmetry.txt](symmetry.txt). Run `sha256sum -c SHA256SUMS` to check file integrity.

## Vertex order

The first 25 vertices, numbered from zero, are the points of the shared clique in lexicographic order on the affine plane over the field of five elements. The six groups follow, first the directions indexed by 0 through 4 and then infinity. Each has four packets of 50 vertices, each packet has ten cells of five vertices, and the cell coordinate runs fastest. The twist interchanges labels 0 and 1 at a single packet in one triple. All orderings are explicit in [build.py](build.py).
