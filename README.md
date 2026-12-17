# Strongly regular graphs with parameters (153,56,19,21), (351,110,37,33), (736,195,50,52) and (1225,264,63,55) from labeled packets

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25362297.svg)](https://doi.org/10.5281/zenodo.25362297)

Graphs, code and a preprint ([`note/packets.pdf`](note/packets.pdf)) by Dylan Plummer. Version 1.0, 17 December 2026. Archived at [doi:10.5281/zenodo.25362297](https://doi.org/10.5281/zenodo.25362297).

## Results

Four parameter sets that Brouwer's table listed as open ("?") when checked on 17 December 2026:

| parameters | complement | comment in the table | construction |
|---|---|---|---|
| srg(153,56,19,21) | srg(153,96,60,60) | pg(8,6,3)? | clique core, q = 3, pairs of packets |
| srg(351,110,37,33) | srg(351,240,162,168) | — | Brouwer–Haemers core, triples of packets |
| srg(736,195,50,52) | srg(736,540,396,396) | pg(15,12,4)? | clique core, q = 4, pairs of packets |
| srg(1225,264,63,55) | srg(1225,960,750,760) | pg(24,10,5)? | clique core, q = 5, triples of packets |

- **One mechanism (packet lemma, Lemma 2.1).**
  - Outside a core, the vertices form cells of q vertices, and the cells form packets.
  - Packets in a common block of a group divisible design are joined by matching labels, read off a generalized Hadamard matrix.
  - On functions that vanish on the core and sum to zero on each cell, I + A then has only the eigenvalues m(d−1) and −m. Only a quotient check remains.
- **Clique cores (Theorem 1.1 / 3.3).** Take q a prime power and t = q − 1 = τ(d − 1). The input is:
  - a generalized quadrangle of order (t, τ), or any strongly regular graph with its parameters, together with a line;
  - a GH(q, τ);
  - a group divisible design with q + 1 groups of t packets and blocks of size d.

  These give srg(q²(1+(q+1)tτ), q²−1+q(q+1)tτ, μ−2+q(t−τ), μ) with μ = q(1+qτ). The core Q = AG(2,q) together with each group is the quadrangle blown up by q-cliques.
  - d = 2: all consecutive prime powers q, q−1. This gives 153, 736, 2425, 28288, …
  - d = 3, q = 5 with the Hermitian quadrangle H(3,4): 1225.
- **Quadric core (Theorem 1.2 / 5.2).** For 351, the core is the Brouwer–Haemers graph on F₃⁴, with cells over the 90 hyperplanes with nonisotropic normals.
- **Structure.**
  - None of the explicit graphs on 153, 736 or 1225 vertices is the point graph of a partial geometry.
  - At 153 and 736 the edges between groups lie in no q²-clique. At 1225, H(3,4) has no spread.
  - The core, cells and packets are recoverable at 153, 736 and 351.
  - The graphs on 351 vertices are not vertex-transitive.
- **Counting.**
  - Exactly 722,215,156,269,312 classes at 153 for one fixed indexing.
  - More than 4.24·10³³ classes at 153, 2.37·10¹⁰² at 351, and 1.62·10¹⁹⁸ at 736.
  - At least 2 classes at 1225.

## Credit

- The construction on 736 vertices was found by GPT 6.3 Astra (OpenAI).
- The construction on 153 vertices was found independently by GPT 6.3 Astra and by Claude Opus 5.5 (Anthropic).
- GPT 6.3 Astra found the rest of the original constructions: the generalization to consecutive prime powers with the explicit GH matrices, the graphs on 1225 and 351 vertices, the packet lemma, the order-153 classification, the order-351 bound and the analysis at 925.
- Claude Opus 5.5 found the description through generalized quadrangles (Theorem 1.1), the general spread criterion and the collineation bound. It also carried out the independent audit, wrote `verify/` and the figures, and drafted the note.
- The author has verified every proof and every computational claim.

## Layout

- `note/`: the preprint (`packets.tex`, `packets.pdf`). `figures/make_fig2.py` draws Figure 1 (the packet mechanism, from the 351 construction) and `figures/make_fig.py` draws Figure 2 (the coordinate model, from the actual 153-vertex graph).
- `graphs/`: eighteen headerless graph6 files, two graphs each for 153, 351, 736 and 1225, one for 2425, and all complements, named by parameters.
  - The `_twist` graphs differ from the first ones in one label permutation.
  - Automorphism group orders are 3/1 (153), 3/1 (351), 4/1 (736) and 5/1 (1225).
  - The vertex orders are described in the note (Section 3.2) and in the packages in `construct/`.
- `construct/`: the four original construction packages, unchanged, each with its own proof, programs, recorded outputs and `SHA256SUMS`.
  - `first736/`: the construction at q = 4.
  - `packet/`: consecutive prime powers, 153 and 2425. Also contains the order-153 classification (`indexed153.py`) and the conditional exclusion at 925 (`bridge925/`).
  - `triples1225/`: triples of packets at 1225.
  - `quadric351/`: the quadric core at 351.
- `verify/`: independent checks, written from the text of the note without code from `construct/`.
  - `construction.py`, `rebuild.py`: the coordinate model. Rebuilds the ten files of orders 153, 736 and 2425 bit for bit.
  - `gq_family.py`: Construction 3.2 on W(2), W(3), Q(4,3), H(3,4) and grids, with random packet partitions, random designs (found by exact cover) and random labels. Also confirms that H(3,4) has no spread and samples random members of order 1225.
  - `quadric351.py`: Section 5 with all free choices randomized. Covers Lemma 5.1, Theorem 5.2, the marked triangles of Proposition 6.5, and random members.
  - `files.py`: parameters, complements and automorphism group orders of all eighteen files.
  - `gh_formula.py`: Proposition 4.1 for q ≤ 32, with its own finite-field arithmetic.
  - `cliques.py`, `rigidity153.py`, `family153.py`, `random_members.py`: Theorem 6.2, Lemma 7.2, Theorem 7.3 on a 7776-member subfamily (2,754 bliss classes = 2,754 translation orbits), and random members.
  - `bounds.py`: all parameter identities, counts and bounds in exact arithmetic.
  - The `*.out` files are recorded outputs.
- `verify_all.sh`: checksums, the four original verifiers against their recorded outputs, then `verify/`. It takes about 10 minutes; `FULL=1` adds the larger runs.

Requirements: Python 3.10+ with numpy and python-igraph (bliss) for `verify/`. The original verifiers need only the standard library. Run as `PY=/path/to/python ./verify_all.sh`.

## License

CC BY 4.0 (see `LICENSE` and `LICENSE-CC-BY-4.0.txt`).
