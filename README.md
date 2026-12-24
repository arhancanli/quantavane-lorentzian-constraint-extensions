# Self-adjoint extensions of the Lorentzian Hamiltonian constraint of loop quantum gravity

**Arhan Canli** (Quantavane). Preprint, version 1.0, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

In 1996 Thomas Thiemann constructed a symmetric Hamiltonian constraint T[N] − H^E[N] for loop quantum gravity ([gr-qc/9606090](https://arxiv.org/abs/gr-qc/9606090)), with a Lorentzian part T and a Euclidean part H^E. Thiemann proved that H^E has self-adjoint extensions, and noted in 1996 (p. 19) and again in the review of 2001 ([gr-qc/0110034](https://arxiv.org/abs/gr-qc/0110034), p. 176) that this argument does not reach the sum of the two parts. This paper shows that the full constraint has self-adjoint extensions. Whether there is only one stays open.

## Results
- **Theorem 1.** For all real lapse functions N, M and real numbers b, c the operator b T[N] + c H^E[M] commutes with one antiunitary involution. So T[N] − H^E[N] has self-adjoint extensions.
- **Theorem 2.** The extensions can be chosen for all lapse functions at once, with commuting unitary groups: U(N)U(M) = U(N+M). In gr-qc/9606090 this is supposed before formula (3.8).
- **Theorem 3.** For a different operator T' the extension is unique: T'[N] − H^E[N] is essentially self-adjoint for every real lapse function. In T' the volume inside T is replaced by a function of Q and the spins that equals the original volume unless the vertex is nearly degenerate (a vertex of valence three with large spins always is, so there the changed volume is never the original one), and the projections of the construction are placed outside. H^E is unchanged.

Two specifications of the construction are used: every pair of edges at a vertex has one fixed arc, and triples of edges with linearly dependent tangents are left out.

## The idea
1. Reverse the orientation of the edges at a vertex. The volume does not change. H^E contains the orientation once and changes its sign. The extrinsic curvature K, a commutator of the volume and H^E, changes its sign. T contains the orientation once and K twice, so it changes its sign too.
2. Complex conjugation also changes the sign of both parts. The product of the two operations commutes with both.
3. No reflection of space is needed. The operators act at each vertex separately, so it is enough to reflect the edges in a small ball around each vertex and to pair each graph with its mirror graphs.
4. The volume is a square root, and the slope of a square root is infinite at zero. This spoils the count of powers of the spins at nearly degenerate vertices. If the root is made smooth there, the count of 1996 is true, and T' grows at most like the square root of the spins.

## Limits
- We do not know whether T − H^E with the original volume has one or many self-adjoint extensions. Theorem 3 is about another operator.
- The extensions of Theorem 2 are one possible choice. They depend on the choice of mirror graphs and are not shown to be covariant under diffeomorphisms.
- The changed volume brings new free choices: two parameters and one function.
- The lapse is a function on space. In loop quantum cosmology, with a multiple of the volume as lapse and the same Lorentzian term, the extension is known to be not unique ([arXiv:1906.05315](https://arxiv.org/abs/1906.05315)).
- The constraint is not solved. The groups commute because each operator acts at its own vertex. This does not reproduce the classical constraint algebra.

## Earlier work
The operators, von Neumann's theorem as the tool, the conjugation for H^E and the open question are due to Thiemann. Zhang, Lewandowski and Ma ([arXiv:1805.08644](https://arxiv.org/abs/1805.08644)) proved essential self-adjointness for an operator with both parts, without volume, at vertices of valence two. The Euclidean part and the constraint with a curvature operator are treated in [our earlier paper](https://github.com/arhancanli/quantavane-euclidean-constraint-self-adjoint). We have not found an earlier proof for the sum T − H^E; the search and its gaps are described in Section 1.5 of the paper.

## What a reader should check
The proofs are by hand and are given in full. The parts to read with most care are Lemma 5 (the sign changes, with fixed arcs), Lemma 6 (mirror graphs with analytic edges), the arrangement in cubes after it, the tensor product in the proof of Theorem 2, and the orders in Section 5.3.

## Program
No proof depends on a program. `programs/check_conjugation.py` (Python 3.9 or newer with numpy and scipy, about ten seconds) builds the operators at one vertex of valence three and checks the signs. It has three controls, wrong statements that it has to reject. It ends with the line `RESULT ALL CHECKS PASSED`, or with an exit code different from zero.

## Versions
- Correction, 24 December 2026 (version 1.1 of the paper follows): correction of the description of Theorem 3. At a vertex of valence three with large spins the changed volume is never the original one, because three spins that add up to zero span a flat triangle. Version 1.0 suggested that it differs only in exceptional shapes; that holds for valence four and more. The theorems and the proofs are unchanged.
- **1.0** (24 December 2026): first version.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the program, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Program: MIT (`LICENSE-CODE`).
