# Self-adjoint extensions of the Lorentzian Hamiltonian constraint of loop quantum gravity, and its size at vertices of valence three

**Arhan Canli** (Quantavane). Preprint, version 2.0, 25 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

In 1996 Thomas Thiemann constructed a symmetric Hamiltonian constraint T[N] − H^E[N] for loop quantum gravity ([gr-qc/9606090](https://arxiv.org/abs/gr-qc/9606090)), with a Lorentzian part T and a Euclidean part H^E. Thiemann proved that H^E has self-adjoint extensions, and noted in 1996 (p. 19) and again in the review of 2001 ([gr-qc/0110034](https://arxiv.org/abs/gr-qc/0110034), p. 176) that this argument does not reach the sum of the two parts. This paper shows that the full constraint has self-adjoint extensions. Whether there is only one stays open. Version 2.0 adds a bound on the size of T at vertices of valence three, with the volume of 1996, and two consequences.

## Results
- **Theorem 1.** For all real lapse functions N, M and real numbers b, c the operator b T[N] + c H^E[M] commutes with one antiunitary involution. So T[N] − H^E[N] has self-adjoint extensions.
- **Theorem 2.** The extensions can be chosen for all lapse functions at once, with commuting unitary groups: U(N)U(M) = U(N+M). In gr-qc/9606090 this is supposed before formula (3.8).
- **Theorem 3.** For a different operator T' the extension is unique: T'[N] − H^E[N] is essentially self-adjoint for every real lapse function. In T' the volume inside T is replaced by a function of Q and the spins that equals the original volume unless the vertex is nearly degenerate, and the projections of the construction are placed outside. H^E is unchanged. (At valence three with large spins this changed volume is never the original one. Section 6 of the paper has a changed volume that is adapted to valence three.)
- **Theorem 4.** Vertices of valence three, original volume. The spins j1, j2, j3 are the sides of a triangle. Let s be their sum and d the smallest of j1+j2−j3, j2+j3−j1, j3+j1−j2.
  - (a) On states with these spins the operator of the vertex in T has norm at most C (j1 j2 j3)^(3/4) (1+d)^(−9/4). So T is bounded on triangles of any fixed shape with d > 0, and it can be large only on thin triangles.
  - (b) If all vertices have valence at most three, the operator with (1+s)^(−k) on both sides of T − H^E at each vertex is essentially self-adjoint for k ≥ 5/8. This is another operator: its lapse depends on the state.
  - (c) If all vertices have valence at most three, (T[N] − H^E[N])*ψ = ±iψ and ψ is not zero, then ψ has parts on thin triangles, d ≤ A s^(5/9), at arbitrarily large spins, for every A > 0.

Two specifications of the construction are used: every pair of edges at a vertex has one fixed arc, and triples of edges with linearly dependent tangents are left out.

## The idea
1. Reverse the orientation of the edges at a vertex. The volume does not change. H^E contains the orientation once and changes its sign. The extrinsic curvature K, a commutator of the volume and H^E, changes its sign. T contains the orientation once and K twice, so it changes its sign too.
2. Complex conjugation also changes the sign of both parts. The product of the two operations commutes with both.
3. No reflection of space is needed. The operators act at each vertex separately, so it is enough to reflect the edges in a small ball around each vertex and to pair each graph with its mirror graphs.
4. The volume is a square root, and the slope of a square root is infinite at zero. This spoils the count of powers of the spins at nearly degenerate vertices. If the root is made smooth there, the count of 1996 is true, and T' grows at most like the square root of the spins.
5. Valence three: on a triangle of fixed shape the volume and H^E are, up to smaller terms, functions of one matrix, T is antisymmetric in the three edges, and the remaining part of order s cancels. So T is bounded there. For d of order one the antisymmetry gives at most s^(9/4). In between the matrix elements are, up to a power, analytic functions of d^(−1/2) and of the square roots of two ratios, and this fixes the powers.

## Limits
- We do not know whether T − H^E with the original volume has one or many self-adjoint extensions, also not for graphs whose vertices have valence at most three. Theorems 3 and 4(b) are about other operators, and 4(c) is a necessary condition for a second extension, not a construction of one.
- Theorem 4(a) is an upper bound. No lower bound is proved at valence three, and the constant is not computed. At valence four and more Theorem 4 says nothing; there T has size at least j^(5/2) on some states (earlier paper).
- The extensions of Theorem 2 are one possible choice. They depend on the choice of mirror graphs and are not shown to be covariant under diffeomorphisms.
- The changed volume brings new free choices: two parameters and one function.
- In loop quantum cosmology, with a multiple of the volume as lapse and the same Lorentzian term, the extension is known to be not unique ([arXiv:1906.05315](https://arxiv.org/abs/1906.05315)).
- We do not solve the constraint. The groups commute because each operator acts at its own vertex. This does not reproduce the classical constraint algebra.

## Earlier work
The operators, von Neumann's theorem as the tool, the conjugation for H^E and the open question are due to Thiemann. Alesci, Liegener and Zipfel ([arXiv:1306.0861](https://arxiv.org/abs/1306.0861)) computed the matrix elements of the Lorentzian part at vertices of valence three in terms of the matrix elements of the volume. The matrix of Q at valence three was found by De Pietri ([gr-qc/9701041](https://arxiv.org/abs/gr-qc/9701041)), according to Brunnemann and Thiemann ([gr-qc/0405060](https://arxiv.org/abs/gr-qc/0405060)), who gave a formula of this kind for all valences. Zhang, Lewandowski and Ma ([arXiv:1805.08644](https://arxiv.org/abs/1805.08644)) proved essential self-adjointness for an operator with both parts, without volume, at vertices of valence two. The Euclidean part and the constraint with a curvature operator are treated in [our earlier paper](https://github.com/arhancanli/quantavane-euclidean-constraint-self-adjoint). We have not found an earlier proof for the sum T − H^E, nor an earlier bound for T; the search and its gaps are described in Section 1.5 of the paper.

## What a reader should check
The proofs are by hand and are given in full. The parts to read with most care are Lemma 6 (the sign changes, with fixed arcs), Lemma 7 (mirror graphs with analytic edges), the arrangement in cubes after it, the tensor product in the proof of Theorem 2, the orders in Section 5.3, and in Section 6 the proof that T is bounded on triangles that are not thin (steps (iii) to (v)) and Steps 2 and 4 of the proof of the bound.

## Programs
No proof depends on a program. Python 3.9 or newer with numpy and scipy.
- `programs/check_conjugation.py` builds the operators at one vertex of valence three with the smallest spins and checks the signs, with three controls that it has to reject.
- `programs/check_valence_three.py` computes the size of T at one vertex of valence three for given spins, up to 40960, and compares its growth with the powers in Theorem 4(a), with two controls (one to two minutes). At small spins the exponent for d = 0 is still far from 9/4; the program extrapolates it.

Each ends with the line `RESULT ALL CHECKS PASSED`, or with an exit code different from zero.

## Changes since version 1.1
- Added: Theorem 4, Section 6 (vertices of valence three) with complete proofs, the second program, and references to earlier work at valence three.
- Title and abstract were adjusted.
- Theorems 1, 2 and 3 and their proofs are unchanged. The numbers of the lemmas and of the later theorems and sections moved (Lemma 4 of version 1.1 is now Lemma 5, and so on).

## Versions
- **2.0** (25 December 2026): vertices of valence three, see above.
- **1.1** (24 December 2026): correction of the description of Theorem 3. At a vertex of valence three with large spins the changed volume is never the original one, because three spins that add up to zero span a flat triangle. Version 1.0 suggested that it differs only in exceptional shapes; that holds for valence four and more. The theorems and the proofs are unchanged.
- **1.0** (24 December 2026): first version.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
