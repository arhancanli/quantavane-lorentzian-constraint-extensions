# Self-adjoint extensions of the Lorentzian Hamiltonian constraint of loop quantum gravity, and its size at vertices of valence three

**Arhan Canli** (Quantavane). Preprint, version 3.3, 26 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

In 1996 Thomas Thiemann constructed a symmetric Hamiltonian constraint T[N] − H^E[N] for loop quantum gravity ([gr-qc/9606090](https://arxiv.org/abs/gr-qc/9606090)), with a Lorentzian part T and a Euclidean part H^E. Thiemann proved that H^E has self-adjoint extensions, and noted in 1996 (p. 19) and again in the review of 2001 ([gr-qc/0110034](https://arxiv.org/abs/gr-qc/0110034), p. 176) that this argument does not reach the sum of the two parts. This paper shows that the full constraint has self-adjoint extensions, also on the states of each single graph if its vertices have valence at most four.

**Note added in version 3.1, extended in version 3.2.** There is more than one extension. [A later paper](https://github.com/arhancanli/quantavane-thiemann-constraint-uniqueness) proves: on every graph that carries gauge invariant states and has a vertex of valence three, with linearly independent tangents and a lapse that is not zero there, both deficiency indices of T[N] − H^E[N] with the original volume are infinite. The same holds at vertices of any valence whose tangents lie on exactly three linearly independent rays; at valence four this means that two edges leave the vertex in the same direction. For vertices whose tangents span space and lie on four or more rays, opposite directions counted separately, the question is answered for one class only, valence four with four edges along a convex quadrilateral, where both indices are infinite ([separate preprint](https://github.com/arhancanli/quantavane-valence-four-constraint)). For the others it remains open. At a vertex of valence three with independent tangents, gauge invariance, all relabellings of the edges and complex conjugation together leave continuum many extensions.

## Results
- **Theorem 1.** For all real lapse functions N, M and real numbers b, c the operator b T[N] + c H^E[M] commutes with one antiunitary involution. So T[N] − H^E[N] has self-adjoint extensions.
- **Theorem 2.** The extensions can be chosen for all lapse functions at once, with commuting unitary groups: U(N)U(M) = U(N+M). In gr-qc/9606090 this is supposed before formula (3.8).
- **Theorem 3.** For a different operator T' the extension is unique: T'[N] − H^E[N] is essentially self-adjoint for every real lapse function. In T' the volume inside T is replaced by a function of Q and the spins that equals the original volume unless the vertex is nearly degenerate, and the projections of the construction are placed outside. H^E is unchanged. (At valence three with large spins this changed volume is never the original one. Section 6 of the paper has a changed volume that is adapted to valence three.)
- **Theorem 4.** Vertices of valence three, original volume. The spins j1, j2, j3 are the sides of a triangle. Let s be their sum and d the smallest of j1+j2−j3, j2+j3−j1, j3+j1−j2.
  - (a) On states with these spins the operator of the vertex in T has norm at most C (j1 j2 j3)^(3/4) (1+d)^(−9/4). So T is bounded on triangles of any fixed shape with d > 0, and it can be large only on thin triangles.
  - (b) If all vertices have valence at most three, the operator with (1+s)^(−k) on both sides of T − H^E at each vertex is essentially self-adjoint for k ≥ 5/8. This is another operator: its lapse depends on the state.
  - (c) If all vertices have valence at most three, (T[N] − H^E[N])*ψ = ±iψ and ψ is not zero, then ψ has parts on thin triangles, d ≤ A s^(5/9), at arbitrarily large spins, for every A > 0.
- **Theorem A** (since 3.0). Let a permutation of the edges at a vertex reverse all orientations of triples of edges. If the edges are exchanged in this way, each one carried along the arc to its new place, one gets a unitary operator S on the states of one graph with S T S⁻¹ = −T and S H^E S⁻¹ = −H^E at this vertex.
- **Lemma B** (since 3.0). At every vertex of valence three or four an exchange of two edges does this. At valence five there is such a permutation if no three tangents are dependent. At valence six there are vertices without one.
- **Theorem C** (since 3.0). So for a graph whose vertices have valence at most four, the deficiency indices of T[N] − H^E[N] are equal on the states of this one graph, and extensions with commuting groups exist there. No mirror graphs are needed.

Two specifications of the construction are used: every pair of edges at a vertex has one fixed arc, and triples of edges with linearly dependent tangents are left out.

## The idea
1. Reverse the orientation of the edges at a vertex. The volume does not change. H^E contains the orientation once and changes its sign. The extrinsic curvature K, a commutator of the volume and H^E, changes its sign. T contains the orientation once and K twice, so it changes its sign too.
2. Complex conjugation also changes the sign of both parts. The product of the two operations commutes with both.
3. No reflection of space is needed. The operators act at each vertex separately, so it is enough to reflect the edges in a small ball around each vertex and to pair each graph with its mirror graphs.
4. Up to valence four the mirror graph is not needed. A suitable exchange of two edges also reverses the orientation. To act on the states of the same graph, the exchanged edge has to run along the arc back to the old end point.
5. The volume is a square root, and the slope of a square root is infinite at zero. This spoils the count of powers of the spins at nearly degenerate vertices. If the root is made smooth there, the count of 1996 is true, and T' grows at most like the square root of the spins.
6. Valence three: on a triangle of fixed shape the volume and H^E are, up to smaller terms, functions of one matrix, T is antisymmetric in the three edges, and the remaining part of order s cancels. So T is bounded there. For d of order one the antisymmetry gives at most s^(9/4). In between the matrix elements are, up to a power, analytic functions of d^(−1/2) and of the square roots of two ratios, and this fixes the powers.

## Limits
- This paper does not decide whether T − H^E with the original volume has one or many self-adjoint extensions. Theorems 3 and 4(b) are about other operators, and 4(c) is a necessary condition for a second extension, not a construction of one. There are infinitely many if the lapse is not zero at a vertex whose tangents lie on exactly three linearly independent rays, for example at such a vertex of valence three, by the [later paper](https://github.com/arhancanli/quantavane-thiemann-constraint-uniqueness). The same holds at valence four for edges along a convex quadrilateral ([separate preprint](https://github.com/arhancanli/quantavane-valence-four-constraint)). For the other vertices whose tangents span space and lie on four or more rays we do not know the answer.
- Theorem 4(a) is an upper bound. This paper proves no lower bound at valence three, and the constant is not computed. At valence four and more Theorem 4 says nothing; there T has size at least j^(5/2) on some states (earlier paper).
- The extensions of Theorems 2 and C are one possible choice. They depend on the choice of mirror graphs, or of a permutation at each vertex, and are not shown to be covariant under diffeomorphisms. On graphs all of whose vertices with three linearly independent tangents have valence three, the extensions can be chosen covariant under those orientation preserving diffeomorphisms that carry the chosen points and arcs along (Theorem 27 of the [later paper](https://github.com/arhancanli/quantavane-thiemann-constraint-uniqueness)). The explicit ones of Theorem C at valence three are not invariant under all relabellings of the edges (Remark 28 there). We make no statement about states that are averaged over diffeomorphisms.
- Equal deficiency indices do not say whether the indices are zero. If the graph carries gauge invariant states and has a vertex whose tangents lie on exactly three linearly independent rays, with a lapse that is not zero there, they are infinite. At valence three the solutions of (T − H^E)*ψ = ±iψ are built from vectors that follow thin triangles to infinite spin. At valence four with edges along a convex quadrilateral they are built from vectors that follow thin quadrilaterals. At the remaining vertices whose tangents span space and lie on four or more rays T can also grow faster than linearly in the spins near degenerate vertices, so the usual criterion does not apply, and we cannot say where a solution must be sought. Section 9.4 of the paper has the details.
- The changed volume brings new free choices: two parameters and one function.
- In loop quantum cosmology, with a multiple of the volume as lapse and the same Lorentzian term, the extension is known to be not unique ([arXiv:1906.05315](https://arxiv.org/abs/1906.05315)).
- We do not solve the constraint. The groups commute because each operator acts at its own vertex. This does not reproduce the classical constraint algebra.

## Earlier work
The operators, von Neumann's theorem as the tool, the conjugation for H^E and the question of the full constraint are due to Thiemann. Alesci, Liegener and Zipfel ([arXiv:1306.0861](https://arxiv.org/abs/1306.0861)) computed the matrix elements of the Lorentzian part at vertices of valence three in terms of the matrix elements of the volume. The matrix of Q at valence three was found by De Pietri ([gr-qc/9701041](https://arxiv.org/abs/gr-qc/9701041)), according to Brunnemann and Thiemann ([gr-qc/0405060](https://arxiv.org/abs/gr-qc/0405060)), who gave a formula of this kind for all valences. Brunnemann and Rideout ([arXiv:0706.0469](https://arxiv.org/abs/0706.0469), [arXiv:1003.2348](https://arxiv.org/abs/1003.2348)) described the orientations at a vertex by oriented matroids and classified them up to permutations of the edges. Zhang, Lewandowski and Ma ([arXiv:1805.08644](https://arxiv.org/abs/1805.08644)) proved essential self-adjointness for an operator with both parts, without volume, at vertices of valence two. Thiemann wrote in 2020 ([arXiv:2003.13622](https://arxiv.org/abs/2003.13622), p. 13) that a formula for a physical Hamiltonian with a Lorentzian part, on a graph that is kept, defines an essentially self-adjoint operator; no proof is given there. It is another operator. With the volume of Ashtekar and Lewandowski and the signs of the triples of edges used by Giesel and Thiemann, both of its deficiency indices are infinite on one special graph with four vertices, three of which have their tangents in one plane, so its extensions are not unique there either ([separate preprint](https://github.com/arhancanli/quantavane-graph-preserving-hamiltonian)); for other graphs that preprint proves nothing about it. The Euclidean part and the constraint with a curvature operator are treated in [our earlier paper](https://github.com/arhancanli/quantavane-euclidean-constraint-self-adjoint). We have not found an earlier proof for the sum T − H^E, nor an earlier bound for T; the search and its gaps are described in Section 1.5 of the paper.

## What a reader should check
The proofs are by hand and are given in full. The parts to read with most care are the proof of Theorem A (the arcs in the exchange, and that the space of one graph is preserved) and Lemma B(b); in the older parts Lemma 6 (the sign changes, with fixed arcs), Lemma 7 (mirror graphs with analytic edges), the arrangement in cubes after it, the tensor product in the proof of Theorem 2, the orders in Section 5.3, and in Section 6 the proof that T is bounded on triangles that are not thin (steps (iii) to (v)) and Steps 2 and 4 of the proof of the bound.

## Programs
No proof depends on a program, except for one example at valence six in Lemma B, which is not used elsewhere. Python 3.9 or newer with numpy and scipy.
- `programs/check_conjugation.py` builds the operators at one vertex of valence three with the smallest spins and checks the signs, with three controls that it has to reject.
- `programs/check_valence_three.py` computes the size of T at one vertex of valence three for given spins, up to 40960, and compares its growth with the powers in Theorem 4(a), with two controls (one to two minutes). At small spins the exponent for d = 0 is still far from 9/4; the program extrapolates it.
- `programs/check_exchange.py` applies H and T, with all projections, to random functions at one vertex of valence three and one of valence four and tests S T S⁻¹ = −T, with controls that have to fail (about ten seconds).
- `programs/check_vertex_patterns.py` tries all orientation patterns at valence four and five in integer arithmetic, and compares the number of classes with the table of Brunnemann and Rideout (a few seconds, no packages needed).

Each ends with the line `RESULT ALL CHECKS PASSED`, or with an exit code different from zero.

## Changes since version 3.0
In version 3.3:
- The sentences on the operator of arXiv:2003.13622 that keeps the graph are extended, after a [separate preprint](https://github.com/arhancanli/quantavane-graph-preserving-hamiltonian) on one special graph.
- All theorems, proofs and programs are unchanged, and so are the numbers of theorems, sections and equations.

In version 3.2:
- The sentences that called the uniqueness of the extension open for all graphs with vertices of valence four and more only are corrected. The question is open for vertices whose tangents span space and lie on four or more rays. At a vertex whose tangents lie on exactly three linearly independent rays, with a lapse that is not zero there, the extension is not unique, by version 2.0 of the later paper.
- What the later paper says about symmetries and covariance is added, with references.
- All theorems, proofs and programs are unchanged, and so are the numbers of theorems, sections and equations.

In version 3.1:
- The sentences that called the uniqueness of the extension open at valence three are corrected, with a reference to the later paper.
- The reference arXiv:2003.13622 (Thiemann 2020) is new.
- All theorems, proofs and programs are unchanged, and so are the numbers of theorems, sections and equations.

## Versions
- **3.3** (26 December 2026): the sentences on the operator that keeps the graph are extended, see above; the sentences on vertices with four or more rays are changed, after the [separate preprint](https://github.com/arhancanli/quantavane-valence-four-constraint) on four edges along a convex quadrilateral.
- **3.2** (25 December 2026): the statements on uniqueness at valence four and more are made exact, after version 2.0 of the later paper, see above.
- **3.1** (25 December 2026): note on the later paper about uniqueness, see above.
- **3.0** (25 December 2026): extensions on the states of one graph: Section 9 with Theorems A and C and Lemma B, a summary for the whole constraint, two programs and references. All older theorems, proofs and numbers are unchanged; the new statements have letters.
- **2.0** (25 December 2026): vertices of valence three with the original volume (Theorem 4, Section 6). The numbers of the lemmas and of the later theorems and sections moved in this version (Lemma 4 of version 1.1 is Lemma 5 since then, and so on).
- **1.1** (24 December 2026): correction of the description of Theorem 3. At a vertex of valence three with large spins the changed volume is never the original one, because three spins that add up to zero span a flat triangle. Version 1.0 suggested that it differs only in exceptional shapes; that holds for valence four and more. The theorems and the proofs are unchanged.
- **1.0** (24 December 2026): first version.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
