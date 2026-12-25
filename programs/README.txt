Programs for "Self-adjoint extensions of the Lorentzian Hamiltonian constraint of loop quantum gravity, and its size at vertices
of valence three" (Arhan Canli, Quantavane), version 3.1; the programs are those of version 3.0. No proof depends on them, except
for one example at valence six in Lemma B(c), which is not used elsewhere.

Python 3.9 or newer. python3 -m pip install numpy scipy. Run them inside this folder.
./run_and_check.sh python3 check_conjugation.py (about ten seconds),
./run_and_check.sh python3 check_valence_three.py (one to two minutes; 35 triples of spins),
./run_and_check.sh python3 check_exchange.py (about ten seconds) and
./run_and_check.sh python3 check_vertex_patterns.py (a few seconds, needs no packages)
fail unless the line RESULT ALL CHECKS PASSED is in the output and no check failed.

check_conjugation.py
   Floating point. One vertex with three edges with spins 1/2, 1/2, 1 and three fixed arcs. The program builds Q, the volume V,
   the Euclidean term H, K = i[V,H] and the Lorentzian term t from the formulas of Section 2, without real factors, on states with
   loops of total degree at most two. Checks: complex conjugation reverses J and respects the holonomies; complex conjugation
   changes H and t into the operators with the opposite numbering of the edges, which are those of the mirror graph; t is
   symmetric; H and t are not zero.
   Controls (they have to fail as symmetries): complex conjugation alone; complex conjugation times the parity of the arcs, which
   commutes with H and anticommutes with t; and the symmetry of t if its last factor is read with braces instead of a commutator.

check_valence_three.py
   Floating point. The same operator t for any spins j1, j2, j3 at the vertex, with three independent arcs, applied to the
   invariant state with spin zero on the arcs. Checks: the eigenvalues of Q against the closed formula in Section 6; the norms of
   the parts of t f for the smallest spins against check_conjugation.py, which uses another method; the exponents of the norm in
   s = j1+j2+j3 along three thin families of spins (9/4 for d = 0 and d = 1, 3/2 if two of the numbers j1+j2-j3, j2+j3-j1, j3+j1-j2
   are fixed), extrapolated from the local exponents between s and 4 s; at two fixed shapes the norm changes by less than ten percent;
   the quotient by (j1 j2 j3)^(3/4) (1+d)^(-9/4) does not grow along the families. The projections are left out; they act as 1 there.
   Controls (they have to fail): the same norms times s^(-1/10) in the test of the exponents; |eps^ijk| in place of eps^ijk at a
   fixed shape, where the norm then grows.
   The theorem gives upper bounds. That the exponents are attained is an observation of this program.

check_exchange.py
   Floating point. The operators H and T of one vertex commute with the holonomies of the arcs, so these get fixed random values, and
   H and T act on functions of the segments. All projections on non-zero spin are included. Checks: S H S^(-1) = -H and
   S T S^(-1) = -T for the exchange operator S of Section 9, at valence three with spins (1, 1/2, 1/2) and at valence four with
   spins (1/2, 1/2, 1/2, 1/2), on the parts with chosen final spins; T is symmetric; T f is not zero.
   Controls (they have to fail): the exchange without the holonomies of the arcs; at valence four a transposition that does not
   reverse all signs; the relation S T S^(-1) = +T.

check_vertex_patterns.py
   Integers only. It tries all patterns of signs of three tangents at valence four and five and looks for permutations that reverse
   all signs; it checks the examples of Lemma B(c); it finds the numbers of patterns and of classes under permutations at valence 4,
   5 and 6 and compares them with Table 3 of Brunnemann and Rideout, arXiv:1003.2348. At valence six the patterns come from random
   integer vectors with a fixed seed.
